//! A submitted job owns an immutable model and reflection snapshot.
//! Returned models never replace the active project without an apply action.
use crate::{
    edit::{self, Answer, Session, State},
    engine::{self, Config, Outcome, Run},
    io,
    project::Bundle,
    reflections,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    fs,
    path::PathBuf,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
    thread,
    time::Instant,
};

pub fn identifier() -> Result<String> {
    let mut b = [0; 16];
    getrandom::fill(&mut b).map_err(|e| anyhow::anyhow!("操作系统无法生成会话标识 {e}"))?;
    Ok(b.iter().map(|x| format!("{x:02x}")).collect())
}
type Finished = std::result::Result<Arc<Outcome>, String>;
pub struct Job {
    pub id: String,
    pub project: String,
    pub revision: u64,
    pub name: String,
    pub req: Run,
    pub directory: PathBuf,
    pub applied: bool,
    baseline: crate::crystal::Metrics,
    // Share the input arrays across repeated fits. A different open
    // document must never supply observations to this candidate's map.
    map_input: Option<(Arc<crate::reflections::Data>, Option<Arc<String>>)>,
    worker: Option<thread::JoinHandle<()>>,
    start: Instant,
    finished: Arc<Mutex<Option<(Finished, f64)>>>,
    cancel: Arc<AtomicBool>,
}
type Wave = (String, Arc<Vec<u8>>);
fn run_one(
    cfg: &Config,
    req: &Run,
    s: &State,
    wave: Option<Wave>,
    dir: &std::path::Path,
    cancel: &Arc<AtomicBool>,
    branch: Option<Session>,
) -> Finished {
    let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let mut out = if let Some(input) = branch {
            crate::workflow::run(cfg, req, input, dir, cancel)?
        } else {
            engine::run_with_input(
                cfg,
                req,
                &s.model,
                s.data().ok(),
                s.fab.as_deref().map(String::as_str),
                wave.as_ref().map(|(ext, b)| (ext.as_str(), b.as_slice())),
                dir,
                cancel,
            )?
        };
        // Evaluate on the immutable submitted model. A later selection,
        // edit or open must not change the before/after comparison.
        if matches!(
            req.action.as_str(),
            "refine" | "joint-refine" | "har" | "workflow"
        ) && out.model.is_some()
            && out.details.is_object()
            && !cancel.load(Ordering::Relaxed)
        {
            let q = &s.model.metrics;
            let evaluate = q.r1.is_none()
                && q.wr2.is_none()
                && q.r1_all.is_none()
                && q.residual.iter().all(Option::is_none);
            if let Ok(mut old) =
                crate::quality::readout(s, evaluate).or_else(|_| crate::quality::readout(s, false))
            {
                if let Some(obj) = old.as_object_mut() {
                    obj.remove("stats");
                }
                out.details["baseline"] = old;
            }
        }
        Ok::<_, anyhow::Error>(out)
    }));
    let mut result = match res {
        Ok(r) => r.map(Arc::new).map_err(|e| format!("{e:#}")),
        Err(_) => Err("计算引擎出现异常，输入副本保留在运行目录".into()),
    };
    if cancel.load(Ordering::Relaxed) {
        result = Err("任务已取消".into())
    }
    let meta = match &result {
        Ok(o) => json!({"ok":true,"outcome":o}),
        Err(e) => json!({"ok":false,"error":e}),
    };
    if let Ok(b) = serde_json::to_vec(&meta) {
        let _ = fs::write(dir.join("outcome.json"), b);
    }
    result
}
pub fn resolve(cfg: &Config, mut req: Run) -> Result<Run> {
    if req.action == "workflow" {
        ensure!(
            matches!(req.engine.as_str(), "studio" | "default" | ""),
            "计算脚本由工作台执行，请在每条命令中选择引擎"
        );
        edit::script::workflow_input(&req.options)?;
        req.engine = "studio".into();
        return Ok(req);
    }
    let automatic = req.engine == "default" || req.engine.is_empty();
    if automatic {
        req.engine = match req.action.as_str() {
            "solve" | "autosolve" => cfg.solve.clone(),
            "refine" | "joint-refine" => cfg.refine.clone(),
            "har" => "nosphera2".into(),
            "twins" => "rust".into(),
            "guest" | "twin-solve" | "absolute" | "symmetry" | "inspect" | "capabilities" => {
                "ariadne-pro".into()
            }
            _ => cfg.analysis.clone(),
        }
    }
    let registry = cfg.list();
    if automatic
        && req.engine == "ariadne-pro"
        && req.options["workflow"] != "p1"
        && matches!(
            req.action.as_str(),
            "solve" | "autosolve" | "refine" | "joint-refine" | "symmetry" | "absolute"
        )
        && !registry["engines"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["id"] == "ariadne-pro" && e["available"] == true)
    {
        req.engine = "rust".into();
    }
    let entry = registry["engines"]
        .as_array()
        .unwrap()
        .iter()
        .find(|e| e["id"] == req.engine)
        .context("未注册的计算引擎")?;
    ensure!(
        entry["available"] == true,
        "找不到 {}，请配置引擎路径",
        req.engine
    );
    ensure!(
        entry["actions"]
            .as_array()
            .is_some_and(|a| a.contains(&json!(req.action))),
        "该计算引擎没有注册 {}",
        req.action
    );
    if let Some(plugin) = cfg.plugins.iter().find(|p| p.id == req.engine) {
        req.options = engine::plugin::options(plugin, &req.action, &req.options)?;
    } else if req.engine == "ariadne-do" {
        req.options = engine::ariadne_do::options(&req.action, &req.options)?
    }
    Ok(req)
}
impl Job {
    pub fn start(
        config: &Config,
        req: Run,
        s: &Session,
        project: &str,
        base: PathBuf,
        background: bool,
    ) -> Result<Self> {
        Self::spawn(config, req, s, project, base, background, None)
    }
    pub(crate) fn spawn(
        config: &Config,
        req: Run,
        s: &Session,
        project: &str,
        base: PathBuf,
        background: bool,
        stage: Option<crate::workflow::Stage<'_>>,
    ) -> Result<Self> {
        ensure!(
            stage.is_none() || req.action != "workflow",
            "计算脚本不能嵌套调用"
        );
        let mut req = req;
        if (req.engine == "default" || req.engine.is_empty())
            && matches!(req.action.as_str(), "refine" | "joint-refine")
            && config.refine == "ariadne-pro"
            && s.state.model.tsc.is_some()
        {
            req.engine = "rust".into();
        }
        if (req.engine == "default" || req.engine.is_empty())
            && (s.state.model.probe() != crate::radiation::Probe::Xray
                || s.state.model.nonstandard_sfac())
            && matches!(
                req.action.as_str(),
                "solve" | "autosolve" | "refine" | "joint-refine" | "absolute" | "symmetry"
            )
        {
            req.engine = "rust".into();
        }
        let req = resolve(config, req)?;
        let wave = if req.engine == "nosphera2" && req.options["mode"] == "wavefunction" {
            let name = req.options["file"]
                .as_str()
                .context("请选择已附加的波函数")?;
            let bytes = s.originals.get(name).context("请先附加波函数文件")?.clone();
            Some((edit::suffix(name), bytes))
        } else {
            None
        };
        let id = identifier()?;
        let dir = base.join(&id);
        fs::create_dir_all(&base)?;
        fs::create_dir(&dir)?;
        let cancel = if let Some(stage) = stage {
            stage.begin(&id, &req)?
        } else {
            Arc::new(AtomicBool::new(false))
        };
        let finished = Arc::new(Mutex::new(None));
        let map_input = if matches!(req.action.as_str(), "refine" | "joint-refine" | "har") {
            s.state
                .data
                .as_ref()
                .or(s.state.fcf.as_ref())
                .map(|d| (d.clone(), s.state.fab.clone()))
        } else {
            None
        };
        let mut job = Self {
            map_input,
            baseline: s.state.model.metrics.clone(),
            worker: None,
            id: id.clone(),
            req: req.clone(),
            directory: dir.clone(),
            revision: s.revision,
            project: project.into(),
            name: s.name.clone(),
            applied: false,
            start: Instant::now(),
            cancel: cancel.clone(),
            finished: finished.clone(),
        };
        let mut branch = (req.action == "workflow").then(|| s.clone());
        if let Some(session) = &mut branch {
            session.undo.clear();
            session.redo.clear();
        }
        let state = s.state.clone();
        let cfg = config.clone();
        let start = job.start;
        let go = move || {
            let result = run_one(&cfg, &req, &state, wave, &dir, &cancel, branch);
            *finished.lock().unwrap_or_else(|p| p.into_inner()) =
                Some((result, start.elapsed().as_secs_f64()));
        };
        if background {
            job.worker = Some(
                thread::Builder::new()
                    .name(format!("engine-{}", &id[..8]))
                    .spawn(go)?,
            );
        } else {
            go()
        }
        Ok(job)
    }
    pub fn done(&self) -> bool {
        self.finished
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .is_some()
    }
    pub fn stop(&self) {
        if !self.done() {
            self.cancel.store(true, Ordering::Relaxed);
        }
    }
    pub fn outcome(&self) -> Result<Arc<Outcome>> {
        self.finished
            .lock()
            .unwrap_or_else(|p| p.into_inner())
            .clone()
            .context("计算还没有完成")?
            .0
            .map_err(anyhow::Error::msg)
    }
    pub fn info(&self, full: bool) -> Value {
        self.describe(full, false, true)
    }
    pub(crate) fn describe(&self, full: bool, tracking: bool, listen: bool) -> Value {
        let status = self.finished.lock().unwrap_or_else(|p| p.into_inner());
        let mut v = json!({"id":self.id,"project":self.project,"name":self.name,"revision":self.revision,
            "engine":self.req.engine,"action":self.req.action,"elapsed":self.start.elapsed().as_secs_f64(),"applied":self.applied});
        match status.as_ref() {
            None => {
                drop(status);
                v["status"] = json!(if self.cancel.load(Ordering::Relaxed) {
                    "cancelling"
                } else {
                    "running"
                });
                if self.req.action == "workflow" {
                    crate::workflow::progress(&self.directory, &mut v, listen, full || tracking);
                } else if matches!(self.req.action.as_str(), "refine" | "joint-refine" | "har") {
                    v["listening"] = json!(listen);
                    if listen
                        && let Some(p) = crate::quality::progress::read(
                            &self.directory,
                            &self.req,
                            full || tracking,
                        )
                    {
                        v["progress"] = p;
                    }
                }
            }
            Some((Err(e), elapsed)) => {
                v["elapsed"] = json!(elapsed);
                v["status"] = json!(if self.cancel.load(Ordering::Relaxed) {
                    "cancelled"
                } else {
                    "failed"
                });
                v["error"] = json!(e);
            }
            Some((Ok(o), _)) if tracking => {
                v["status"] = json!("succeeded");
                v["elapsed"] = json!(o.elapsed);
            }
            Some((Ok(o), _)) => {
                v["status"] = json!("succeeded");
                v["elapsed"] = json!(o.elapsed);
                v["notes"] = json!(o.notes);
                v["files"] = json!(o.files);
                if let Some(m) = &o.model {
                    let mut metrics = m.metrics.clone();
                    if !full {
                        metrics.trace = None;
                        metrics.fit_parameters = None;
                    }
                    v["model"] = json!({"metrics":metrics,"atoms":m.atoms.iter().filter(|a|!a.is_q()).count(),"formula":m.formula(),"group":m.group})
                }
                if matches!(
                    self.req.action.as_str(),
                    "refine" | "joint-refine" | "workflow"
                ) {
                    v["refinement"] = crate::quality::history::status(&o.details);
                }
                if full {
                    v["details"] = o.details.clone();
                    v["options"] = self.req.options.clone()
                }
            }
        }
        if full {
            let valid = self.map_input.is_some()
                || v["model"].is_object()
                    && self.req.action == "workflow"
                    && v["details"]["has_data"] == true;
            v["can_map"] = json!(valid && v["model"].is_object());
            v["baseline"] = if v["details"]["baseline"]["metrics"].is_object() {
                v["details"]["baseline"]["metrics"].clone()
            } else {
                json!(self.baseline)
            };
            v["directory"] = json!(self.directory);
            if let Some(text) = self.tail_log() {
                v["log"] = json!(text)
            }
        }
        v
    }
    fn tail_log(&self) -> Option<String> {
        use std::io::{Read, Seek, SeekFrom};
        let mut f = fs::File::open(self.directory.join("run.log")).ok()?;
        let len = f.metadata().ok()?.len();
        f.seek(SeekFrom::Start(len.saturating_sub(9000))).ok()?;
        let mut raw = vec![];
        f.take(9000).read_to_end(&mut raw).ok()?;
        let text = String::from_utf8_lossy(&raw);
        if text.is_empty() {
            None
        } else {
            Some(text.into_owned())
        }
    }
    pub fn file(&self, name: &str) -> Result<Vec<u8>> {
        ensure!(self.done(), "任务尚未完成");
        if name == "archive.zip" {
            let mut a = Bundle::default();
            for item in fs::read_dir(&self.directory)? {
                let item = item?;
                let name = item.file_name().to_string_lossy().into_owned();
                if item.file_type()?.is_file() && edit::safe_name(&name) {
                    a.add(&name, self.file(&name)?)?;
                }
            }
            return a.bytes();
        }
        ensure!(edit::safe_name(name), "文件名无效");
        let path = self.directory.join(name);
        let meta = path.symlink_metadata()?;
        ensure!(
            meta.is_file() && meta.len() <= crate::project::MAX_BYTES as u64,
            "不支持此文件"
        );
        Ok(fs::read(path)?)
    }
    fn candidate(&self, choice: Option<&str>) -> Result<(crate::crystal::Model, Option<String>)> {
        let out = self.outcome()?;
        let original = out.model.as_ref().context("此任务没有产生可用原子模型")?;
        let source = choice.filter(|s| !s.is_empty());
        let m = if let Some(n) = source {
            ensure!(
                out.files.iter().any(|k| k == n)
                    && ((n.starts_with("job") && n.ends_with(".res"))
                        || (n.starts_with("candidate-") && n.ends_with(".cif"))),
                "所选文件不是候选模型"
            );
            let json = n.strip_suffix(".cif").map(|x| format!("{x}.json"));
            if let Some(file) = json.filter(|file| {
                out.files.contains(file)
                    && matches!(self.req.engine.as_str(), "rust" | "ariadne-pro")
            }) {
                let mut model: crate::crystal::Model = serde_json::from_slice(&self.file(&file)?)?;
                model.cell = crate::crystal::Cell::new(model.cell.params)?;
                model.validate()?;
                model
            } else {
                io::read(n, &String::from_utf8_lossy(&self.file(n)?))?
            }
        } else {
            original.clone()
        };
        let data_file = if self.req.engine == "shelxt" {
            let key = source
                .or_else(|| out.details["candidates"].as_array()?.first()?.as_str())
                .context("缺少 SHELXT 候选文件名")?;
            Some(format!("{}.hkl", key.trim_end_matches(".res")))
        } else {
            None
        };
        Ok((m, data_file))
    }
    pub(crate) fn preview_state(&self) -> Result<State> {
        if let Some(branch) = &self.outcome()?.branch {
            return Ok(branch.state.clone());
        }
        let (data, fab) = self
            .map_input
            .as_ref()
            .context("这次计算没有配套的精修反射数据")?;
        let mut state = State::new(
            self.outcome()?
                .model
                .as_ref()
                .context("没有候选模型")?
                .clone(),
            None,
        );
        state.data = Some(data.clone());
        state.agreement = self.outcome()?.agreement.clone();
        state.fab = fab.clone();
        Ok(state)
    }
    pub(crate) fn preview_grid(&self) -> Result<crate::density::Grid> {
        let state = self.preview_state()?;
        let m = &state.model;
        let mut grid = crate::density::synthesis(
            m,
            state.data()?,
            "difference",
            crate::quality::map_step(m),
            state.fab.as_deref().map(String::as_str),
        )?;
        let extrema = [false, true].map(|positive| {
            grid.peaks
                .iter()
                .find(|q| (q.value > 0.) == positive)
                .and_then(|q| crate::quality::near(m, q.p))
        });
        grid.info["extrema"] = json!(extrema);
        Ok(grid)
    }
    pub fn preview(&self, choice: Option<&str>) -> Result<Value> {
        if let Some(branch) = &self.outcome()?.branch {
            ensure!(choice.is_none_or(str::is_empty), "请打开计算副本检查各阶段");
            return branch.state.describe();
        }
        let (m, hkl) = self.candidate(choice)?;
        let mut v = State::new(m, None).describe()?;
        v["companion"] = json!(hkl);
        Ok(v)
    }
    pub fn apply(
        &mut self,
        s: &mut Session,
        project: &str,
        choice: Option<&str>,
    ) -> Result<Answer> {
        ensure!(self.project == project, "请在任务的原项目中采用结果");
        ensure!(!self.applied, "本次计算已经采用");
        ensure!(
            self.revision == s.revision,
            "计算期间已修改模型，请重新计算或将候选另存"
        );
        let outcome = self.outcome()?;
        if let Some(branch) = &outcome.branch {
            ensure!(choice.is_none_or(str::is_empty), "请打开计算副本检查各阶段");
            let result = crate::workflow::apply(s, branch, &self.id, &outcome.details)?;
            self.applied = true;
            return Ok(result);
        }
        let (mut m, hkl) = self.candidate(choice)?;
        let engine = self.req.engine.clone();
        let solving = matches!(
            self.req.action.as_str(),
            "solve" | "autosolve" | "twin-solve"
        );
        for (k, v) in &s.state.model.metadata {
            if !solving
                || io::records::portable(k)
                    && !k.starts_with("refine_")
                    && !k.starts_with("computing_structure_")
            {
                m.metadata.entry(k.clone()).or_insert_with(|| v.clone());
            }
        }
        if m.cif_tables.is_empty() {
            m.cif_tables = s.state.model.cif_tables.clone()
        }
        if !solving && !s.state.model.measurements.is_empty() {
            m.measurements = s.state.model.measurements.clone();
        }
        if !solving
            && matches!(engine.as_str(), "ariadne-pro" | "rust" | "nosphera2")
            && let Some(method) = self.req.options["merge_method"]
                .as_str()
                .filter(|v| matches!(*v, "variance" | "shelx"))
        {
            m.metadata
                .insert("studio.merge_method".into(), method.into());
        }
        let k = if solving {
            "computing_structure_solution"
        } else {
            "computing_structure_refinement"
        };
        if solving && engine == "ariadne-pro" && self.outcome()?.details["workflow"] == "studio-pro"
        {
            m.metadata.insert(k.into(), "Ariadne Studio (Rust)".into());
            m.metadata
                .entry("computing_structure_refinement".into())
                .or_insert_with(|| "Ariadne Studio (Rust)".into());
        } else if engine == "rust" && m.tsc.is_some() {
            if !m.metadata.get(k).is_some_and(|s| s.contains("NoSpherA2")) {
                m.metadata.insert(
                    k.into(),
                    "Ariadne Studio / tabulated scattering factors".into(),
                );
            }
        } else if engine != "nosphera2" {
            m.metadata.insert(k.into(), engine.clone());
        }
        let label = format!(
            "apply {} {} {}",
            self.req.engine,
            self.req.action,
            &self.id[..8]
        );
        // Keep the listing associated with the exact refinement. Auto-solve
        // directories can contain logs of earlier or alternate candidates.
        let listing = if !solving && matches!(self.req.action.as_str(), "refine" | "joint-refine") {
            match engine.as_str() {
                "shelxl" => Some("job.lst"),
                "rust" => Some("refinement.lst"),
                _ => None,
            }
            .and_then(|file| self.file(file).ok())
            .map(|bytes| (format!("{engine}-{}.lst", self.id), bytes))
            .filter(|(name, _)| !s.originals.contains_key(name))
        } else {
            None
        };
        let a = s.transaction(&label, |s| {
            if let Some(n) = hkl {
                let raw = self
                    .file(&n)
                    .with_context(|| format!("缺少匹配的 SHELXT 反射文件 {n}"))?;
                let next = reflections::import(&String::from_utf8_lossy(&raw), &n, &m)?;
                s.state.data = Some(Arc::new(next));
            }
            if s.state.data.is_none() && s.state.fcf.is_some() {
                s.state.data = s.state.fcf.clone()
            }
            s.state.replace_model(m);
            if choice.is_none_or(str::is_empty) {
                s.state.agreement = outcome.agreement.clone()
            }
            if solving || self.req.action == "guest" {
                s.state.clear_mask()
            }
            s.state.listing = listing.as_ref().map(|(id, _)| id.clone());
            if engine == "shelxl" && self.directory.join("job.fcf").is_file() {
                let raw = self.file("job.fcf")?;
                if let Ok(d) =
                    reflections::Data::parse("job.fcf", &String::from_utf8_lossy(&raw), 4)
                {
                    s.state.fcf = Some(Arc::new(d))
                }
            }
            let mut a = Answer::say(format!("已采用 {engine} 的结果，可撤销")).remember();
            a.keep_map = false;
            Ok(a)
        })?;
        if let Some((name, raw)) = listing {
            s.original_times
                .insert(name.clone(), crate::edit::time::now());
            s.originals.insert(name, Arc::new(raw));
        }
        if matches!(
            self.req.action.as_str(),
            "refine" | "joint-refine" | "har" | "solve" | "autosolve" | "twin-solve"
        ) {
            s.record_result(&self.req, &outcome.details);
        }
        self.applied = true;
        Ok(a)
    }
}
impl Drop for Job {
    fn drop(&mut self) {
        if let Some(worker) = self.worker.take() {
            self.stop();
            let _ = worker.join();
        }
    }
}
pub fn job<'a>(tasks: &'a mut [Job], p: &Value) -> Result<&'a mut Job> {
    let Some(id) = p["id"].as_str() else {
        bail!("缺少任务编号")
    };
    tasks
        .iter_mut()
        .find(|x| x.id == id)
        .context("没有这个任务")
}
