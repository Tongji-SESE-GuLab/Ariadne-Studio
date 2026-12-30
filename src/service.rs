//! Versioned command and document API shared by local HTTP and stdio clients.
use crate::{
    crystal::*,
    edit::{self, Answer, Session, State},
    engine::{Config, Run},
    io,
    jobs::{self, Job},
    project::{self, Files},
    report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{fs, path::PathBuf, sync::Arc};

pub const API: &str = "studio.api/1";
pub fn text<'a>(p: &'a Value, key: &str) -> Result<&'a str> {
    p[key].as_str().with_context(|| format!("缺少字符串 {key}"))
}
pub fn index(p: &Value, key: &str) -> Result<usize> {
    p[key]
        .as_u64()
        .map(|n| n as usize)
        .with_context(|| format!("缺少编号 {key}"))
}
pub fn metadata() -> Value {
    json!({"api":API,"name":"Ariadne Studio","version":env!("CARGO_PKG_VERSION"),"os":std::env::consts::OS,"arch":std::env::consts::ARCH,
      "project":project::PROJECT,"protocol":"studio.engine/1",
      "methods":crate::api::operations().iter().map(|op|op.name).collect::<Vec<_>>(),
      "http_binary":["upload","download"],"formats":{"text":crate::api::TEXT_FORMATS,"binary":crate::api::BINARY_FORMATS}})
}
pub struct Studio {
    pub session: Session,
    pub id: String,
    serial: u64,
    pub config: Config,
    pub tasks: Vec<Job>,
    pub base: PathBuf,
    candidate_map: Option<(String, crate::density::Grid)>,
    pub parked: Vec<(String, Session)>,
    pub demo: Option<String>,
    pub closing: bool,
}
impl Studio {
    pub fn new(mut initial: Session, config: Config, base: PathBuf, example: bool) -> Result<Self> {
        let id = jobs::identifier()?;
        edit::appearance::defaults(&base, &mut initial);
        initial.configure(&base, &config);
        Ok(Self {
            candidate_map: None,
            session: initial,
            id: id.clone(),
            serial: 1,
            config,
            tasks: vec![],
            base,
            parked: vec![],
            demo: example.then_some(id),
            closing: false,
        })
    }
    fn documents(&self) -> Value {
        json!(std::iter::once((&self.id,&self.session)).chain(self.parked.iter().map(|(id,s)|(id,s))).map(|(k,s)|
            json!({"project":k,"name":s.name,"revision":s.revision,"demo":Some(k)==self.demo.as_ref(),"active":k==&self.id})).collect::<Vec<_>>())
    }
    fn current(&self) -> Result<Value> {
        let mut x = self.session.describe()?;
        x["serial"] = json!(self.serial);
        x["project"] = json!(self.id);
        x["demo"] = json!(self.demo.as_ref() == Some(&self.id));
        x["projects"] = self.documents();
        Ok(x)
    }
    pub fn new_document(&mut self, mut session: Session) -> Result<()> {
        ensure!(self.parked.len() < 23, "请先保存并关闭部分项目");
        edit::appearance::defaults(&self.base, &mut session);
        session.configure(&self.base, &self.config);
        session.runtime.args = self.session.runtime.args.clone();
        session.state.validate()?;
        crate::geometry::scene(&session.state.model, &session.state.view.packing)?;
        let mut id = jobs::identifier()?;
        session.gui = self.session.gui;
        std::mem::swap(&mut self.session, &mut session);
        std::mem::swap(&mut self.id, &mut id);
        self.parked.push((id, session));
        Ok(())
    }
    pub fn open_document(&mut self, session: Session) -> Result<()> {
        self.new_document(session)?;
        self.serial = self.serial.wrapping_add(1);
        Ok(())
    }
    pub fn load(&mut self, how: &str, files: Files, block: Option<&str>) -> Result<Value> {
        self.load_options(how, files, block, &Value::Null)
    }
    pub fn load_options(
        &mut self,
        how: &str,
        files: Files,
        block: Option<&str>,
        options: &Value,
    ) -> Result<Value> {
        ensure!(!files.is_empty(), "文件为空");
        let ans = match how {
            "open" | "restore-project" => {
                self.new_document(project::open(files, block)?)?;
                Answer::event("opened", ())
            }
            "blocks" => {
                let b = io::cif::blocks(&String::from_utf8_lossy(&files[0].1))?;
                return Ok(
                    json!({"result":b.iter().map(io::records::inspect).collect::<Vec<_>>() }),
                );
            }
            "attach" => {
                let mut edit = self.session.clone();
                let mut ms = vec![];
                for (name, b) in files {
                    ms.push(edit.attach(&name, b)?.message)
                }
                self.session = edit;
                Answer::say(ms.join(" · "))
            }
            "update" | "update-preview" => {
                ensure!(files.len() == 1, "更新结构时请提供一个模型文件");
                let (name, bytes) = &files[0];
                let opts = if options.is_null() {
                    vec![]
                } else {
                    serde_json::from_value::<Vec<String>>(options.clone())
                        .context("options 需要字符串数组")?
                };
                ensure!(opts.iter().all(|q| q == "-xyz"), "仅更新坐标时请指定 -xyz");
                let xyz = !opts.is_empty();
                let m = edit::update::read(&self.session, name, bytes, block)?;
                if how == "update-preview" {
                    let preview = edit::update::apply(&mut self.session, name, &m, xyz, true)?;
                    return Ok(json!({"result":preview.payload}));
                }
                self.session.transaction(&format!("@update {name}"), |s| {
                    edit::update::apply(s, name, &m, xyz, false)
                })?
            }
            "importfrag" => {
                let opts = if options.is_null() {
                    vec![]
                } else {
                    serde_json::from_value::<Vec<String>>(options.clone())
                        .context("options 需要字符串数组")?
                };
                let args = opts.iter().map(String::as_str).collect::<Vec<_>>();
                let (name, model) =
                    if files.len() == 1 && files[0].0.to_ascii_lowercase().ends_with(".frag") {
                        (
                            files[0].0.clone(),
                            edit::fragments::read_block(std::str::from_utf8(&files[0].1)?)?,
                        )
                    } else {
                        let item = project::open(files, block)?;
                        (item.name, item.state.model)
                    };
                self.session.transaction("importfrag", |s| {
                    edit::fragments::import(&mut s.state, &model, &name, None, &args)
                })?
            }
            "overlay" => {
                let item = project::open(files, block)?;
                self.session.transaction("overlay", |s| {
                    edit::transform::overlay(&mut s.state, &item.name, item.state.model)
                })?
            }
            _ => bail!("无法识别文件操作 {how}"),
        };
        self.updated(ans)
    }
    fn updated(&mut self, a: Answer) -> Result<Value> {
        self.serial = self.serial.wrapping_add(1);
        Ok(json!({"result":a,"state":self.current()?}))
    }
    pub fn guard(&self, p: &Value) -> Result<()> {
        if let Some(n) = p.get("serial") {
            ensure!(
                n.as_u64() == Some(self.serial),
                "项目或选区已改变，请重新预览"
            )
        }
        if p.get("project").is_some() {
            ensure!(p["project"].is_string(), "project 应为字符串")
        }
        if p.get("revision").is_some() {
            ensure!(p["revision"].is_u64(), "revision 应为正整数")
        }
        if let Some(id) = p["project"].as_str() {
            ensure!(id == self.id, "当前项目已切换，请刷新后重试")
        }
        if let Some(n) = p["revision"].as_u64() {
            ensure!(n == self.session.revision, "当前版本已改变，请刷新后重试")
        }
        Ok(())
    }
    fn job_view(&self, j: &Job, full: bool, tracking: bool) -> Value {
        let session = if j.project == self.id {
            Some(&self.session)
        } else {
            self.parked
                .iter()
                .find(|(id, _)| *id == j.project)
                .map(|(_, s)| s)
        };
        j.describe(
            full,
            tracking,
            !session.is_some_and(|s| s.runtime.progress_hidden),
        )
    }
    /// Bind task commands to the active project and resolve "latest" here,
    /// before an asynchronous client can submit another job or switch projects.
    pub fn client_command(&mut self, line: &str) -> Result<Answer> {
        let mut a = self.session.command(line)?;
        let is_fit = |j: &Job| {
            matches!(
                j.req.action.as_str(),
                "refine" | "joint-refine" | "har" | "workflow"
            )
        };
        if a.kind == "cancel" && a.payload["refinement"] == true {
            if let Some(j) = self
                .tasks
                .iter()
                .rev()
                .find(|j| j.project == self.id && is_fit(j) && !j.done())
            {
                j.stop();
                a = Answer::say(format!("已请求停止 {} 的精修", j.name));
                a.payload = json!({"id":j.id});
            } else {
                a = Answer::say("当前项目没有正在运行的精修")
            }
        }
        if a.kind == "wait"
            && let Some(target) = a.payload["target"].as_str()
            && !matches!(target, "rota" | "fade" | "xfader")
        {
            let job = self.tasks.iter().rev().find(|j| {
                j.project == self.id
                    && match target {
                        "process" => true,
                        "refine" => is_fit(j),
                        id => j.id == id,
                    }
            });
            if let Some(j) = job {
                a.payload["id"] = json!(j.id);
            } else if matches!(target, "process" | "refine") {
                a = Answer::say("当前项目没有待完成的计算")
            } else {
                bail!("当前项目没有此计算任务")
            }
        }
        Ok(a)
    }
    pub fn call(&mut self, method: &str, p: &Value) -> Result<Value> {
        ensure!(p.is_null() || p.is_object(), "需要 JSON 对象");
        self.guard(p)?;
        let preview;
        let state = if matches!(
            method,
            "reflections" | "refinement-summary" | "refinement-residuals"
        ) && p.get("preview_id").is_some()
        {
            let id = text(p, "preview_id")?;
            let job = self
                .tasks
                .iter()
                .find(|j| j.id == id)
                .context("没有该候选任务")?;
            preview = job.preview_state()?;
            &preview
        } else {
            &self.session.state
        };
        let result = match method {
            "hello" => {
                json!({"application":metadata(),"engines":self.config.list(),"commands":edit::catalogue::search(""),"favorites":edit::catalogue::favorites(&self.base),"state":self.current()?})
            }
            "state" => self.current()?,
            "appearance" => {
                let mut v = state.view.clone();
                if let Some(x) = p.get("settings") {
                    edit::appearance::patch(&mut v, x)?;
                }
                if p["reset"] == true {
                    edit::appearance::patch(
                        &mut v,
                        &edit::appearance::settings(&edit::View::default())?,
                    )?
                }
                if p["save_default"] == true {
                    fs::create_dir_all(&self.base)?;
                    project::atomic_save(
                        &self.base.join("appearance.json"),
                        &serde_json::to_vec_pretty(&edit::appearance::settings(&v)?)?,
                        true,
                    )?;
                }
                self.session.state.view = v;
                let mut a = Answer::say(if p["save_default"] == true {
                    "已保存为新项目默认样式"
                } else {
                    "视图已更新"
                });
                a.payload = edit::appearance::settings(&self.session.state.view)?;
                return self.updated(a);
            }
            "favorite" => json!(edit::catalogue::toggle(
                &self.base,
                text(p, "key")?,
                p["enabled"].as_bool().context("需要 enabled")?
            )?),
            "changes" => {
                json!({"project":self.id,"revision":self.session.revision,"serial":self.serial,"latest_job":self.tasks.last().map(|q|&q.id)})
            }
            "schema" => crate::api::schema(),
            "summary" => {
                let mut v = crate::api::summary(&self.session);
                v["project"] = json!(self.id);
                v["demo"] = json!(self.demo.as_ref() == Some(&self.id));
                v
            }
            "sites" => crate::api::sites(&self.session, p)?,
            "save-script" => {
                let a = edit::script::save(&mut self.session, p)?;
                return self.updated(a);
            }
            "script" | "batch" => {
                let command = if method == "batch" {
                    crate::api::batch
                } else {
                    edit::script::request
                };
                if p["dry_run"] == true {
                    let mut temp = self.session.clone();
                    let a = command(&mut temp, p)?;
                    return Ok(
                        json!({"result":a,"preview":crate::api::summary(&temp),"dry_run":true}),
                    );
                }
                let a = command(&mut self.session, p)?;
                return self.updated(a);
            }
            "publication" => crate::publication::summary(&self.session)?,
            "refinement-history" => self.session.refinement_history(),
            "refinement-residuals" => crate::quality::agreement::readout(state, p)?,
            "refinement-summary" => {
                let mut q = crate::quality::readout(state, p["calculate"] == true)?;
                if let Some(id) = p.get("preview_id") {
                    q["preview_id"] = id.clone()
                }
                q
            }
            "project-files" => self.session.project_index()?,
            "manage-file" => {
                let action = text(p, "action")?;
                let src = text(p, "source")?;
                if matches!(
                    action,
                    "open" | "overlay" | "attach" | "importfrag" | "update" | "update-preview"
                ) {
                    let name = src.rsplit(['\\', '/']).next().unwrap_or("");
                    ensure!(edit::safe_name(name), "源文件名无效");
                    let bytes = self.session.project_file(src)?.as_ref().clone();
                    return self.load_options(
                        action,
                        vec![(name.to_owned(), bytes)],
                        p["block"].as_str(),
                        &p["options"],
                    );
                }
                let cmd = match action {
                    "mkdir" => "file.mkdir",
                    "chdir" => "file.chdir",
                    "convert" => "convert",
                    "copy" => "file.copy",
                    "rename" => "file.rename",
                    "delete" => "file.delete",
                    _ => bail!("不支持的项目文件操作"),
                };
                let mut args = vec![src];
                if matches!(action, "convert" | "copy" | "rename") {
                    args.push(text(p, "target")?)
                }
                let a = self
                    .session
                    .transaction(&format!("{cmd} {}", args.join(" ")), |s| {
                        edit::files::run(s, cmd, &args)
                    })?;
                return self.updated(a);
            }
            "projects" => self.documents(),
            "originals" => json!(self.session.originals.keys().collect::<Vec<_>>()),
            "engines" => self.config.list(),
            "commands" => edit::catalogue::search(p["query"].as_str().unwrap_or("")),
            "groups" => json!(&*GROUPS),
            "elements" => json!(&*ELEMENTS),
            "validate" => json!(edit::analyze::validation(&state.model)?),
            "reflections" => reflection_view(state, p)?,
            "text" => json!(String::from_utf8(report::export(
                &self.session,
                text(p, "format")?
            )?)?),
            "jobs" => Value::Array(
                self.tasks
                    .iter()
                    .rev()
                    .map(|j| self.job_view(j, false, false))
                    .collect(),
            ),
            "job" | "job-progress" | "cancel" => {
                let j = if method == "cancel" && p["id"].is_null() {
                    self.tasks
                        .iter()
                        .rev()
                        .find(|j| j.project == self.id && !j.done())
                        .context("当前项目没有正在运行的任务")?
                } else {
                    let id = text(p, "id")?;
                    self.tasks
                        .iter()
                        .find(|j| j.id == id)
                        .context("没有该计算任务")?
                };
                if method == "cancel" {
                    j.stop()
                }
                self.job_view(j, method == "job", method == "job-progress")
            }
            "preview" => {
                let j = jobs::job(&mut self.tasks, p)?;
                let file = p["candidate"].as_str().filter(|s| !s.is_empty());
                let mut scene = j.preview(file)?;
                if p["difference"] == true {
                    ensure!(file.is_none(), "差值图预览使用本轮精修的首选结果");
                    let g = map_for_job(&mut self.candidate_map, j)?;
                    scene["grid"] = json!(g);
                    scene["preview_id"] = json!(j.id);
                }
                scene
            }
            "run" => {
                ensure!(
                    self.tasks.iter().filter(|j| !j.done()).count() < 4,
                    "已有四个任务在计算"
                );
                let mut req: Run = serde_json::from_value(p.clone())?;
                if req.engine.is_empty() {
                    req.engine = "default".into()
                }
                let wait = p["wait"] == true;
                let task = Job::start(
                    &self.config,
                    req,
                    &self.session,
                    &self.id,
                    self.base.join("runs"),
                    !wait,
                )?;
                let out = self.job_view(&task, wait, false);
                if self.tasks.len() >= 300
                    && let Some(i) = self.tasks.iter().position(Job::done)
                {
                    self.tasks.remove(i);
                }
                self.tasks.push(task);
                out
            }
            "apply" => {
                let a = jobs::job(&mut self.tasks, p)?.apply(
                    &mut self.session,
                    &self.id,
                    p["candidate"].as_str(),
                )?;
                return self.updated(a);
            }
            "interpret" => edit::language::interpret(&self.session, text(p, "line")?)?,
            "query" => {
                let mut copy = self.session.clone();
                let a = copy.command(text(p, "line")?)?;
                ensure!(
                    copy.revision == self.session.revision
                        && !a.edit
                        && matches!(a.kind.as_str(), "message" | "result" | "help"),
                    "请通过 command 执行编辑或外部操作"
                );
                json!(a)
            }
            "command" => {
                let a = self.client_command(text(p, "line")?)?;
                return self.updated(a);
            }
            "select" => {
                let items = p["items"].as_array().context("items 应为位点列表")?;
                self.session.pick(items)?;
                return self.updated(Answer::event(
                    "selection",
                    self.session.state.selection.len(),
                ));
            }
            "edit" => {
                let batch = p["patches"]
                    .as_array()
                    .cloned()
                    .unwrap_or_else(|| vec![p.clone()]);
                ensure!(
                    !batch.is_empty() && batch.len() <= 200000,
                    "未选择位点或列表过长"
                );
                let a = self.session.transaction("edit sites", |s| {
                    for x in &batch {
                        edit::edit_atoms::patch(&mut s.state, index(x, "site")?, x)?;
                    }
                    Ok(Answer::mutation(format!("已更新 {} 个位点", batch.len())))
                })?;
                return self.updated(a);
            }
            "metadata" => {
                let a = self.session.transaction("edit metadata", |s| {
                    let mut updated = false;
                    if let Some(q) = p.get("cell") {
                        let params: [f64; 6] = serde_json::from_value(q.clone())?;
                        let mut values = params.iter().map(f64::to_string).collect::<Vec<_>>();
                        if let Some(w) = p["wavelength"].as_f64() {
                            values.insert(0, w.to_string())
                        }
                        edit::transform::run(
                            &mut s.state,
                            "cellset",
                            &values.iter().map(String::as_str).collect::<Vec<_>>(),
                        )?;
                        updated = true;
                    } else if let Some(w) = p["wavelength"].as_f64() {
                        s.state.model.wavelength = w;
                        updated = true;
                    }
                    if let Some(name) = p["group"]
                        .as_str()
                        .filter(|name| *name != s.state.model.group)
                    {
                        edit::transform::run(&mut s.state, "sgs", &[name])?;
                        updated = true;
                    }
                    let m = &mut s.state.model;
                    if let Some(title) = p["title"].as_str() {
                        ensure!(
                            title.len() <= 2000 && !title.contains(['\r', '\n']),
                            "标题无效"
                        );
                        m.title = title.into()
                    }
                    if let Some(x) = p["z"].as_f64() {
                        m.z = x
                    }
                    if let Some(k) = p["probe"].as_str() {
                        let probe = crate::radiation::Probe::from_name(k)?;
                        ensure!(
                            probe == m.probe() || !m.nonstandard_sfac(),
                            "当前含有自定义 SFAC。切换前请执行 probe 类型 -reset 重置散射系数"
                        );
                        probe.set(m);
                        updated = true;
                    }
                    if let Some(f) = p["composition"].as_str() {
                        m.sfac.clear();
                        m.unit.clear();
                        set_composition(m, f)?;
                        updated = true
                    }
                    if let Some(o) = p["fields"].as_object() {
                        for (k, v) in o {
                            ensure!(
                                k.len() <= 120
                                    && k.bytes().all(|c| c.is_ascii_alphanumeric()
                                        || matches!(c, b'_' | b'-' | b'/' | b'.')),
                                "无效字段"
                            );
                            if v.is_null() {
                                m.metadata.remove(k);
                            } else {
                                let t = v.as_str().context("元数据应为字符串")?;
                                ensure!(t.len() <= 65536, "字段过长");
                                m.metadata.insert(k.clone(), t.into());
                            }
                        }
                    }
                    if let Some(tables) = p.get("tables") {
                        let tables: Vec<io::records::CifTable> =
                            serde_json::from_value(tables.clone())?;
                        let mut all = std::collections::BTreeSet::new();
                        for t in &tables {
                            t.validate()?;
                            for k in &t.fields {
                                ensure!(all.insert(k.clone()), "重复的表格字段 _{k}");
                                m.metadata.remove(k);
                            }
                        }
                        m.cif_tables = tables;
                    }
                    Ok(if updated {
                        Answer::mutation("晶体参数已更新")
                    } else {
                        Answer::say("项目信息已更新").remember()
                    })
                })?;
                return self.updated(a);
            }
            "camera" => {
                let q = &p["orientation"];
                for (k, n) in [("quaternion", 4usize), ("target", 3)] {
                    ensure!(
                        q[k].as_array().is_some_and(|v| v.len() == n
                            && v.iter().all(|x| x.as_f64().is_some_and(|a| a.abs() < 1e8))),
                        "相机参数无效"
                    )
                }
                self.session.state.view.orientation = Some(q.clone());
                self.session.state.view.zoom = p["zoom"].as_f64().unwrap_or(1.).clamp(0.01, 100.);
                json!(true)
            }
            "replace" => {
                let kind = text(p, "format")?;
                let input = text(p, "content")?;
                let m = io::read(kind, input)?;
                let a = self.session.transaction(&format!("edit {kind}"), |s| {
                    if s.state.data.is_none() && s.state.fcf.is_some() {
                        s.state.data = s.state.fcf.clone()
                    }
                    if matches!(kind.to_ascii_lowercase().as_str(), "p4p" | "crs")
                        && !s.state.model.atoms.is_empty()
                    {
                        let ops = s.state.model.ops.clone();
                        s.state.check_mask_frame(&m.cell, &ops);
                        let old = &mut s.state.model;
                        if kind.eq_ignore_ascii_case("crs") {
                            ensure!(
                                m.ops.len() == old.ops.len()
                                    && m.ops
                                        .iter()
                                        .all(|op| old.ops.iter().any(|o| o.xyz() == op.xyz())),
                                "请用 sg 命令修改已有模型的空间群"
                            );
                            ensure!(
                                m.sfac == old.sfac && m.unit == old.unit,
                                "请在结构编辑器的 INS 页面修改 SFAC 和 UNIT"
                            );
                            old.metadata
                                .retain(|k, _| !k.starts_with("crs.") || k == "crs.mm");
                            old.metadata.extend(
                                m.metadata
                                    .iter()
                                    .filter(|(k, _)| k.starts_with("crs."))
                                    .map(|(k, v)| (k.clone(), v.clone())),
                            );
                        } else {
                            io::instrument::import_metadata(old, &m, true)?;
                        }
                        old.title = m.title;
                        old.cell = m.cell;
                        old.wavelength = m.wavelength;
                        old.z = m.z;
                        old.extra.retain(|l| io::shelx::key(l) != "ZERR");
                        old.extra
                            .extend(m.extra.into_iter().filter(|l| io::shelx::key(l) == "ZERR"));
                        for a in &mut old.atoms {
                            if let Some(u) = a.aniso {
                                a.u = old.cell.cart_u(u).trace() / 3.
                            }
                        }
                        return Ok(Answer::mutation("已更新晶胞和实验信息，保留原子及空间群"));
                    }
                    let keep = s.state.fab.is_some();
                    s.state.check_mask_frame(&m.cell, &m.ops);
                    let reset = keep && s.state.fab.is_none();
                    s.state.replace_model(m);
                    if reset {
                        s.state.clear_mask();
                        s.state
                            .model
                            .notes
                            .push("晶胞或对称性已改变，请重新计算溶剂掩膜".into())
                    }
                    Ok(Answer::mutation("已应用文件修改"))
                })?;
                return self.updated(a);
            }
            "reflection-edit" => {
                let a = self
                    .session
                    .transaction("edit HKL", |s| edit_rows(&mut s.state, p))?;
                return self.updated(a);
            }
            "compare" => {
                let before = state.model.clone();
                let other = if p["id"].is_string() {
                    jobs::job(&mut self.tasks, p)?
                        .outcome()?
                        .model
                        .clone()
                        .context("没有备选结构")?
                } else {
                    self.session
                        .undo
                        .last()
                        .context("没有可供比较的上个版本")?
                        .state
                        .model
                        .clone()
                };
                compare(&before, &other)
            }
            "open" | "overlay" | "attach" | "blocks" | "importfrag" | "update"
            | "update-preview" => {
                let list = p["files"].as_array().context("需要 files 数组")?;
                let mut files = vec![];
                for f in list {
                    files.push((
                        text(f, "name")?.into(),
                        text(f, "content")?.as_bytes().to_vec(),
                    ))
                }
                return self.load_options(method, files, p["block"].as_str(), &p["options"]);
            }
            "example" => {
                if let Some(id) = &self.demo {
                    if id != &self.id {
                        self.switch(&id.clone())?
                    }
                } else {
                    self.new_document(Session::example()?)?;
                    self.demo = Some(self.id.clone())
                }
                return self.updated(Answer::event("opened", ()));
            }
            "new" => {
                let name = p["name"].as_str().unwrap_or("Untitled.ins");
                ensure!(edit::safe_name(name), "项目名无效");
                let g = group(p["group"].as_str().unwrap_or("P 1")).context("无法识别空间群")?;
                let cell = Cell::new(serde_json::from_value(p["cell"].clone())?)?;
                let mut model = Model::new(name, cell, group_ops(g));
                model.z = p["z"].as_f64().unwrap_or(1.);
                model.wavelength = p["wavelength"].as_f64().unwrap_or(0.71073);
                if let Some(k) = p["probe"].as_str() {
                    crate::radiation::Probe::from_name(k)?.set(&mut model)
                }
                if let Some(f) = p["composition"].as_str().filter(|f| !f.trim().is_empty()) {
                    set_composition(&mut model, f)?
                }
                self.new_document(Session::new(name, model, None))?;
                return self.updated(Answer::event("opened", ()));
            }
            "job-map" => {
                let j = jobs::job(&mut self.tasks, p)?;
                ensure!(
                    j.project == self.id && j.revision == self.session.revision,
                    "请在计算时的原项目和版本中打开密度图"
                );
                ensure!(
                    j.outcome()?.details["ariadne_do"]["grid"]["name"] == "density.ccp4",
                    "此任务没有生成密度图"
                );
                let raw = j.file("density.ccp4")?;
                let mut grid = crate::density::Grid::from_ccp4(&self.session.state.model, &raw)?;
                grid.kind = if j.req.action == "patterson" {
                    "patterson"
                } else {
                    j.req.options["map_type"].as_str().unwrap_or("difference")
                }
                .into();
                grid.peaks = grid.extrema(&self.session.state.model, 30, 0.5);
                grid.info = json!({"source":"Ariadne Do","job":j.id,"selection":j.req.options["selection"]});
                self.session.grid = Some(std::sync::Arc::new(grid));
                return self.updated(Answer::say("已载入 Ariadne Do 密度图"));
            }
            "open-workflow" => {
                let out = jobs::job(&mut self.tasks, p)?.outcome()?;
                let mut copy = out
                    .branch
                    .as_deref()
                    .context("请选择已完成的计算脚本")?
                    .clone();
                copy.restored = true;
                self.new_document(copy)?;
                return self.updated(Answer::event("opened", ()));
            }
            "switch" => {
                self.switch(text(p, "id")?)?;
                return self.updated(Answer::event("opened", ()));
            }
            "close" => {
                let id = text(p, "id")?;
                ensure!(
                    !self.tasks.iter().any(|t| t.project == id && !t.done()),
                    "请先完成或停止该项目的任务"
                );
                if self.id == id {
                    if let Some((next, item)) = self.parked.pop() {
                        self.session = item;
                        self.id = next
                    } else {
                        let name = "Untitled.ins";
                        let mut blank = Session::new(
                            name,
                            Model::new(
                                name,
                                Cell::new([10., 10., 10., 90., 90., 90.])?,
                                vec![Op::identity()],
                            ),
                            None,
                        );
                        blank.gui = self.session.gui;
                        blank.configure(&self.base, &self.config);
                        blank.runtime.args = self.session.runtime.args.clone();
                        edit::appearance::defaults(&self.base, &mut blank);
                        self.id = jobs::identifier()?;
                        self.session = blank;
                    }
                } else {
                    let i = self
                        .parked
                        .iter()
                        .position(|(x, _)| x == id)
                        .context("没有这个项目")?;
                    self.parked.remove(i);
                }
                if self.demo.as_deref() == Some(id) {
                    self.demo = None
                }
                return self.updated(Answer::event("opened", ()));
            }
            "snapshot" => self.snapshot(p["label"].as_str().unwrap_or(&self.session.name))?,
            "snapshots" => self.snapshots()?,
            "restore" => {
                let raw = self.snapshot_bytes(text(p, "id")?)?;
                self.new_document(project::restore(&raw)?)?;
                return self.updated(Answer::event("opened", ()));
            }
            "archive" => {
                json!({"format":"ariadne","bytes":project::serialize(&self.session)?.len()})
            }
            "shutdown" => {
                ensure!(!self.tasks.iter().any(|j| !j.done()), "尚有计算在进行");
                self.closing = true;
                json!(true)
            }
            _ => bail!("未注册的 API 方法 {method}"),
        };
        Ok(json!({"result":result}))
    }
    fn switch(&mut self, id: &str) -> Result<()> {
        if self.id == id {
            return Ok(());
        }
        let pair = self
            .parked
            .iter_mut()
            .find(|(k, _)| k == id)
            .context("没有这个项目")?;
        std::mem::swap(&mut self.id, &mut pair.0);
        std::mem::swap(&mut self.session, &mut pair.1);
        Ok(())
    }
    pub fn snapshot(&self, label: &str) -> Result<Value> {
        let base = self.base.join("snapshots");
        let b = project::serialize(&self.session)?;
        let t = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)?
            .as_millis() as u64;
        let id = format!("{t}-{}", jobs::identifier()?);
        let meta = json!({"id":id,"label":label.chars().take(150).collect::<String>(),"name":self.session.name,"revision":self.session.revision,
            "time":t,"bytes":b.len(),"formula":self.session.state.model.formula()});
        project::atomic_save(&base.join(format!("{id}.ariadne")), &b, false)?;
        project::atomic_save(
            &base.join(format!("{id}.json")),
            &serde_json::to_vec(&meta)?,
            false,
        )?;
        Ok(meta)
    }
    fn snapshots(&self) -> Result<Value> {
        let base = self.base.join("snapshots");
        let mut rows = vec![];
        if base.is_dir() {
            for entry in fs::read_dir(base)? {
                let f = entry?;
                let path = f.path();
                if path.extension().is_some_and(|x| x == "json")
                    && f.file_type()?.is_file()
                    && f.metadata()?.len() < 12000
                    && path.with_extension("ariadne").is_file()
                    && let Ok(v) = serde_json::from_slice::<Value>(&fs::read(path)?)
                {
                    rows.push(v)
                }
            }
        }
        rows.sort_by_key(|a| std::cmp::Reverse(a["time"].as_u64().unwrap_or_default()));
        Ok(json!(rows))
    }
    fn snapshot_bytes(&self, id: &str) -> Result<Vec<u8>> {
        ensure!(
            id.len() <= 64 && id.bytes().all(|x| x.is_ascii_hexdigit() || x == b'-'),
            "无效存档编号"
        );
        let p = self.base.join("snapshots").join(format!("{id}.ariadne"));
        ensure!(p.symlink_metadata()?.is_file(), "无效存档");
        Ok(fs::read(p)?)
    }
    pub fn download(&mut self, p: &Value) -> Result<Vec<u8>> {
        self.guard(p)?;
        match text(p, "format")? {
            "fcfcreate" | "fcf" => Ok(io::fcf::export(&self.session.state, p)?.into_bytes()),
            "simulated-hkl" => Ok(io::fcf::simulated(&self.session.state.model, p)?.into_bytes()),
            "cluster-xyz" => {
                let state = &self.session.state;
                let ids = if p["sites"].is_array() {
                    serde_json::from_value::<Vec<usize>>(p["sites"].clone())?
                } else {
                    state.selection.clone()
                };
                ensure!(
                    ids.iter().all(|i| *i < state.model.atoms.len()),
                    "簇中心的位点编号超出范围"
                );
                Ok(crate::engine::har::cluster(
                    &state.model,
                    &ids,
                    p["radius"].as_f64().unwrap_or(12.),
                )?
                .into_bytes())
            }
            "cifextract" => crate::publication::extracted(
                &self.session,
                p["source"].as_str(),
                p["block"].as_str(),
            ),
            "project-file" => Ok(self
                .session
                .project_file(text(p, "source")?)?
                .as_ref()
                .clone()),
            "original" => Ok(self
                .session
                .originals
                .get(text(p, "name")?)
                .context("原文件不存在")?
                .as_ref()
                .clone()),
            "job" => jobs::job(&mut self.tasks, p)?.file(text(p, "name")?),
            "snapshot" => self.snapshot_bytes(text(p, "id")?),
            "reciprocal" => reciprocal(&self.session.state),
            "surface" | "obj" => {
                let bounds = if p["bounds"].is_array() {
                    serde_json::from_value(p["bounds"].clone())?
                } else {
                    [0., 1., 0., 1., 0., 1.]
                };
                let level = p["level"].as_f64().context("需要等值面阈值")?;
                let preview;
                let (model, g) = if let Some(id) = p.get("preview_id") {
                    let name = id.as_str().context("需要候选精修任务编号")?;
                    let j = self
                        .tasks
                        .iter()
                        .find(|j| j.id == name)
                        .context("没有该候选任务")?;
                    preview = j.outcome()?;
                    (
                        preview.model.as_ref().context("没有候选模型")?,
                        map_for_job(&mut self.candidate_map, j)?,
                    )
                } else {
                    (
                        &self.session.state.model,
                        self.session.grid.as_deref().context("请先生成等值面")?,
                    )
                };
                let t = crate::surface::contour(model, g, level, bounds, p["negative"] == true)?;
                if p["format"] == "obj" {
                    Ok(t.obj().into_bytes())
                } else {
                    Ok(t.bytes())
                }
            }
            format => report::export(&self.session, format),
        }
    }
}
// Cache just one preview grid. All lookups carry the immutable job ID so
// simultaneous viewers can never render a surface from another refinement.
fn map_for_job<'a>(
    cache: &'a mut Option<(String, crate::density::Grid)>,
    j: &Job,
) -> Result<&'a crate::density::Grid> {
    if !cache.as_ref().is_some_and(|(id, _)| *id == j.id) {
        *cache = Some((j.id.clone(), j.preview_grid()?));
    }
    Ok(&cache.as_ref().unwrap().1)
}
fn set_composition(m: &mut Model, f: &str) -> Result<()> {
    if !f.trim().is_empty() {
        crate::chemistry::Formula::parse(f)?.declare(m)
    }
    Ok(())
}
fn reflection_view(s: &State, p: &Value) -> Result<Value> {
    let d = s.data()?;
    let m = &s.model;
    if p["summary"] == true {
        return d.stats(
            m,
            p["friedel"]
                .as_bool()
                .unwrap_or_else(|| crate::quality::friedel(m)),
        );
    }
    let filter = p["hkl"].as_array();
    let start = p["start"].as_u64().unwrap_or_default() as usize;
    let size = p["size"].as_u64().unwrap_or(100).clamp(1, 5000) as usize;
    let mut n = 0;
    let mut rows = vec![];
    let orbit = if p["equivalent"] == true {
        let h: H = serde_json::from_value(p["hkl"].clone()).context("等价反射需要完整的 h k l")?;
        ensure!(
            h.iter().all(|v| v.unsigned_abs() <= 1_000_000),
            "反射指数过大"
        );
        let mut set = std::collections::HashSet::new();
        for op in &m.ops {
            let related = op.reciprocal(h);
            set.insert(related);
            if p["friedel"] == true {
                set.insert(related.map(|x| x.wrapping_neg()));
            }
        }
        Some(set)
    } else {
        None
    };
    let include = if p["merge_only"] == true || !p["shell"].is_null() {
        ensure!(d.format != 5, "HKLF 5 请按重叠组查看");
        let shell = if p["shell"].is_null() {
            None
        } else {
            Some(
                p["shell"]
                    .as_u64()
                    .filter(|k| (1..=10).contains(k))
                    .context("分辨率区间编号应为 1 到 10")? as usize
                    - 1,
            )
        };
        let method = crate::reflections::shelx_merge(m, &Value::Null)?;
        let lo = d
            .usable_indices(m, method)
            .map(|(_, r)| m.cell.d(r.h))
            .fold(f64::INFINITY, f64::min);
        let friedel = p["merge_friedel"]
            .as_bool()
            .unwrap_or_else(|| crate::quality::friedel(m));
        let mut keep = vec![false; d.rows.len()];
        for (i, r) in d.usable_indices(m, method) {
            if m.is_absent(r.h) {
                continue;
            }
            keep[i] = shell.is_none_or(|idx| {
                let h = crate::reflections::canonical(&m.ops, r.h, friedel);
                crate::reflections::shells::index(lo, m.cell.d(h)) == idx
            });
        }
        Some(keep)
    } else {
        None
    };
    let mode = if d.format == 5 {
        0
    } else {
        crate::reflections::merge_mode(m)
    };
    for (i, r) in d.rows.iter().enumerate() {
        if include.as_ref().is_some_and(|v| !v[i]) {
            continue;
        }
        if let Some(o) = &orbit {
            if !o.contains(&r.h) {
                continue;
            }
        } else if let Some(q) = filter
            && q.iter()
                .take(3)
                .enumerate()
                .any(|(j, v)| v.as_i64().is_some_and(|t| t != r.h[j] as i64))
        {
            continue;
        }
        let index = crate::reflections::shelx_index(m, r.h, mode);
        let omit = m.omit.contains(&index);
        let ok = match p["filter"].as_str().unwrap_or_default() {
            "absences" => m.is_absent(r.h),
            "omitted" => omit || r.excluded,
            "weak" => r.i <= 2. * r.sig,
            "strong" => r.i > 2. * r.sig,
            "negative" => r.i < 0.,
            "overlap" => r.batch < 0,
            _ => true,
        };
        if !ok {
            continue;
        }
        if n >= start && rows.len() < size {
            rows.push(json!({"index":i+1,"source_row":r.source_row,"hkl":r.h,"i":r.i,"sigma":r.sig,"batch":r.batch,"excluded":r.excluded,"omitted":omit,"omit_hkl":index,"d":m.cell.d(r.h),"absent":m.is_absent(r.h),"fc":r.fc,"phase":r.phase}))
        }
        n += 1
    }
    Ok(json!({"count":n,"start":start,"rows":rows}))
}
/// 10 little-endian Float32 values per observation. No merging or synthetic mates.
fn reciprocal(s: &State) -> Result<Vec<u8>> {
    let d = s.data()?;
    let m = &s.model;
    let mut b = Vec::with_capacity(d.rows.len() * 40);
    let mode = if d.format == 5 {
        0
    } else {
        crate::reflections::merge_mode(m)
    };
    for row in &d.rows {
        let h = row.h;
        let p = m.cell.inv.transpose() * v(h);
        let flags = (row.excluded as u32)
            | ((crate::reflections::omitted(m, h, mode) as u32) << 1)
            | ((m.is_absent(h) as u32) << 2);
        for x in [
            p.x,
            p.y,
            p.z,
            h[0] as f64,
            h[1] as f64,
            h[2] as f64,
            row.i,
            row.sig,
            row.batch as f64,
            flags as f64,
        ] {
            b.extend((x as f32).to_le_bytes())
        }
    }
    Ok(b)
}
fn edit_rows(s: &mut State, p: &Value) -> Result<Answer> {
    let d = s.data.as_mut().context("请载入 HKL")?;
    let data = Arc::make_mut(d);
    let k = index(p, "index")?.checked_sub(1).context("行号从 1 开始")?;
    ensure!(k < data.rows.len(), "行号超出范围");
    let mut start = k;
    let mut end = k;
    if data.format == 5 {
        while start > 0 && data.rows[start - 1].batch < 0 {
            start -= 1
        }
        while end + 1 < data.rows.len() && data.rows[end].batch < 0 {
            end += 1
        }
        ensure!(data.rows[end].batch > 0, "观测组不完整")
    }
    if let Some(h) = p.get("hkl") {
        data.rows[k].h = serde_json::from_value(h.clone())?
    }
    for r in &mut data.rows[start..=end] {
        if let Some(x) = p["excluded"].as_bool() {
            r.excluded = x
        }
        if let Some(t) = p["i"].as_f64() {
            r.i = t
        }
        if let Some(t) = p["sig"].as_f64() {
            ensure!(t > 0., "σ 应大于零");
            r.sig = t
        }
    }
    Ok(Answer::mutation(format!(
        "已更新反射行 {}–{}",
        start + 1,
        end + 1
    )))
}
fn compare(a: &Model, b: &Model) -> Value {
    let mut changes = vec![];
    let map = b
        .atoms
        .iter()
        .map(|x| (x.key().to_uppercase(), x))
        .collect::<std::collections::BTreeMap<_, _>>();
    for x in &a.atoms {
        if let Some(y) = map.get(&x.key().to_uppercase()) {
            changes.push(json!({"site":x.key(),"distance":a.cell.closest(y.p-x.p).2,"delta_U":y.u-x.u,"delta_occ":y.occ-x.occ,"elements":[x.el,y.el]}))
        }
    }
    changes.sort_by(|x, y| {
        y["distance"]
            .as_f64()
            .unwrap_or_default()
            .total_cmp(&x["distance"].as_f64().unwrap_or_default())
    });
    json!({"current":a.metrics,"other":b.metrics,"same_cell":a.cell.params==b.cell.params,"shared_sites":changes.len(),"changes":changes})
}
