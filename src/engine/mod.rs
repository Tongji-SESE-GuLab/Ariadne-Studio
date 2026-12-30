//! External programs are isolated in per-run directories. Registration is
//! read only from local configuration, never from a crystal or a project file.
pub mod ariadne_do;
pub mod guest;
pub mod har;
mod pipeline;
pub mod plugin;
pub mod pro;
mod pro_motion;
mod pro_restraints;
use crate::{crystal::*, io, reflections::Data, scattering};
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::BTreeMap,
    env,
    fs::{self, File},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    sync::atomic::{AtomicBool, Ordering},
    time::{Duration, Instant},
};
use wait_timeout::ChildExt;

#[derive(Clone, Debug, Default, Deserialize, Serialize)]
pub struct Plugin {
    pub id: String,
    pub title: String,
    pub program: PathBuf,
    #[serde(default)]
    pub args: Vec<String>,
    pub actions: Vec<String>,
    #[serde(default)]
    pub env: BTreeMap<String, String>,
    #[serde(default)]
    pub schemas: BTreeMap<String, Value>,
}
#[derive(Clone, Debug, Deserialize, Serialize)]
#[serde(default)]
pub struct Config {
    pub solve: String,
    pub refine: String,
    pub analysis: String,
    pub paths: BTreeMap<String, PathBuf>,
    pub plugins: Vec<Plugin>,
    pub timeout: u64,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            solve: "ariadne-pro".into(),
            refine: "ariadne-pro".into(),
            analysis: "ariadne-do".into(),
            paths: BTreeMap::new(),
            plugins: vec![],
            timeout: 1200,
        }
    }
}
pub fn home() -> PathBuf {
    env::var_os(if cfg!(windows) { "USERPROFILE" } else { "HOME" })
        .map(PathBuf::from)
        .unwrap_or_else(env::temp_dir)
}
pub fn root() -> PathBuf {
    env::var_os("ARIADNE_STUDIO_HOME")
        .map(PathBuf::from)
        .unwrap_or_else(|| home().join(".ariadne-studio"))
}
fn find_path(name: &str) -> Option<PathBuf> {
    let names = if cfg!(windows) {
        vec![format!("{name}.exe"), name.into()]
    } else {
        vec![name.into()]
    };
    let mut dirs = vec![home().join("CrystallographyPrograms"), home().join("olex2")];
    if let Some(path) = env::var_os("PATH") {
        dirs.extend(env::split_paths(&path).filter(|p| p.is_absolute()))
    }
    dirs.extend([
        PathBuf::from("/opt/homebrew/bin"),
        PathBuf::from("/usr/local/bin"),
    ]);
    for dir in dirs {
        for n in &names {
            let p = dir.join(n);
            if p.is_file() {
                return Some(p);
            }
        }
    }
    None
}
fn linked_runtime() -> Option<Value> {
    let path = root().join("engines/ariadne-pro/runtime.json");
    serde_json::from_slice(&fs::read(path).ok()?).ok()
}
fn program(name: &str, config: &Config) -> Option<PathBuf> {
    if let Some(p) = config.paths.get(name) {
        return p.is_file().then(|| p.clone());
    }
    let uppercase = name.to_ascii_uppercase();
    let key = match name {
        "ariadne-pro" => "ARIADNE_PRO_PYTHON",
        "olex2c" => "OLEX2C",
        "ariadne-do" => "ARIADNE_DO",
        _ => &uppercase,
    }
    .to_owned();
    if let Some(p) = env::var_os(key) {
        let p = PathBuf::from(p);
        return p.is_file().then_some(p);
    }
    if name == "ariadne-do" {
        let exe = if cfg!(windows) {
            "ariadne-do.exe"
        } else {
            "ariadne-do"
        };
        for dir in [
            root().join("engines/ariadne-do"),
            home().join(".ariadne-studio/engines/ariadne-do"),
            home().join("CrystallographyPrograms/ariadne-do"),
            home().join("AppData/Local/Programs/Ariadne Do"),
            home().join(".local"),
        ] {
            for p in [dir.join("bin").join(exe), dir.join(exe)] {
                if p.is_file() {
                    return Some(p);
                }
            }
        }
    }
    if name == "ariadne-pro" {
        if let Some(path) = linked_runtime()
            .and_then(|runtime| runtime["interpreter"].as_str().map(PathBuf::from))
            .filter(|p| p.is_absolute() && p.is_file())
        {
            return Some(path);
        }
        for rel in [
            "CrystallographyPrograms/ariadne-pro-env",
            "CrystallographyPrograms/ariadne-pro/venv/Scripts/python.exe",
            ".venvs/ariadne-pro/bin/python",
            ".venvs/ariadne-pro/Scripts/python.exe",
        ] {
            let p = home().join(rel);
            if p.is_file() {
                return Some(p);
            }
        }
        return find_path("ariadne-pro-env");
    }
    if name == "nosphera2" {
        let exe = if cfg!(windows) {
            "NoSpherA2.exe"
        } else {
            "NoSpherA2"
        };
        for dir in [
            root().join("engines/nosphera2"),
            home().join(".ariadne-studio/engines/nosphera2"),
            home().join("CrystallographyPrograms/olex2-1.5/olex2.app/Contents/MacOS"),
            PathBuf::from("/Applications/olex2.app/Contents/MacOS"),
            home().join("olex2"),
        ] {
            let p = dir.join(exe);
            if p.is_file() {
                return Some(p);
            }
        }
        if let Some(p) = find_path("NoSpherA2") {
            return Some(p);
        }
    }
    if name == "olex2c" {
        for root in [
            home().join("CrystallographyPrograms/olex2-1.5/olex2.app/Contents/MacOS"),
            PathBuf::from("/Applications/olex2.app/Contents/MacOS"),
            home().join("olex2"),
        ] {
            for n in ["olex2c_exe", "olex2c.exe", "olex2c"] {
                if root.join(n).is_file() {
                    return Some(root.join(n));
                }
            }
        }
    }
    find_path(name)
}
impl Config {
    pub fn load() -> Result<Self> {
        let path = env::var_os("ARIADNE_STUDIO_CONFIG")
            .map(PathBuf::from)
            .unwrap_or_else(|| root().join("config.json"));
        let mut cfg: Self = if path.exists() {
            serde_json::from_slice(&fs::read(&path)?).context("config.json 无效")?
        } else {
            Self::default()
        };
        plugin::load(&mut cfg, &root())?;
        Ok(cfg)
    }
    pub fn list(&self) -> Value {
        let mut list = vec![];
        for (id, title, actions) in [
            (
                "ariadne-pro",
                "Ariadne Pro",
                vec![
                    "inspect",
                    "solve",
                    "autosolve",
                    "refine",
                    "joint-refine",
                    "symmetry",
                    "absolute",
                    "capabilities",
                    "twin-solve",
                    "guest",
                ],
            ),
            ("shelxt", "SHELXT", vec!["solve"]),
            ("shelxs", "SHELXS", vec!["solve"]),
            ("shelxl", "SHELXL", vec!["refine"]),
            ("nosphera2", "NoSpherA2", vec!["har"]),
            ("platon", "PLATON", vec!["check"]),
            ("olex2c", "Olex2 console", vec!["reference"]),
        ] {
            let exe = program(id, self);
            let mut info = json!({"id":id,"title":title,"available":exe.is_some(),"path":exe,"actions":actions,"kind":"local"});
            if id == "ariadne-pro"
                && env::var_os("ARIADNE_PRO_HOME").is_none()
                && let Some(runtime) = linked_runtime()
            {
                info["runtime"] = runtime;
            }
            if id == "nosphera2" {
                info["pyscf"] = json!(har::python(self))
            }
            list.push(info);
        }
        list.insert(1,json!({"id":"rust","title":"Rust · Studio","available":true,"actions":["solve","autosolve","refine","joint-refine","symmetry","absolute","twins","testr"],"kind":"builtin","path":"内置晶体学内核"}));
        if !self.plugins.iter().any(|p| p.id == "ariadne-do") {
            let exe = program("ariadne-do", self);
            list.insert(2,json!({"id":"ariadne-do","title":"Ariadne Do","kind":"local","available":exe.is_some(),
                "actions":ariadne_do::ACTIONS,"path":exe,"protocol":"ariadne-do/cli","schemas":ariadne_do::schemas()}));
        }
        for p in &self.plugins {
            list.push(json!({"id":p.id,"title":p.title,"kind":"plugin","available":p.program.is_file(),"path":p.program,"actions":p.actions,"schemas":p.schemas}));
        }
        json!({"default":{"solve":self.solve,"refine":self.refine,"analysis":self.analysis},"engines":list,"protocol":"studio.engine/1"})
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Run {
    #[serde(default)]
    pub engine: String,
    pub action: String,
    #[serde(default)]
    pub options: Value,
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Outcome {
    #[serde(skip)]
    pub(crate) branch: Option<std::sync::Arc<crate::edit::Session>>,
    #[serde(skip)]
    pub agreement: Option<std::sync::Arc<crate::quality::agreement::Table>>,
    pub engine: String,
    pub action: String,
    pub model: Option<Model>,
    pub details: Value,
    pub notes: Vec<String>,
    pub files: Vec<String>,
    pub elapsed: f64,
}
impl Outcome {
    pub fn new(run: &Run) -> Self {
        Self {
            branch: None,
            agreement: None,
            engine: run.engine.clone(),
            action: run.action.clone(),
            model: None,
            details: json!({}),
            notes: vec![],
            files: vec![],
            elapsed: 0.,
        }
    }
}
pub fn tail(s: &str, n: usize) -> String {
    let len = s.chars().count();
    s.chars().skip(len.saturating_sub(n)).collect()
}
fn text_file(p: &Path) -> String {
    fs::read(p)
        .map(|b| String::from_utf8_lossy(&b).into_owned())
        .unwrap_or_default()
}
fn markers(s: &str, out: &mut Metrics) {
    for (re, target) in [
        (r"(?i)wR2\s*=\s*([0-9.]+)", &mut out.wr2),
        (r"(?i)GooF\s*=\s*(?:S\s*=\s*)?([0-9.]+)", &mut out.gof),
        (
            r"(?i)Max\.\s*(?:shift/?(?:esd|su)?)\s*=\s*([0-9.]+)",
            &mut out.shift,
        ),
    ] {
        if let Some(x) = regex::Regex::new(re).unwrap().captures_iter(s).last() {
            *target = x[1].parse().ok()
        }
    }
}
fn invoke(
    c: Command,
    dir: &Path,
    cancel: &AtomicBool,
    timeout: u64,
    stdin: Option<&Path>,
) -> Result<String> {
    Ok(invoke_connected(c, dir, cancel, timeout, stdin, None)?.0)
}
fn invoke_connected(
    mut c: Command,
    dir: &Path,
    cancel: &AtomicBool,
    timeout: u64,
    stdin: Option<&Path>,
    bridge: Option<pro_restraints::Channel>,
) -> Result<(String, Option<Value>)> {
    let start = Instant::now();
    let log = File::create(dir.join("run.log"))?;
    c.current_dir(dir)
        .stdout(Stdio::from(log.try_clone()?))
        .stderr(Stdio::from(log))
        .stdin(if let Some(p) = stdin {
            Stdio::from(File::open(p)?)
        } else {
            Stdio::null()
        });
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        c.creation_flags(0x08000000);
    }
    if bridge.is_some() {
        c.env("ARIADNE_RESTRAINT_PIPE", "1")
            .stdin(Stdio::piped())
            .stdout(Stdio::piped());
    }
    let mut child = c.spawn().context("启动本地计算引擎失败")?;
    let worker = bridge.map(|bridge| {
        let input = child.stdout.take().unwrap();
        let output = child.stdin.take().unwrap();
        std::thread::spawn(move || bridge.run(input, output))
    });
    let status = loop {
        if cancel.load(Ordering::Relaxed) || start.elapsed().as_secs() >= timeout {
            let _ = child.kill();
            let _ = child.wait();
            if cancel.load(Ordering::Relaxed) {
                bail!("任务已取消")
            }
            bail!("计算超过 {timeout} 秒")
        }
        if let Some(s) = child.wait_timeout(Duration::from_millis(120))? {
            break s;
        }
    };
    let log = text_file(&dir.join("run.log"));
    let report = worker
        .map(|handle| {
            handle
                .join()
                .unwrap_or_else(|_| Err(anyhow::anyhow!("限制计算线程异常")))
        })
        .transpose();
    if !status.success() {
        let err = report.err().map(|e| format!("{e:#}")).unwrap_or_default();
        bail!("计算引擎退出 {status} {err}\n{}", tail(&log, 2400))
    }
    Ok((log, report?))
}
pub fn pro_command(path: &Path) -> Command {
    let mut c = Command::new(path);
    if path.file_name().is_some_and(|n| n == "ariadne-pro-env") {
        c.arg("python");
    }
    let source = env::var_os("ARIADNE_PRO_HOME")
        .map(PathBuf::from)
        .or_else(|| {
            let path = root().join("engines/ariadne-pro");
            path.join("native/src/ariadne_xtal/__init__.py")
                .is_file()
                .then_some(path)
        });
    if let Some(dir) = source {
        let root = if dir.join("source").is_dir() {
            dir.join("source")
        } else {
            dir
        };
        c.env("STUDIO_PRO_SOURCE", &root);
        let paths = [
            root.join("native/src"),
            root.join("native"),
            root.join("python/src"),
        ];
        if let Ok(p) = env::join_paths(paths) {
            c.env("PYTHONPATH", p);
        }
    }
    c.args(["-B", "studio_pro.py"])
        .env("OPENBLAS_NUM_THREADS", "2")
        .env("MKL_NUM_THREADS", "2")
        .env("VECLIB_MAXIMUM_THREADS", "2")
        .env("OMP_NUM_THREADS", "2")
        .env("PYTHONUTF8", "1");
    c
}
pub fn run(
    cfg: &Config,
    req: &Run,
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<Outcome> {
    run_with_input(cfg, req, m, d, fab, None, dir, cancel)
}
pub(crate) fn run_with_input(
    cfg: &Config,
    req: &Run,
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    wave: Option<(&str, &[u8])>,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<Outcome> {
    let start = Instant::now();
    m.validate()?;
    ensure!(
        !dir.exists() || dir.read_dir()?.next().is_none(),
        "运行目录已经含有数据"
    );
    fs::create_dir_all(dir)?;
    fs::write(dir.join("operation.json"), serde_json::to_vec_pretty(req)?)?;
    let mut out = Outcome::new(req);
    let timeout = cfg.timeout.clamp(2, 86400);
    let engine = req.engine.as_str();
    let action = req.action.as_str();
    let o = &req.options;
    // Resolve overrides on a private copy, so the fitted and later
    // re-evaluated model use the same omissions and merge setting.
    let mut configured;
    let m = if matches!(action, "refine" | "har")
        && matches!(engine, "rust" | "ariadne-pro" | "nosphera2" | "shelxl")
        && (o["merge_mode"].is_number() || o["merge"].is_boolean())
    {
        let current = crate::reflections::merge_mode(m);
        let mode = if !o["merge_mode"].is_null() {
            o["merge_mode"]
                .as_u64()
                .filter(|n| *n <= 4)
                .context("MERG 需要 0 至 4 的整数")? as u8
        } else if o["merge"] == false {
            0
        } else if current == 0 {
            2
        } else {
            current
        };
        if current != mode {
            configured = m.clone();
            configured.cards.retain(|l| io::shelx::key(l) != "MERG");
            configured.cards.push(format!("MERG {mode}"));
            &configured
        } else {
            m
        }
    } else {
        m
    };
    if m.tsc.is_some()
        && matches!(
            action,
            "refine" | "joint-refine" | "absolute" | "solve" | "autosolve"
        )
        && engine != "rust"
    {
        bail!("当前散射表已启用，请用 Rust 精修或用 tsc off 切回常规散射模型")
    }
    let plugin = cfg.plugins.iter().find(|p| p.id == engine);
    let binary = if engine == "rust" {
        PathBuf::new()
    } else if let Some(p) = plugin {
        ensure!(
            p.actions.iter().any(|x| x == action),
            "扩展 {} 未声明 {action}",
            p.id
        );
        p.program.clone()
    } else {
        program(engine, cfg).with_context(|| format!("未找到 {engine}，请在设置中检查路径"))?
    };
    if engine == "rust" {
        ensure!(
            matches!(
                action,
                "solve"
                    | "autosolve"
                    | "refine"
                    | "joint-refine"
                    | "symmetry"
                    | "absolute"
                    | "twins"
                    | "testr"
            ),
            "未知的内置计算 {action}"
        );
        let data = d.context("请载入 HKL 或 FCF")?;
        fs::write(dir.join("input.cif"), io::write(m, "cif")?)?;
        fs::write(dir.join("input.json"), serde_json::to_vec(m)?)?;
        fs::write(dir.join("input.csv"), data.csv())?;
        if let Some(t) = &m.tsc {
            ensure!(
                !matches!(action, "solve" | "autosolve"),
                "散射表与已知位点相连，重新解结构前请先用 tsc off"
            );
            fs::write(dir.join("input.tscb"), t.binary())?;
        }
        if matches!(action, "symmetry" | "absolute" | "twins" | "testr") {
            out.details = match action {
                "twins" => crate::twins::screen(m, data, o, cancel)?,
                "testr" => crate::nonmero::search(m, data, o, cancel)?,
                "absolute" => crate::twins::absolute(m, data, o)?,
                _ => crate::symmetry::rank(m, data, o, cancel)?,
            };
            fs::write(
                dir.join(format!("{action}.json")),
                serde_json::to_vec_pretty(&out.details)?,
            )?;
        } else if matches!(action, "solve" | "autosolve") {
            crate::native::solve::run(&mut out, m, data, o, dir, cancel)?;
        } else {
            crate::native::ls::run(&mut out, m, data, o, fab, dir, cancel)?;
        }
    } else if engine == "ariadne-do" && plugin.is_none() {
        ariadne_do::run(&binary, &mut out, m, d, fab, o, dir, cancel, timeout)?;
    } else if engine == "nosphera2" && action == "har" {
        har::run(
            cfg,
            &binary,
            &mut out,
            m,
            d.context("请载入 HKL 或 FCF")?,
            o,
            wave,
            fab,
            dir,
            cancel,
        )?;
    } else if engine == "ariadne-pro" && action == "autosolve" && o["workflow"] == "studio-pro" {
        pipeline::run(
            cfg,
            &mut out,
            m,
            d.context("请提供 HKL 强度")?,
            o,
            dir,
            cancel,
        )?;
    } else if engine == "ariadne-pro" || plugin.is_some() {
        let (mut payload, bridge) = if engine == "ariadne-pro" {
            pro::prepare(m, d, fab, action, o)?
        } else {
            (
                json!({"schema":"studio.engine/1","action":action,"options":plugin::options(plugin.unwrap(),action,o)?,"model":m,"data":d,"structure":pro::structure(m,o,&[])}),
                None,
            )
        };
        if let Some(ns) = payload["notes"].as_array() {
            out.notes = ns
                .iter()
                .filter_map(Value::as_str)
                .map(str::to_string)
                .collect()
        }
        let mut cmd = if let Some(p) = plugin {
            fs::write(dir.join("input.cif"), io::write(m, "cif")?)?;
            if let Some(d) = d {
                fs::write(dir.join("input.hkl"), d.hkl()?)?;
            }
            payload["input"] = json!({"cif":"input.cif","hkl":d.map(|_|"input.hkl")});
            let mut c = Command::new(&binary);
            c.args(&p.args).envs(&p.env);
            c
        } else {
            // Keep commands under the Windows CreateProcess limit. The archived
            // adapter also documents the exact projection used by this job.
            fs::write(
                dir.join("studio_pro.py"),
                concat!(
                    include_str!("pro_motion.py"),
                    "\n",
                    include_str!("pro_restraints.py"),
                    "\n",
                    include_str!("pro_adp.py"),
                    "\n",
                    include_str!("pro_shelx.py"),
                    "\n",
                    include_str!("pro_guest.py"),
                    "\n",
                    include_str!("pro_corrections.py"),
                    "\n",
                    include_str!("pro_quality.py"),
                    "\n",
                    include_str!("pro.py")
                ),
            )?;
            pro_command(&binary)
        };
        cmd.env("ARIADNE_REQUEST", "request.json")
            .env("ARIADNE_RESPONSE", "response.json");
        fs::write(dir.join("request.json"), serde_json::to_vec(&payload)?)?;
        let (log, restraint_report) = invoke_connected(cmd, dir, cancel, timeout, None, bridge)?;
        let raw = dir.join("response.json");
        ensure!(
            raw.is_file() && raw.metadata()?.len() <= 512 * 1024 * 1024,
            "缺少有效的 response.json\n{}",
            tail(&log, 900)
        );
        let body: Value =
            serde_json::from_slice(&fs::read(raw)?).context("计算返回的 JSON 无效")?;
        ensure!(body["ok"] != false, "{}", body["error"]);
        if plugin.is_some() {
            ensure!(
                body.is_object() && body.get("schema").is_none_or(|x| x == "studio.engine/1"),
                "扩展响应格式应为 studio.engine/1"
            );
            if let Some(ns) = body["notes"].as_array() {
                out.notes
                    .extend(ns.iter().filter_map(Value::as_str).map(str::to_owned))
            }
        }
        let fit = if body["refinement"].is_object() {
            &body["refinement"]
        } else {
            &body
        };
        if engine == "ariadne-pro" && action == "guest" {
            out.model = guest::candidate(m, &body, &mut out.notes)?;
        } else if fit["structure"]["atoms"].is_array() {
            let mut model = pro::to_model(
                m,
                &fit["structure"],
                matches!(action, "refine" | "joint-refine"),
            )?;
            let t = &fit["metrics"];
            model.metrics = Metrics {
                r1: t["r1_gt"].as_f64(),
                r1_all: t["r1_all"].as_f64(),
                wr2: t["wr2"].as_f64(),
                gof: t["gof"].as_f64(),
                reflections: t["n_work"].as_u64().map(|v| v as usize),
                parameters: t["n_parameters"].as_u64().map(|v| v as usize),
                ..Default::default()
            };
            if let Some(scale) = fit["scale"].as_f64()
                && scale > 0.
                && !model.fvar.is_empty()
            {
                model.fvar[0] = scale.sqrt()
            }
            if engine == "ariadne-pro" && matches!(action, "refine" | "joint-refine") {
                pro::finalize(&mut model, fit, o, &mut out.notes)?;
                let proposal = crate::weighting::pro_estimate(&payload["reflections"], fit);
                crate::weighting::store(&mut model, proposal);
            }
            if engine == "ariadne-pro" && action == "twin-solve" {
                pro::finalize(&mut model, fit, &payload["options"], &mut out.notes)?;
                model.z = m.z;
                model.sfac = m.sfac.clone();
                model.unit = m.unit.clone();
            }
            if let Some(w) = fit["warnings"].as_array() {
                out.notes
                    .extend(w.iter().filter_map(Value::as_str).map(str::to_string))
            }
            if fit["success"] == false {
                out.notes.push(format!(
                    "未达到收敛判据。{}",
                    fit["message"].as_str().unwrap_or("")
                ))
            }
            out.model = Some(model);
        } else if plugin.is_some() && body["model"].is_object() {
            let mut model: Model = serde_json::from_value(body["model"].clone())?;
            model.cell = Cell::new(model.cell.params)?;
            model.validate()?;
            out.model = Some(model);
        }
        if engine == "ariadne-pro" && action == "guest" {
            out.details = json!({"guest":body["guest"]})
        } else if plugin.is_some() {
            out.details = body
        } else if matches!(
            action,
            "refine" | "joint-refine" | "solve" | "autosolve" | "twin-solve"
        ) {
            let mut summary = json!({});
            if let Some(report) = restraint_report.filter(|v| !v.is_null()) {
                summary["shelx_restraints"] = report
            }
            for key in [
                "status",
                "metrics",
                "success",
                "scale",
                "message",
                "history",
                "iteration_trace",
                "shelx_variables",
                "geometry_parameters",
                "corrections",
                "rotated_adp",
                "weight_history",
                "domain_fractions",
                "domain_fraction_estimates",
                "domain_fraction_status",
                "domain_fraction_standard_uncertainties",
                "jacobian_rank",
                "identifiable",
                "diffraction_jacobian_rank",
                "twin_fractions",
                "parameter_names",
                "standard_uncertainties",
                "independent_su",
                "last_parameter_step",
                "correlations",
                "audit",
                "decisions",
                "selected_candidate",
                "rank",
                "chi_squared",
                "gof",
            ] {
                let v = if !fit[key].is_null() {
                    &fit[key]
                } else {
                    &body[key]
                };
                if !v.is_null() {
                    summary[key] = v.clone()
                }
            }
            if let Some(c) = body["candidates"].as_array() {
                summary["candidates"] = json!(
                    c.iter()
                        .map(|v| {
                            let mut row = v.clone();
                            if let Some(map) = row.as_object_mut() {
                                map.remove("structure");
                            }
                            row
                        })
                        .collect::<Vec<_>>()
                );
                for (i, item) in c.iter().enumerate() {
                    if item["structure"].is_object()
                        && let Ok(candidate) = pro::to_model(m, &item["structure"], false)
                    {
                        fs::write(
                            dir.join(format!("candidate-{}.cif", i + 1)),
                            io::write(&candidate, "cif")?,
                        )?;
                        fs::write(
                            dir.join(format!("candidate-{}.json", i + 1)),
                            serde_json::to_vec(&candidate)?,
                        )?;
                    }
                }
            }
            out.details = summary;
        } else {
            out.details = body
        }
    } else if matches!(engine, "shelxl" | "shelxt" | "shelxs") {
        ensure!(
            (engine == "shelxl" && action == "refine") || (engine != "shelxl" && action == "solve"),
            "引擎和任务不匹配"
        );
        ensure!(
            m.probe() != crate::radiation::Probe::Electron,
            "五项电子散射模型请选择 Rust 引擎"
        );
        ensure!(
            engine == "shelxl" || m.probe() != crate::radiation::Probe::Neutron,
            "中子衍射求解请选择 Rust"
        );
        let mut model = m.clone();
        let data = d.context("请载入配套的 HKL 数据")?;
        if engine != "shelxl" {
            ensure!(data.format == 4, "SHELXT/S 需要 HKLF 4 格式的强度");
            if model.unit.is_empty() {
                model.fix_unit()
            }
            model.atoms.clear();
            model.bond_orders.clear();
            model.imported_bonds.clear();
            model.bonds.clear();
            model.exclude.clear();
            model.image_bonds.clear();
            model.cards.retain(|c| {
                matches!(
                    io::shelx::key(c).as_str(),
                    "TEMP" | "SHEL" | "SIZE" | "DISP" | "MERG" | "OMIT"
                )
            });
            if engine == "shelxs" {
                model.cards.push("TREF".into())
            }
            model.fvar = vec![1.];
        } else {
            let cycles = o["cycles"].as_u64().unwrap_or(6).min(500);
            model.cards.retain(|c| {
                !matches!(
                    io::shelx::key(c).as_str(),
                    "L.S." | "CGLS" | "LIST" | "ACTA"
                )
            });
            model.cards.push(format!("L.S. {cycles}"));
            if o["acta"] != false {
                model.cards.push("ACTA".into())
            }
            model.cards.push(format!(
                "LIST {}",
                o["list"].as_u64().unwrap_or(6).clamp(1, 6)
            ));
            if model.cards.iter().any(|c| io::shelx::key(c) == "ABIN") {
                ensure!(fab.is_some(), "ABIN 精修需要配套的 FAB 文件")
            }
        }
        if model
            .hklf
            .split_whitespace()
            .nth(1)
            .and_then(|x| x.parse::<u8>().ok())
            != Some(data.format)
        {
            model.hklf = format!("HKLF {}", data.format);
        }
        let ins = io::write(&model, "ins")?;
        io::shelx::validate_external(&ins)?;
        fs::write(dir.join("job.ins"), ins)?;
        fs::write(dir.join("job.hkl"), data.hkl()?)?;
        if let Some(s) = fab {
            fs::write(dir.join("job.fab"), s)?
        }
        let mut cmd = Command::new(binary);
        cmd.arg("job");
        if engine == "shelxl" {
            if m.cards.iter().any(|l| io::shelx::studio(l)) {
                out.notes
                    .push("Studio 扩展指令以 REM 保存。选择 Rust 精修可启用这些指令".into())
            }
            cmd.arg("-t2");
        }
        let log = invoke(cmd, dir, cancel, timeout, None)?;
        let mut candidates = fs::read_dir(dir)?
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .filter(|p| p.extension().is_some_and(|x| x.eq_ignore_ascii_case("res")))
            .collect::<Vec<_>>();
        candidates.sort();
        let res = candidates
            .first()
            .with_context(|| format!("{engine} 没有产生结果\n{}", tail(&log, 1500)))?;
        ensure!(
            res.metadata()?.len() > 0,
            "{engine} 没有生成有效模型\n{}",
            tail(&log, 1500)
        );
        let mut model = io::read("output.res", &text_file(res))?;
        markers(&log, &mut model.metrics);
        if engine == "shelxl" {
            let lst = text_file(&dir.join("job.lst"));
            if let Ok(blocks) = io::cif::blocks(&text_file(&dir.join("job.cif"))) {
                crate::quality::link_cif(&mut model, "job.res", "job.cif", &blocks);
            }
            if let Ok(v) = io::listing::parse("job.lst", &lst) {
                crate::quality::from_listing(&mut model, &v)
            }
            model
                .metadata
                .insert("studio.merge_method".into(), "shelx".into());
        }
        if engine == "shelxt" {
            out.notes
                .push("SHELXT 的备选解及匹配的反射文件保存在运行目录".into());
        }
        out.details = json!({"metrics":model.metrics,"log":tail(&log,14000),"candidates":candidates.iter().map(|p|p.file_name().unwrap().to_string_lossy()).collect::<Vec<_>>()});
        out.model = Some(model)
    } else if engine == "platon" && action == "check" {
        fs::write(dir.join("job.cif"), io::write(m, "cif")?)?;
        if let Some(d) = d
            && let Ok(f) = scattering::evaluate(m, d, true, fab)
        {
            fs::write(dir.join("job.fcf"), scattering::fcf(m, &f))?
        }
        let mut cmd = Command::new(binary);
        cmd.args(["-U", "job.cif"]);
        let log = invoke(cmd, dir, cancel, timeout, None)?;
        let report = text_file(&dir.join("job.chk"));
        out.details = json!({"text":if report.is_empty(){log}else{report}});
    } else if engine == "olex2c" && action == "reference" {
        let line = o["command"].as_str().context("需要参考命令")?;
        let mut tok = line.split_whitespace();
        let name = tok.next().unwrap_or("").to_ascii_lowercase();
        ensure!("info atominfo adpinfo bang lstsymm hklstat calcr calcchn calcvol molinfo calcvoid envi htab pipi pisig rsa testsymm testr wilson tls delta degen tolman ls lstins sginfo compaq grow pack isot anis fixunit fixhl clean sort hAdd".split_whitespace().any(|x|x.eq_ignore_ascii_case(&name))&&line.len()<=256&&line.chars().all(|x|x.is_ascii_alphanumeric()||" ,.-_$+=".contains(x)),"该参考命令未开放。");
        let input = io::write(m, "res")?;
        io::shelx::validate_external(&input)?;
        fs::write(dir.join("job.res"), input)?;
        if let Some(d) = d {
            fs::write(dir.join("job.hkl"), d.hkl()?)?;
        }
        let script = dir.join("compare.oxc");
        fs::write(
            &script,
            format!("@reap job.res\n{line}\nfile reference.res\nquit\n"),
        )?;
        let mut cmd = Command::new(&binary);
        if let Some(base) = binary.parent()
            && base.join("lib/libpython3.8.dylib").exists()
        {
            cmd.env("DYLD_LIBRARY_PATH", base.join("lib"))
                .env("PYTHONHOME", base);
        }
        cmd.env("HOME", dir).env("OLEX2_DATADIR", dir);
        let log = invoke(cmd, dir, cancel, timeout, Some(&script))?;
        let log = regex::Regex::new(r"\x1b\[[0-9;]*m")
            .unwrap()
            .replace_all(&log, "");
        let log = log
            .lines()
            .filter(|x| !x.contains("onstartup") && !x.contains("onexit"))
            .collect::<Vec<_>>()
            .join("\n");
        ensure!(
            !log.contains("does not exist") && !log.contains("Wrong program state"),
            "{log}"
        );
        out.details = json!({"command":line,"text":log});
    } else {
        bail!("未定义的计算目标 {engine} {action}")
    }
    if let Some(model) = &mut out.model {
        if let Some(data) = d
            && matches!(
                action,
                "refine" | "joint-refine" | "har" | "autosolve" | "solve" | "twin-solve"
            )
            && (model.metrics.r1.is_some()
                || model.metrics.wr2.is_some()
                || matches!(action, "refine" | "joint-refine" | "har"))
            && engine != "shelxt"
        {
            if let Some(method) = o["merge_method"]
                .as_str()
                .filter(|x| matches!(*x, "shelx" | "variance"))
            {
                model
                    .metadata
                    .insert("studio.merge_method".into(), method.into());
            }
            let source = match engine {
                "shelxl" => "SHELXL",
                "ariadne-pro" => "Ariadne Pro",
                "ariadne-do" => "Ariadne Do",
                "rust" => "Rust",
                "nosphera2" => "NoSpherA2 · HAR",
                x => x,
            };
            crate::quality::complete_from(
                model,
                data,
                fab,
                source,
                &out.details,
                &mut out.notes,
                Some(m),
            );
            let selected = out.details["chosen_engine"].as_str().unwrap_or(engine);
            let file = if selected == "ariadne-pro" && out.details["workflow"] == "studio-pro" {
                "pro-intensities.csv"
            } else {
                "intensities.csv"
            };
            let source = match selected {
                "rust" => "Rust",
                "ariadne-pro" => "Ariadne Pro",
                "ariadne-do" => "Ariadne Do",
                "nosphera2" => "NoSpherA2 · HAR",
                _ => "",
            };
            if !source.is_empty() && dir.join(file).is_file() {
                match crate::quality::agreement::Table::read(&dir.join(file), source, model, data) {
                    Ok(t) => out.agreement = Some(std::sync::Arc::new(t)),
                    Err(e) => out.notes.push(format!("逐反射偏差表未关联 · {e}")),
                }
            }
            let stats = json!({"metrics":model.metrics,"unit":model.probe().units(),"fit_rows":out.agreement.is_some()});
            fs::write(dir.join("quality.json"), serde_json::to_vec_pretty(&stats)?)?;
            if out.details.is_object() {
                out.details["quality"] = stats
            }
        }
        fs::write(dir.join("model.cif"), io::write(model, "cif")?)?;
        if let Ok(res) = io::write(model, "res") {
            fs::write(dir.join("model.res"), res)?
        }
    }
    out.elapsed = start.elapsed().as_secs_f64();
    out.files = fs::read_dir(dir)?
        .filter_map(|e| e.ok())
        .filter(|e| e.file_type().is_ok_and(|t| t.is_file()))
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    out.files.sort();
    Ok(out)
}
