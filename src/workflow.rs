//! Multi-stage calculations. Every step works on a private project and
//! uses the same snapshots and engine adapters as an interactive job.
use crate::{
    edit::{self, Answer, Session, script},
    engine::{Config, Outcome, Run},
    io,
    jobs::Job,
    project, quality,
};
use anyhow::{Result, bail, ensure};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::Write,
    path::Path,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
    time::Instant,
};

pub(crate) struct Stage<'a> {
    cancel: &'a Arc<AtomicBool>,
    file: &'a mut File,
    info: &'a Value,
}
impl Stage<'_> {
    pub(crate) fn begin(self, id: &str, req: &Run) -> Result<Arc<AtomicBool>> {
        ensure!(!self.cancel.load(Ordering::Relaxed), "任务已取消");
        let mut phase = self.info.clone();
        phase["job"] = json!(id);
        phase["engine"] = json!(req.engine);
        phase["action"] = json!(req.action);
        writeln!(self.file, "{phase}")?;
        Ok(self.cancel.clone())
    }
}

/// A small append-only index avoids polling the result archives and keeps
/// an in-flight line from another stage out of the current display.
pub(crate) fn progress(dir: &Path, v: &mut Value, listen: bool, full: bool) {
    v["listening"] = json!(listen);
    let Some(tail) = quality::progress::tail(&dir.join("stages.jsonl"), 16384) else {
        return;
    };
    let Some(phase) = tail
        .split(|&c| c == b'\n')
        .rev()
        .find_map(|s| serde_json::from_slice::<Value>(s).ok())
    else {
        return;
    };
    if listen
        && let Some(id) = phase["job"]
            .as_str()
            .filter(|s| s.len() == 32 && s.bytes().all(|b| b.is_ascii_hexdigit()))
    {
        let action = phase["action"].as_str().unwrap_or_default().to_owned();
        let engine = phase["engine"].as_str().unwrap_or_default().to_owned();
        let request = Run {
            action,
            engine,
            options: Value::Null,
        };
        if let Some(record) = quality::progress::read(&dir.join("steps").join(id), &request, full) {
            v["progress"] = record
        }
    }
    v["phase"] = phase;
}

fn save_result(dir: &Path, index: usize, payload: &Value) -> Result<String> {
    let file = format!("step-{index:03}.json");
    fs::write(dir.join(&file), serde_json::to_vec_pretty(payload)?)?;
    Ok(file)
}

pub(crate) fn run(
    cfg: &Config,
    request: &Run,
    mut s: Session,
    dir: &Path,
    cancel: &Arc<AtomicBool>,
) -> Result<Outcome> {
    let start = Instant::now();
    let p = &request.options;
    let lines = script::workflow_input(p)?;
    let mut out = Outcome::new(request);
    let stem = Path::new(&s.name)
        .file_stem()
        .and_then(|v| v.to_str())
        .unwrap_or("model");
    s.name = format!(
        "{}-stages.ariadne",
        stem.chars().take(60).collect::<String>()
    );
    let mut log = File::create(dir.join("run.log"))?;
    let mut phases = File::create(dir.join("stages.jsonl"))?;
    fs::write(
        dir.join("workflow.oxm"),
        p["source"].as_str().unwrap_or_default(),
    )?;
    fs::write(
        dir.join("operation.json"),
        serde_json::to_vec_pretty(request)?,
    )?;
    let mut rows = Vec::with_capacity(lines.len());
    let mut engines = 0;
    let mut adopted = 0;
    let mut last = Value::Null;
    let project = "workflow";
    for (i, (number, line)) in lines.iter().enumerate() {
        ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
        let index = i + 1;
        let phase = json!({"index":index,"total":lines.len(),"number":number,"line":line.chars().take(160).collect::<String>()});
        writeln!(phases, "{phase}")?;
        writeln!(log, "[{index}/{}] L{number}  {line}", lines.len())?;
        let step = (|| -> Result<Value> {
            ensure!(
                !matches!(
                    line.to_ascii_lowercase().as_str(),
                    "undo" | "un" | "redo" | "ctrl+z"
                ),
                "撤销操作请单独执行"
            );
            let a = s.command(line)?;
            let mut row = script::report_line(*number, line, &a);
            row["index"] = json!(index);
            if a.kind == "engine" {
                let req: Run = serde_json::from_value(a.payload)?;
                let stage = Stage {
                    cancel,
                    file: &mut phases,
                    info: &phase,
                };
                let mut child =
                    Job::spawn(cfg, req, &s, project, dir.join("steps"), false, Some(stage))?;
                engines += 1;
                let name = format!("step-{index:03}-{}.zip", child.req.engine);
                match child.file("archive.zip") {
                    Ok(blob) => {
                        fs::write(dir.join(&name), blob)?;
                        row["file"] = json!(name)
                    }
                    Err(e) => out.notes.push(format!(
                        "第 {number} 行的原始输出保留在 steps/{} · {e}",
                        child.id
                    )),
                }
                let result = child.outcome()?;
                let title = format!("{} {}", child.req.engine, child.req.action);
                row["engine"] = json!(child.req.engine);
                row["action"] = json!(child.req.action);
                row["elapsed"] = json!(result.elapsed);
                row["notes"] = json!(result.notes);
                row["message"] = json!(title);
                for note in &result.notes {
                    out.notes.push(format!("第 {number} 行 · {note}"))
                }
                if result.model.is_some() {
                    child.apply(&mut s, project, None)?;
                    adopted += 1;
                    let mut q = s.state.model.metrics.clone();
                    q.trace = None;
                    q.fit_parameters = None;
                    row["metrics"] = json!(q);
                    row["status"] = quality::history::status(&result.details);
                    row["revision"] = json!(s.revision);
                    row["weighting"] = json!(
                        crate::weighting::Scheme::active(&s.state.model)
                            .ok()
                            .map(|w| w.card())
                    );
                    row["atoms"] = json!(s.state.model.atoms.iter().filter(|a| !a.is_q()).count());
                    row["changed"] = json!(true);
                    last = json!({"request":child.req,"success":result.details["success"],"status":result.details["status"],
                        "identifiable":row["status"]["identifiable"],"revision":s.revision});
                }
            } else if a.kind == "wait"
                && matches!(a.payload["target"].as_str(), Some("process" | "refine"))
            {
                // Jobs in a workflow are synchronous, so this barrier has
                // already been met. No polling of the live project is needed.
                row["message"] = json!("前序计算已完成");
            } else {
                ensure!(
                    script::local(&a),
                    "请在计算脚本外处理窗口、外部文件及其他任务"
                );
                if !a.payload.is_null() {
                    row["file"] = json!(save_result(dir, index, &a.payload)?);
                }
            }
            Ok(row)
        })();
        match step {
            Ok(row) => {
                writeln!(log, "  {}", row["message"].as_str().unwrap_or("OK"))?;
                rows.push(row);
            }
            Err(e) => {
                writeln!(log, "  {e:#}")?;
                bail!("第 {number} 行 · {line} · {e:#}")
            }
        }
    }
    ensure!(
        engines > 0,
        "脚本中没有计算，请用 script 预览并执行普通命令"
    );
    ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
    s.state.validate()?;
    let m = &s.state.model;
    let mut details = json!({"workflow":"commands","lines":rows,"engines":engines,"adopted":adopted,
        "label":p["label"],"has_data":s.state.data().is_ok(),"last":last});
    if adopted > 0 {
        if last["revision"].as_u64() == s.state.lineage.exact() {
            for k in ["success", "status", "identifiable"] {
                details[k] = last[k].clone()
            }
        }
        out.model = Some(m.clone());
        out.agreement = s.state.agreement.clone();
        details["quality"] = json!({"metrics":m.metrics,"unit":m.probe().units(),"fit_rows":out.agreement.is_some()});
        fs::write(dir.join("model.cif"), io::write(m, "cif")?)?;
        if let Ok(res) = io::write(m, "res") {
            fs::write(dir.join("model.res"), res)?
        }
        fs::write(
            dir.join("quality.json"),
            serde_json::to_vec_pretty(&details["quality"])?,
        )?;
    }
    fs::write(
        dir.join("stages.json"),
        serde_json::to_vec_pretty(&details["lines"])?,
    )?;
    // The editable copy keeps its own history, including intermediate fits.
    match project::serialize(&s) {
        Ok(bytes) => fs::write(dir.join("workflow.ariadne"), bytes)?,
        Err(e) => out.notes.push(format!("请从任务打开计算副本 · {e}")),
    }
    out.branch = Some(Arc::new(s));
    out.details = details;
    out.files = fs::read_dir(dir)?
        .filter_map(Result::ok)
        .filter(|e| e.file_type().is_ok_and(|p| p.is_file()))
        .map(|e| e.file_name().to_string_lossy().into_owned())
        .collect();
    out.files.sort();
    out.elapsed = start.elapsed().as_secs_f64();
    Ok(out)
}

/// Applying a copy is a single change on the original timeline. Intermediate
/// revisions stay addressable in the copy, where their IDs were allocated.
pub(crate) fn apply(
    s: &mut Session,
    branch: &Session,
    id: &str,
    details: &Value,
) -> Result<Answer> {
    ensure!(
        details["adopted"].as_u64().unwrap_or(0) > 0,
        "此脚本没有产生新模型，请打开计算副本查看"
    );
    let fit = if let Some(rev) = branch.state.lineage.exact()
        && details["last"]["revision"] == rev
    {
        Some(serde_json::from_value::<Run>(
            details["last"]["request"].clone(),
        )?)
    } else {
        None
    };
    let a = s.transaction(&format!("apply workflow {}", &id[..8]), |s| {
        let lineage = s.state.lineage;
        s.state = branch.state.clone();
        s.state.lineage = lineage;
        s.state.lineage.modified = true;
        s.grid = branch.grid.clone();
        Ok(Answer::say("已采用计算副本，可一次撤销").remember())
    })?;
    for (key, raw) in &branch.originals {
        if edit::suffix(key) == "lst" {
            s.originals
                .entry(key.clone())
                .or_insert_with(|| raw.clone());
            if let Some(time) = branch.original_times.get(key) {
                s.original_times.entry(key.clone()).or_insert(*time);
            }
        }
    }
    if let Some(req) = fit {
        s.record_result(&req, details)
    }
    Ok(a)
}
