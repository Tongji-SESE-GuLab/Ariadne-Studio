//! End-to-end structure solution. The phase search only sees an empty model,
//! cell contents and measured intensities. Every trial and its selection score
//! is recorded, including poor and discarded candidates.
use super::{
    ls::{self, Fit},
    phase, typing,
};
use crate::{
    crystal::*,
    edit::{self, State},
    engine::Outcome,
    io,
    reflections::Data,
    scattering,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::Write,
    path::Path,
    sync::atomic::{AtomicBool, Ordering},
};

struct ResultModel {
    model: Model,
    score: f64,
    summary: Value,
    details: Value,
    notes: Vec<String>,
    fit: Option<Fit>,
}

fn progress(f: &mut File, s: &str) -> Result<()> {
    writeln!(f, "{s}")?;
    f.flush()?;
    Ok(())
}

pub(super) fn intensity_fit(
    m: &Model,
    d: &Data,
    o: &Value,
    cycles: u64,
    cancel: &AtomicBool,
) -> Result<Fit> {
    let mut options =
        json!({"cycles":cycles,"positive_adp":true,"hydrogens":"riding","scan_rotors":true});
    if let Some(w) = o.get("wght") {
        options["wght"] = w.clone()
    }
    ls::refine(m, d, &options, None, cancel, None)
}

fn improve(
    c: phase::Candidate,
    d: &Data,
    o: &Value,
    auto: bool,
    cancel: &AtomicBool,
    log: &mut File,
) -> Result<ResultModel> {
    let mut model = c.model;
    let mut notes = vec![];
    let mut stages = vec![];
    let mut extras = json!({"phasing":c.trace});
    let cycles = o["cycles"].as_u64().unwrap_or(12).clamp(1, 250);
    let n_non_h = model.atoms.len();
    let missing = c.trace["missing"].as_u64().unwrap_or_default() as usize;
    let aim_h = model
        .sfac
        .iter()
        .zip(&model.unit)
        .filter(|(e, _)| e.as_str() == "H")
        .map(|(_, v)| *v)
        .sum::<f64>();
    let mut fit = None;
    let adequate = c.rank <= 0.30;
    if !adequate {
        notes.push(format!(
            "初始 R1 为 {:.3}，请继续尝试相位、组成或空间群",
            c.r1
        ));
    }
    if missing > 0 {
        notes.push(format!("每晶胞尚缺 {missing} 个非氢原子"))
    }
    progress(
        log,
        &format!("Trial {} / {}, R1={:.6}", c.trial, c.method, c.r1),
    )?;
    model.cards.push("WGHT 0.06 0.1".into());
    if o["type_elements"] != false && adequate && model.atoms.iter().all(|a| a.occ == 1.) {
        match typing::assign(&model, d, cancel) {
            Ok(a) => {
                model = a.model;
                extras["typing"] = a.details;
                progress(log, "Finished composition-constrained typing")?
            }
            Err(e) => notes.push(format!("散射强度重分配失败，保留初始峰排序。{e}")),
        }
    }
    if o["initial_refine"] != false && adequate {
        match intensity_fit(&model, d, o, cycles, cancel) {
            Ok(f) => {
                model = f.model.clone();
                stages.push(json!({"step":"isotropic","metrics":model.metrics}));
                fit = Some(f)
            }
            Err(e) => notes.push(format!("各向同性精修失败。{e}")),
        }
    }
    if auto
        && o["disorder"] != false
        && model.metrics.r1.is_some_and(|v| v >= 0.18 && v < 0.27)
        && model.atoms.iter().any(|a| a.occ == 0.5)
    {
        if let Ok(Some((f, info))) = super::disorder::redistribute(&model, d, o, cancel) {
            model = f.model.clone();
            stages.push(json!({"step":"peak_reassignment","metrics":model.metrics,"model":info}));
            fit = Some(f);
        }
    }
    if auto && model.metrics.r1.is_some_and(|v| v < 0.21) {
        if o["anisotropic"] != false {
            let mut trial = model.clone();
            for a in &mut trial.atoms {
                a.aniso = Some(trial.cell.cif_u(M::identity() * a.u.max(0.004)))
            }
            match intensity_fit(&trial, d, o, cycles, cancel) {
                Ok(f)
                    if f.model.metrics.wr2 <= model.metrics.wr2
                        && f.detail["metrics"]["identifiable"] == true =>
                {
                    model = f.model.clone();
                    stages.push(json!({"step":"anisotropic","metrics":model.metrics}));
                    fit = Some(f)
                }
                Ok(_) => notes.push("保留各向同性模型，请检查高角数据、秩和位移参数".into()),
                Err(e) => notes.push(format!("各向异性精修失败。{e}")),
            }
        }
        if o["disorder"] != false && model.atoms.iter().any(|a| a.occ == 0.5) {
            match super::disorder::symmetric(&model, d, o, cancel) {
                Ok(Some((f, info))) => {
                    model = f.model.clone();
                    stages.push(json!({"step":"disorder","metrics":model.metrics,"model":info}));
                    fit = Some(f);
                    notes.push("半占位构象由位点对称性和键连选择，请核对 PART -1 及其对称像".into())
                }
                Ok(None) => notes.push("检测到部分占位，请复核峰高与无序组".into()),
                Err(e) => notes.push(format!("保留初始部分占位分配。{e}")),
            }
        }
        if o["add_hydrogens"] != false && aim_h > 0. {
            let mut state = State::new(model.clone(), Some(d.clone()));
            match edit::hydrogen::run(&mut state, "hadd", &[]) {
                Ok(result) => {
                    extras["hydrogen"] = result.payload;
                    let mut trial = state.model;
                    let h = trial.counts().get("H").copied().unwrap_or_default();
                    if h > aim_h + 0.1 {
                        notes.push(format!(
                            "按几何推断的氢数 {h} 超过 UNIT 的 {aim_h}，保留无氢模型"
                        ))
                    } else {
                        trial.sfac = model.sfac.clone();
                        trial.unit = model.unit.clone();
                        match intensity_fit(&trial, d, o, cycles, cancel) {
                            Ok(f)
                                if f.model.metrics.wr2 < model.metrics.wr2
                                    && f.detail["metrics"]["identifiable"] == true =>
                            {
                                model = f.model.clone();
                                stages.push(json!({"step":"hydrogen","metrics":model.metrics}));
                                fit = Some(f);
                                notes.push(format!(
                                    "按局部几何添加氢，每晶胞 {h}/{aim_h}，请复核价态和供氢方向"
                                ))
                            }
                            Ok(_) => {
                                notes.push("加氢后加权残差或参数秩未通过筛选，保留非氢模型".into())
                            }
                            Err(e) => notes.push(format!("加氢模型精修失败。{e}")),
                        }
                    }
                }
                Err(e) => notes.push(format!("加氢建议。{e}")),
            }
        }
        if o["disorder"] != false && model.metrics.r1.is_some_and(|x| x > 0.027 && x < 0.145) {
            if let Some((f, info)) = super::disorder::paired(&model, d, o, cancel)? {
                model = f.model.clone();
                stages.push(json!({"step":"paired_disorder","metrics":model.metrics,"model":info}));
                fit = Some(f);
                notes.push(
                    "相邻碳原子采用互补占位的两组构象与共用位移张量，请核对 PART 和 FVAR".into(),
                )
            }
        }
    }
    ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
    if let Some(f) = &fit {
        notes.extend(f.notes.clone())
    }
    if !model.centrosymmetric() {
        notes.push("相位搜索合并 Friedel 对，绝对结构需由异常散射数据单独判断".into())
    }
    if fit.is_none() {
        let f = scattering::eval(&model, d, true)?;
        model.metrics.r1 = f.r1;
        model.metrics.wr2 = Some(f.wr2);
        model.metrics.reflections = Some(f.n);
        model.fvar[0] = f.scale.sqrt();
    }
    let r = model.metrics.r1.unwrap_or(c.r1);
    let score = r + (c.rank - c.r1).max(0.);
    let summary = json!({"trial":c.trial,"method":c.method,"group":model.group,"sites":model.atoms.iter().filter(|a|!a.is_h()&&!a.is_q()).count(),"initial_sites":n_non_h,
        "missing":missing,"initial_r1":c.r1,"r1":r,"wr2":model.metrics.wr2,"score":score});
    extras["stages"] = json!(stages);
    extras["notes"] = json!(notes);
    progress(log, &format!("Candidate {summary}"))?;
    Ok(ResultModel {
        model,
        score,
        summary,
        details: extras,
        notes,
        fit,
    })
}

pub fn run(
    out: &mut Outcome,
    m: &Model,
    d: &Data,
    o: &Value,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<()> {
    let auto = out.action == "autosolve";
    let mut log = File::create(dir.join("run.log"))?;
    let input = phase::blank(m);
    fs::write(dir.join("phasing.json"), serde_json::to_vec(&input)?)?;
    let search = phase::search(&input, d, o, cancel, Some(&mut log))?;
    let mut ranked = vec![];
    for c in search.candidates {
        ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
        let trial = c.trial;
        match improve(c, d, o, auto, cancel, &mut log) {
            Ok(result) => ranked.push(result),
            Err(e) => progress(&mut log, &format!("Trial {trial}: {e:#}"))?,
        }
    }
    ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
    ranked.sort_by(|a, b| a.score.total_cmp(&b.score));
    for (i, item) in ranked.iter_mut().enumerate() {
        let name = format!("candidate-{}", i + 1);
        item.summary["file"] = json!(format!("{name}.cif"));
        fs::write(
            dir.join(format!("{name}.cif")),
            io::write(&item.model, "cif")?,
        )?;
        fs::write(
            dir.join(format!("{name}.json")),
            serde_json::to_vec(&item.model)?,
        )?;
        fs::write(
            dir.join(format!("trace-{}.json", i + 1)),
            serde_json::to_vec(&item.details)?,
        )?;
    }
    let summaries = ranked.iter().map(|a| a.summary.clone()).collect::<Vec<_>>();
    let best = ranked
        .into_iter()
        .next()
        .context("未生成候选结构，请查看运行日志")?;
    out.notes = best.notes;
    let mut details = if let Some(f) = best.fit {
        fs::write(dir.join("refinement.lst"), f.report)?;
        fs::write(dir.join("intensities.csv"), f.intensities)?;
        f.detail
    } else {
        json!({"status":"unrefined_candidate"})
    };
    details["phase_search"] = search.details;
    details["candidates"] = json!(summaries);
    details["selected_candidate"] = best.summary;
    details["stages"] = best.details["stages"].clone();
    out.details = details;
    out.model = Some(best.model);
    fs::write(dir.join("response.json"), serde_json::to_vec(&out.details)?)?;
    Ok(())
}
