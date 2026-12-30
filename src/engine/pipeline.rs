//! Space-group-constrained search followed by local Ariadne Pro refinement.
//! Both models and both sets of numerical records remain in the job.
use super::*;
use std::io::Write;

fn compare(a: &Model, b: &Model, d: &Data) -> Result<Value> {
    let reference = scattering::eval(a, d, true)?;
    let scheme = crate::weighting::Scheme::active(a)?;
    let other = scattering::Scatter::new(b)?;
    // Optimize one scale for each prediction, with a single set of frozen
    // weights. End-of-cycle wR2 values alone have different denominators.
    let mut norm = 0.;
    let mut num = [0.; 2];
    let mut den = [0.; 2];
    let mut samples = Vec::with_capacity(reference.n);
    for (r, f) in &reference.rows {
        let c = [f.norm_sqr(), other.fc(r.h).norm_sqr()];
        let w = scheme.weight(&a.cell, r, c[0] * reference.scale);
        norm += w * r.i.powi(2);
        for i in 0..2 {
            num[i] += w * c[i] * r.i;
            den[i] += w * c[i] * c[i]
        }
        samples.push((w, r.i, c));
    }
    ensure!(
        norm > 0. && den.iter().all(|&x| x > 0.),
        "无法比较候选的结构因子"
    );
    let ratios = [0, 1].map(|i| {
        let scale = num[i] / den[i];
        let residual = samples
            .iter()
            .map(|(w, y, c)| w * (y - scale * c[i]).powi(2))
            .sum::<f64>();
        (residual / norm).sqrt()
    });
    Ok(
        json!({"observations":reference.n,"rust":ratios[0],"ariadne_pro":ratios[1],
        "comparable":ratios[1]<=ratios[0]*1.01+1e-8}),
    )
}

pub(super) fn run(
    cfg: &Config,
    out: &mut Outcome,
    input: &Model,
    d: &Data,
    o: &Value,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<()> {
    ensure!(
        input.probe() == crate::radiation::Probe::Xray && !input.nonstandard_sfac(),
        "Ariadne Pro 需要标准 X 射线散射模型"
    );
    ensure!(d.format == 4, "求解并精修需要 HKLF 4");
    let blank = crate::native::phase::blank(input);
    fs::write(dir.join("input.cif"), io::write(&blank, "cif")?)?;
    fs::write(dir.join("input.csv"), d.csv())?;
    crate::native::solve::run(out, &blank, d, o, dir, cancel)?;
    ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
    fs::rename(dir.join("response.json"), dir.join("rust-response.json"))?;
    let a = out.model.as_mut().context("没有可转入 Pro 的候选")?;
    a.metadata.insert(
        "computing_structure_solution".into(),
        "Ariadne Studio (Rust)".into(),
    );
    a.metadata.insert(
        "computing_structure_refinement".into(),
        "Ariadne Studio (Rust)".into(),
    );
    let mut log = fs::OpenOptions::new()
        .append(true)
        .open(dir.join("run.log"))?;
    writeln!(
        log,
        "Ariadne Pro: refining the first ranked Studio candidate"
    )?;
    let mut options = json!({"hydrogens":"riding","cycles":o["cycles"].as_u64().unwrap_or(12),"weight_cycles":o["weight_cycles"].as_u64().unwrap_or(4)});
    if let Some(p) = o["pro_options"].as_object() {
        for (k, v) in p {
            options[k] = v.clone();
        }
    }
    let run = Run {
        engine: "ariadne-pro".into(),
        action: "refine".into(),
        options,
    };
    let work = tempfile::tempdir_in(dir)?;
    let result = super::run(cfg, &run, a, Some(d), None, work.path(), cancel);
    for entry in fs::read_dir(work.path())? {
        let entry = entry?;
        if entry.file_type()?.is_file() {
            let to = dir.join(format!("pro-{}", entry.file_name().to_string_lossy()));
            fs::rename(entry.path(), to)?;
        }
    }
    ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
    out.details["workflow"] = json!("studio-pro");
    out.details["chosen_engine"] = json!("rust");
    match result {
        Ok(mut fit) => {
            let mut b = fit.model.take().context("Pro 没有返回模型")?;
            b.metadata.insert(
                "computing_structure_refinement".into(),
                "Ariadne Pro".into(),
            );
            let score = compare(a, &b, d)?;
            let accepted = score["comparable"] == true
                && fit.details["success"] == true
                && fit.details["metrics"]["identifiable"] == true;
            let next = out.details["candidates"]
                .as_array()
                .map_or(1, |v| v.len() + 1);
            let name = format!("candidate-{next}");
            fs::write(dir.join(format!("{name}.json")), serde_json::to_vec(&b)?)?;
            fs::write(dir.join(format!("{name}.cif")), io::write(&b, "cif")?)?;
            let record = json!({"file":format!("{name}.cif"),"method":"ariadne-pro","group":b.group,"r1":b.metrics.r1,"wr2":b.metrics.wr2,
                "sites":b.atoms.iter().filter(|x|!x.is_h()).count(),"refined_from":"candidate-1.cif"});
            if let Some(rows) = out.details["candidates"].as_array_mut() {
                rows.push(record.clone())
            }
            if let Some(stages) = out.details["stages"].as_array_mut() {
                stages.push(json!({"step":"ariadne_pro","metrics":b.metrics}))
            }
            out.notes.extend(fit.notes);
            if accepted {
                out.details["selected_candidate"] = record;
                out.details["chosen_engine"] = json!("ariadne-pro");
                for k in [
                    "metrics",
                    "parameter_names",
                    "standard_uncertainties",
                    "success",
                    "message",
                    "scale",
                    "history",
                    "twin_fractions",
                ] {
                    if let Some(v) = fit.details.get(k) {
                        out.details[k] = v.clone()
                    }
                }
                *a = b;
            } else {
                out.notes.push("首选保留 Rust 阶段模型。Pro 阶段需收敛、参数可辨识，且同权重 wR2 的相对增幅不超过 1%。两份模型均可预览。".into())
            }
            writeln!(log, "Ariadne Pro: accepted={accepted} comparison={score}")?;
            out.details["comparison"] = score;
            out.details["pro"] =
                json!({"elapsed":fit.elapsed,"accepted":accepted,"result":fit.details});
        }
        Err(e) => {
            writeln!(log, "Ariadne Pro failed: {e:#}")?;
            out.notes
                .push(format!("Pro 精修失败，保留前一步的 Rust 候选。{e}"));
            out.details["pro"] = json!({"accepted":false,"error":format!("{e:#}")});
        }
    }
    fs::write(dir.join("response.json"), serde_json::to_vec(&out.details)?)?;
    Ok(())
}
