//! Import Do's refined structure, physical covariance and observed intensities.
//! The solver's independent Lij parameters are not crystallographic Uij.
use super::*;
use crate::{
    reflections::Reflection,
    weighting::{self, Scheme},
};
use std::io::{BufRead, BufReader, BufWriter, Write};

pub(super) fn configure(
    cmd: &mut Command,
    m: &Model,
    data: &Data,
    action: &str,
    o: &Value,
) -> Result<()> {
    let joint = action == "joint-refine";
    ensure!(
        joint == (data.format == 5),
        "HKLF 5 请选择联合精修，其余反射请选择常规精修"
    );
    ensure!(
        m.probe() == crate::radiation::Probe::Xray && !m.nonstandard_sfac(),
        "当前散射模型请使用 Rust 精修"
    );
    ensure!(!m.atoms.iter().all(|a| a.is_q()), "精修前请载入结构模型");
    cmd.args([
        "--out-dir",
        "fit",
        "--joint-backend",
        o["backend"].as_str().unwrap_or("auto"),
        "--post-check",
        o["post_check"].as_str().unwrap_or("model"),
        "--adp",
        "input",
    ]);
    cmd.arg("--cycles")
        .arg(o["cycles"].as_u64().unwrap_or(12).to_string());
    if o["controls"] != false {
        cmd.arg("--shelx-controls");
    }
    let has = |k: &str| m.cards.iter().any(|c| io::shelx::key(c) == k);
    if joint {
        cmd.args([
            "--same-phase",
            "--strategy",
            o["strategy"].as_str().unwrap_or("direct"),
        ]);
    } else {
        if o["shelx_reduction"] != false {
            cmd.arg("--shelx-reduction");
        }
        if has("TWIN") {
            cmd.args(["--twin-law", "reported"]);
        }
    }
    for (k, v) in [("EXTI", "--extinction"), ("SWAT", "--swat")] {
        if has(k) {
            cmd.args([v, "reported"]);
        }
    }
    if let Some(v) = o["fractions"].as_array() {
        ensure!(joint || has("TWIN"), "HKLF 4 指定畴分数时需要 TWIN");
        cmd.arg("--domain-fractions")
            .arg(v.iter().map(Value::to_string).collect::<Vec<_>>().join(","));
    }
    if (joint || has("TWIN")) && o["fit_fractions"] != false {
        cmd.arg("--refine-fractions");
    }
    let w = Scheme::active(m)?;
    let reported = match o["weighting"].as_str() {
        Some("reported") => true,
        Some("sigma") => false,
        _ => has("WGHT") && w != weighting::SIGMA,
    };
    if reported {
        ensure!(has("WGHT"), "请先设置 WGHT 或采用 σ 权重");
        ensure!(
            w.0[2..] == weighting::SIGMA.0[2..],
            "当前 WGHT 含扩展项，请选择 Rust 或显式选择 σ 权重"
        );
        cmd.args(["--joint-weights", "reported", "--weight-cycles"])
            .arg(o["weight_cycles"].as_u64().unwrap_or(4).to_string());
    }
    Ok(())
}

fn physical(model: &Model, path: &Path, details: &mut Value) -> Result<()> {
    let physical = read(path)?;
    ensure!(
        physical["basis"] == "fractional_xyz_cartesian_U",
        "坐标与 ADP 协方差基底未知"
    );
    let names = physical["parameters"]
        .as_array()
        .context("缺少物理参数名")?;
    let lower = physical["lower"].as_array().context("缺少物理参数协方差")?;
    let n = names.len();
    ensure!(
        n.checked_mul(n + 1).is_some_and(|v| v / 2 == lower.len()),
        "物理参数矩阵大小与参数表不符"
    );
    let index = names
        .iter()
        .enumerate()
        .filter_map(|(i, v)| Some((v.as_str()?, i)))
        .collect::<BTreeMap<_, _>>();
    let cov = |i: usize, j: usize| lower[i.max(j) * (i.max(j) + 1) / 2 + i.min(j)].as_f64();
    let mut xyz = vec![];
    let mut tensors = json!({});
    for a in &model.atoms {
        let key = a.key();
        for part in ["x", "y", "z", "occupancy", "Uiso"] {
            let name = format!("{key}.{part}");
            let id = index.get(name.as_str()).copied();
            if let Some(i) = id
                && let Some(v) = cov(i, i).filter(|&v| v > 0.)
            {
                details["standard_uncertainties"][&name] = json!(v.sqrt());
            }
            if matches!(part, "x" | "y" | "z") {
                xyz.push(id)
            }
        }
        if a.aniso.is_some() {
            let ids = ["11", "22", "33", "12", "13", "23"]
                .map(|s| index.get(format!("{key}.U{s}_cart").as_str()).copied());
            let matrix = ids
                .iter()
                .map(|&i| ids.iter().map(|&j| cov(i?, j?)).collect::<Option<Vec<_>>>())
                .collect::<Option<Vec<_>>>();
            if let Some(matrix) = matrix {
                tensors[key] = json!(matrix)
            }
        }
    }
    details["thermal_covariance_cart"] = tensors;
    if let Some(ids) = xyz.into_iter().collect::<Option<Vec<_>>>() {
        let mut rows = vec![];
        for (a, &i) in ids.iter().enumerate() {
            for &j in &ids[..=a] {
                let Some(x) = cov(i, j) else { return Ok(()) };
                rows.push(x);
            }
        }
        details["xyz_covariance_lower"] = json!(rows);
    }
    Ok(())
}

fn independent(fit: &Value, details: &mut Value) {
    let Some(names) = fit["parameter_names"].as_array() else {
        return;
    };
    let Some(rows) = fit["covariance"]
        .as_array()
        .filter(|v| v.len() == names.len())
    else {
        return;
    };
    let errors = rows
        .iter()
        .enumerate()
        .map(|(i, r)| r[i].as_f64().filter(|&x| x > 0.).map(f64::sqrt))
        .collect::<Vec<_>>();
    let mut pairs = vec![];
    for (i, e) in errors.iter().enumerate() {
        let Some(u) = e else { continue };
        if names[i] == "log_intensity_scale"
            && let Some(k) = fit["scale"].as_f64()
        {
            details["standard_uncertainties"]["intensity_scale"] = json!(k * u);
        }
        for (j, f) in errors[..i].iter().enumerate() {
            if let (Some(v), Some(c)) = (f, rows[i][j].as_f64()) {
                let r = c / (u * v);
                if r.is_finite() && r.abs() > 0.70 && r.abs() <= 1.000001 {
                    pairs.push((j, i, r.clamp(-1., 1.)))
                }
            }
        }
    }
    pairs.sort_unstable_by(|a, b| b.2.abs().total_cmp(&a.2.abs()));
    pairs.truncate(200);
    details["independent_su"] = json!(errors);
    details["correlations"] = json!(pairs);
}

/// Keep a total observation as one row even when its prediction has several
/// twin components. Do stores sqrt(w) on the last frozen weighting cycle.
fn observations(folder: &Path, model: &mut Model, details: &mut Value) -> Result<()> {
    let weights = if folder.join("weighting.json").is_file() {
        Some(read(&folder.join("weighting.json"))?)
    } else {
        None
    };
    ensure!(
        weights.is_some() || details["weighting"].is_null(),
        "缺少末轮权重"
    );
    let mut lines = BufReader::new(File::open(folder.join("observations.csv"))?).lines();
    let head = lines.next().context("缺少观测表头")??;
    let header = head.split(',').collect::<Vec<_>>();
    let col = |key: &str| {
        header
            .iter()
            .position(|&k| k == key)
            .with_context(|| format!("缺少观测列 {key}"))
    };
    let (idx, h, k, l, iobs, sig, ic, role) = (
        col("observation")?,
        col("h")?,
        col("k")?,
        col("l")?,
        col("Iobs")?,
        col("sigma")?,
        col("Icalc")?,
        col("role")?,
    );
    let mut file = BufWriter::new(File::create(folder.join("intensities.csv"))?);
    writeln!(
        file,
        "h,k,l,I_observed,sigma,I_calc,weight,weighted_residual"
    )?;
    let mut rows = vec![];
    let mut gt = 0;
    let mut chi = 0.;
    for line in lines {
        let line = line?;
        let v = line.split(',').collect::<Vec<_>>();
        ensure!(v.len() == header.len(), "观测记录与表头不符");
        if v[role] != "work" {
            continue;
        }
        let id = v[idx]
            .parse::<usize>()?
            .checked_sub(1)
            .context("观测编号无效")?;
        let hkl = [v[h].parse()?, v[k].parse()?, v[l].parse()?];
        let obs = v[iobs].parse::<f64>()?;
        let sigma = v[sig].parse::<f64>()?;
        let calc = v[ic].parse::<f64>()?;
        let root = if let Some(q) = &weights {
            q["sqrt_weight"][id].as_f64().context("逐反射权重缺失")?
        } else {
            1. / sigma
        };
        ensure!(
            sigma > 0. && root.is_finite() && root > 0. && calc >= 0.,
            "观测标准差、计算强度或权重无效"
        );
        let z = (obs - calc) * root;
        chi += z * z;
        gt += usize::from(obs > 2. * sigma);
        rows.push((Reflection::new(hkl, obs, sigma), calc));
        let [a, b, c] = hkl;
        writeln!(file, "{a},{b},{c},{obs},{sigma},{calc},{},{z}", root * root)?;
    }
    file.flush()?;
    ensure!(
        Some(rows.len()) == model.metrics.reflections,
        "工作观测数不匹配"
    );
    details["metrics"]["n_gt"] = json!(gt);
    details["metrics"]["chi_squared"] = json!(chi);
    if model.hklf.split_whitespace().nth(1) != Some("5") {
        let scheme = weighting::estimate(rows.into_iter(), model.metrics.parameters.unwrap_or(1));
        weighting::store(model, scheme);
    }
    Ok(())
}

pub(super) fn finish(out: &mut Outcome, m: &Model, o: &Value, dir: &Path) -> Result<()> {
    let folder = dir.join("fit");
    let fit = read(&folder.join("result.json"))?;
    let mut model = pro::to_model(m, &fit["structure"], true)?;
    let q = &fit["metrics"];
    let scale = fit["scale"]
        .as_f64()
        .filter(|&x| x > 0.)
        .context("Ariadne Do 缺少强度比例因子")?;
    model.metrics = Metrics {
        r1: q["r1_gt"].as_f64(),
        r1_all: q["r1_all"].as_f64(),
        wr2: q["wr2"].as_f64(),
        gof: q["gof"].as_f64(),
        reflections: q["n_work"].as_u64().map(|x| x as usize),
        parameters: q["n_parameters"].as_u64().map(|x| x as usize),
        ..Default::default()
    };
    ensure!(
        model.metrics.wr2.is_some() && model.metrics.reflections.is_some_and(|n| n > 0),
        "Ariadne Do 没有可用的拟合统计"
    );
    if model.fvar.is_empty() {
        model.fvar.push(scale.sqrt())
    } else {
        model.fvar[0] = scale.sqrt()
    }
    if out.action == "joint-refine" {
        model.hklf = "HKLF 5".into()
    } else {
        model.hklf = "HKLF 4".into();
        if o["shelx_reduction"] == false {
            model.cards.retain(|l| io::shelx::key(l) != "MERG");
            model.cards.push("MERG 0".into());
        } else {
            model
                .metadata
                .insert("studio.merge_method".into(), "shelx".into());
        }
    }
    let d = &mut out.details;
    for k in [
        "success",
        "message",
        "scale",
        "metrics",
        "numeric_backend",
        "evaluation_count",
        "parameter_names",
        "weighting",
        "identifiable",
        "jacobian_rank",
        "diffraction_jacobian_rank",
        "domain_fractions",
        "domain_fraction_estimates",
        "domain_fraction_status",
        "domain_fraction_standard_uncertainties",
        "corrections",
        "shelx_variables",
    ] {
        if !fit[k].is_null() {
            d[k] = fit[k].clone()
        }
    }
    for k in ["identifiable", "jacobian_rank", "diffraction_jacobian_rank"] {
        if !fit[k].is_null() {
            d["metrics"][k] = fit[k].clone()
        }
    }
    if let (Some(a), Some(b)) = (
        fit["weighting"]["a"].as_f64(),
        fit["weighting"]["b"].as_f64(),
    ) {
        d["metrics"]["weighting"] = json!([a, b]);
    } else if fit["weighting"].is_null() {
        d["metrics"]["weighting"] = json!([0., 0.]);
        weighting::use_scheme(&mut model, weighting::SIGMA);
    }
    if let Some(w) = fit["warnings"].as_array() {
        out.notes
            .extend(w.iter().filter_map(Value::as_str).map(str::to_string))
    }
    if fit["success"] == false {
        out.notes
            .push(fit["message"].as_str().unwrap_or("尚未达到收敛判据").into())
    }
    if let Some(review) = d["ariadne_do"]["data"]["shelx_translation"]["review"]
        .as_array()
        .filter(|v| !v.is_empty())
    {
        out.notes.push(format!(
            "{} 条 SHELX 指令需要复核，详见参数转换记录",
            review.len()
        ));
    }
    if fit["identifiable"] != false {
        independent(&fit, d);
        if folder.join("covariance.json").is_file() {
            physical(&model, &folder.join("covariance.json"), d)?;
        }
    }
    pro::finalize(&mut model, d, o, &mut out.notes)?;
    if let Some(v) = d.as_object_mut() {
        v.remove("xyz_covariance_lower");
        v.remove("thermal_covariance_cart");
    }
    if folder.join("observations.csv").is_file() {
        match observations(&folder, &mut model, d) {
            Ok(()) => {
                fs::rename(folder.join("intensities.csv"), dir.join("intensities.csv"))?;
            }
            Err(e) => out.notes.push(format!("逐反射表 · {e}")),
        }
    }
    for (a, b) in [
        ("refined.fcf", "refined.fcf"),
        ("publication.cif", "publication.cif"),
        ("difference.map", "difference.map"),
        ("shelx-translation.json", "shelx-translation.json"),
        ("observations.csv", "observations.csv"),
    ] {
        if folder.join(a).is_file() {
            fs::copy(folder.join(a), dir.join(b))?;
        }
    }
    model.validate()?;
    out.model = Some(model);
    Ok(())
}
