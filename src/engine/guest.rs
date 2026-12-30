//! Ariadne Pro guest fitting. The fitted occupancy describes one molecule
//! on a general orbit. The shared centre occurs once, terminal pairs are
//! alternatives and must remain separate in PART-aware downstream edits.
use super::pro;
use crate::{
    crystal::*,
    edit::{State, edit_atoms},
    io::shelx,
    scattering,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};

const GUEST_LABELS: [&str; 5] = ["NG0", "NGA", "OGA", "NGB", "OGB"];
pub fn configure(m: &Model, o: &mut Value) -> Result<()> {
    ensure!(
        m.atoms.iter().any(|a| !a.is_q() && !a.is_h()),
        "请提供去掉目标 N₂O 的主体模型"
    );
    ensure!(
        !m.atoms.iter().any(|a| GUEST_LABELS
            .iter()
            .any(|k| k.eq_ignore_ascii_case(&a.label))),
        "主体中已含客体标签，请先移除目标分子或更名"
    );
    if o["law"].is_array() {
        o["twin_laws"] = json!([o["law"]])
    }
    let laws = crate::native::observations::laws(m, o)?;
    ensure!(laws.len() <= 2, "客体模型支持一个或两个衍射畴");
    if laws.len() == 2 {
        ensure!(
            (laws[1] * laws[1] - M::identity()).norm() < 1e-6,
            "请选择二阶孪晶矩阵"
        );
        o["law"] = json!(crate::lattice::rows(laws[1]));
    } else {
        o["law"] = Value::Null
    }
    if o["host_parts"] == true {
        let mut parts = json!({});
        for a in m.atoms.iter().filter(|a| !a.is_q() && a.part != 0) {
            ensure!(matches!(a.part, 1 | 2), "主体双构象要求 PART 1 / 2");
            parts[a.key()] = json!(a.part.to_string())
        }
        ensure!(
            [1, 2]
                .iter()
                .all(|&k| m.atoms.iter().any(|a| !a.is_q() && a.part == k)),
            "请同时提供主体的两个构象"
        );
        o["disorder"] = parts;
    }
    if o.get("dispersion").is_none() {
        o["dispersion"] =
            json!({"N":scattering::dispersion(m,"N"),"O":scattering::dispersion(m,"O")})
    }
    for (k, v, min, max) in [
        ("limit", 4, 1, 12),
        ("samples", 1200, 8, 20000),
        ("size", 88, 24, 256),
        ("draws", 2000, 100, 20000),
    ] {
        let n = o
            .get(k)
            .map(|v| v.as_u64().context("请指定整数采样数"))
            .transpose()?
            .unwrap_or(v);
        ensure!((min..=max).contains(&n), "{k} 超出 {min}–{max}");
        o[k] = json!(n)
    }
    for (k, v, min, max) in [("u_iso", 0.13, 0.0, 2.0), ("clearance", 2.55, 0.1, 12.)] {
        let n = o
            .get(k)
            .map(|v| v.as_f64().context("请提供数值"))
            .transpose()?
            .unwrap_or(v);
        ensure!((min..=max).contains(&n), "{k} 超出 {min}–{max}");
        o[k] = json!(n)
    }
    if let Some(p) = o.get("pose").filter(|v| !v.is_null()) {
        let centre: V =
            serde_json::from_value(p["centre"].clone()).context("中心用三个分数坐标表示")?;
        let axis: V =
            serde_json::from_value(p["axis"].clone()).context("方向用三个笛卡尔分量表示")?;
        ensure!(
            m.mult(centre) == m.ops.len(),
            "中心位于特殊位置，请使用对应的对称性约束模型"
        );
        ensure!(
            axis.norm() > 1e-8 && axis.norm().is_finite(),
            "请输入非零方向"
        );
        let u = p["u_iso"].as_f64().unwrap_or(o["u_iso"].as_f64().unwrap());
        ensure!((0.0..=2.).contains(&u), "客体 Uiso 超出范围");
        o["pose"] = json!({"centre":centre,"axis":axis.normalize(),"u_iso":u})
    }
    Ok(())
}

pub fn candidate(host: &Model, result: &Value, notes: &mut Vec<String>) -> Result<Option<Model>> {
    let report = &result["guest"];
    let chosen = report["selected"]
        .as_str()
        .context("缺少预先选择的取向模型")?;
    let params = &report["models"][chosen]["parameters"];
    let occ = params["occupancy"].as_f64().context("缺少客体占位")?;
    let delta = &report["audit_selected_minus_empty"];
    let ci = delta["ci95"].as_array().context("缺少独立检验区间")?;
    if ci.get(1).and_then(Value::as_f64).is_none_or(|v| v >= 0.) {
        notes.push("独立反射集的 ΔR1 置信区间上限不低于零，客体改善尚不明确".into())
    }
    if occ < 1e-5 {
        notes.push("客体占位接近零，保留空主体".into());
        return Ok(None);
    }
    let fit = pro::to_model(host, &result["structure"], false)?;
    let mut state = State::new(host.clone(), None);
    let peaks = host
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| a.is_q().then_some(i))
        .collect::<Vec<_>>();
    if !peaks.is_empty() {
        edit_atoms::remove(&mut state, &peaks)
    }
    let mut m = state.model;
    let n = m.atoms.len();
    ensure!(
        fit.atoms.len() > n && fit.atoms.len() <= n + 5,
        "客体位点数无效"
    );
    for (a, b) in m.atoms.iter_mut().zip(&fit.atoms) {
        ensure!(
            a.key() == b.key() && (a.p - b.p).norm() < 1e-6,
            "返回的主体与原始模型不一致"
        );
        if (a.occ - b.occ).abs() > 1e-8 {
            a.occ = b.occ;
            a.sof = None;
            a.fixed[3] = true;
            a.occ_su = None;
        }
    }
    let two = fit.atoms[n..].iter().any(|x| x.label == "NGA")
        && fit.atoms[n..].iter().any(|x| x.label == "NGB");
    let mut available =
        (1..=998).filter(|i| !m.atoms.iter().any(|a| a.part.unsigned_abs() == *i as u32));
    let part = [
        available.next().context("没有可用 PART")?,
        available.next().context("没有可用 PART")?,
    ];
    let mut totals = [0.; 2];
    for mut atom in fit.atoms.into_iter().skip(n) {
        ensure!(GUEST_LABELS.contains(&atom.label.as_str()), "未知客体位点");
        ensure!(
            m.mult(atom.p) == m.ops.len(),
            "客体靠近特殊位置，请检查占位与对称性"
        );
        let k = usize::from(atom.el == "O");
        totals[k] += atom.occ;
        if two && atom.label != "NG0" {
            atom.part = part[usize::from(atom.label.ends_with('B'))];
            atom.assembly = "GUEST".into()
        }
        atom.fixed = [true; 5];
        m.atoms.push(atom)
    }
    ensure!(
        (totals[0] - 2. * occ).abs() < 1e-7 && (totals[1] - occ).abs() < 1e-7,
        "双向客体占位不守恒"
    );
    m.cards
        .retain(|x| !matches!(shelx::key(x).as_str(), "BASF" | "TWIN" | "ABIN"));
    if let Some(rows) = report["law"].as_array() {
        let t: Vec<_> = rows
            .iter()
            .filter_map(Value::as_array)
            .flatten()
            .map(|v| v.as_f64().context("矩阵元素无效"))
            .collect::<Result<_>>()?;
        ensure!(t.len() == 9, "孪晶矩阵大小无效");
        m.cards.push(format!(
            "TWIN {} 2",
            t.iter()
                .map(|v| format!("{v:.0}"))
                .collect::<Vec<_>>()
                .join(" ")
        ));
        m.cards.push(format!(
            "BASF {:.8}",
            params["twin_fraction"].as_f64().context("缺少第二畴分数")?
        ))
    }
    if let Some(x) = params["scale"].as_f64().filter(|&f| f > 0.)
        && let Some(f) = m.fvar.first_mut()
    {
        *f = x
    }
    m.xyz_cov = None;
    m.metrics = Metrics::default();
    m.metadata.insert("studio.guest".into(),json!({"molecule":"N2O","pose":report["pose"],"decision":chosen,"parameters":params,"audit_delta_R1":delta}).to_string());
    notes.push(
        "客体位置、占位与 Uiso 已固定。NG0 为共用中心，NGA/OGA 和 NGB/OGB 为两个取向。".into(),
    );
    m.fix_unit();
    m.validate()?;
    Ok(Some(m))
}
