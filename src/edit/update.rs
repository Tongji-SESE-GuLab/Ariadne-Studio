//! Incorporate a second parameter set in the same crystallographic frame.
//! Atom keys, rather than a file's iteration order, define correspondence.
use super::*;
use crate::{engine::pro, io::shelx, quality::Collection, weighting};
use std::collections::BTreeMap;

pub fn read(s: &Session, name: &str, bytes: &[u8], block: Option<&str>) -> Result<Model> {
    let format = suffix(name);
    if matches!(format.as_str(), "ariadne" | "arx") {
        return Ok(crate::project::restore(bytes)?.state.model);
    }
    let body = String::from_utf8_lossy(bytes);
    if format == "json" {
        let raw: Value = serde_json::from_str(&body)?;
        let fit = if raw["refinement"].is_object() {
            &raw["refinement"]
        } else {
            &raw
        };
        let input = &s.state.model;
        if fit["structure"]["atoms"].is_array() {
            // Validate the incoming cell, operations and elements before the
            // refinement adapter applies the current site's constraints.
            let check = pro::to_model(input, &fit["structure"], false)?;
            verify_frame(input, &check)?;
            let map: BTreeMap<_, _> = check.atoms.iter().map(|a| (&a.label, &a.el)).collect();
            for a in input.atoms.iter().filter(|a| !a.is_q()) {
                ensure!(
                    map.get(&a.key()) == Some(&&a.el),
                    "Ariadne Pro 返回的元素或位点不一致 · {}",
                    a.key()
                )
            }
            let mut other = pro::to_model(input, &fit["structure"], true)?;
            if let Some(k) = fit["scale"].as_f64().filter(|v| *v > 0.)
                && let Some(scale) = other.fvar.first_mut()
            {
                *scale = k.sqrt()
            }
            pro::finalize(&mut other, fit, &fit["options"], &mut vec![])?;
            return Ok(other);
        }
        if let Some(v) = raw.get("model").filter(|v| v["atoms"].is_array()) {
            return io::read("model.json", &v.to_string());
        }
    }
    if matches!(format.as_str(), "cif" | "mmcif" | "mcif") {
        let m = io::cif::read(&body, block)?;
        m.validate()?;
        return Ok(m);
    }
    io::read(name, &body)
}

fn verify_frame(a: &Model, b: &Model) -> Result<()> {
    ensure!(
        a.cell
            .params
            .iter()
            .zip(&b.cell.params)
            .enumerate()
            .all(|(i, (x, y))| (x - y).abs() <= if i < 3 { 0.00051 } else { 0.0051 }),
        "晶胞不一致，请先核对轴顺序，或用叠合工具比较两个结构"
    );
    ensure!(
        a.ops.len() == b.ops.len() && a.ops.iter().all(|op| b.ops.iter().any(|t| op.eq_mod(t))),
        "两个模型的空间群操作不一致，请核对空间群和原点"
    );
    Ok(())
}
fn parameters(m: &mut Model, b: &Model) -> Result<Vec<String>> {
    let mut changed = vec![];
    if b.fvar.len() > 1 || m.fvar.len() <= 1 {
        ensure!(m.fvar.len() == b.fvar.len(), "两份结构的 FVAR 数目不同");
        if m.fvar != b.fvar {
            changed.push("FVAR".into());
            m.fvar = b.fvar.clone()
        }
    }
    let overrides = |model: &Model, key: &str| {
        model
            .cards
            .iter()
            .rev()
            .find(|s| shelx::key(s) == key)
            .cloned()
    };
    if let Some(w) = overrides(b, "WGHT") {
        let w = weighting::Scheme::parse(&w)?;
        if weighting::Scheme::active(m)? != w {
            weighting::use_scheme(m, w);
            changed.push("WGHT".into())
        }
        let next = weighting::proposed(b)
            .map(weighting::Scheme::parse)
            .transpose()?;
        if weighting::proposed(m) != weighting::proposed(b) {
            changed.push("WGHT (建议)".into());
            weighting::store(m, next)
        }
    }
    for key in ["BASF", "EXTI", "SWAT"] {
        if let (Some(old), Some(next)) = (overrides(m, key), overrides(b, key)) {
            let n = next.split_whitespace().skip(1).collect::<Vec<_>>();
            let v = values(&n)?;
            if key == "BASF" {
                ensure!(
                    old.split_whitespace().count() == n.len() + 1
                        && v.iter().all(|&x| x >= 0.)
                        && v.iter().sum::<f64>() <= 1.000001,
                    "BASF 畴数或分数不匹配"
                );
                ensure!(
                    crate::native::observations::laws(m, &Value::Null)?
                        == crate::native::observations::laws(b, &Value::Null)?,
                    "两个模型的 TWIN 操作不同"
                )
            }
            if old != next {
                m.cards.retain(|l| shelx::key(l) != key);
                m.cards.push(next);
                changed.push(key.into());
            }
        }
    }
    Ok(changed)
}
/// Remap the packed lower triangle when two refiners order atom rows
/// differently. A covariance array may omit Fourier peaks at the end.
fn permute_covariance(b: &Model, indices: &[usize]) -> Result<Option<Arc<Vec<f64>>>> {
    let Some(c) = &b.xyz_cov else { return Ok(None) };
    let tri = |n: usize| n * (n + 1) / 2;
    ensure!(
        (c.len() == tri(3 * indices.len()) || c.len() == tri(3 * b.atoms.len()))
            && c.iter().all(|v| v.is_finite()),
        "坐标协方差矩阵的大小或数值无效"
    );
    let ix = indices
        .iter()
        .flat_map(|&i| [3 * i, 3 * i + 1, 3 * i + 2])
        .collect::<Vec<_>>();
    let mut out = Vec::with_capacity(tri(ix.len()));
    for (i, &a) in ix.iter().enumerate() {
        for &j in &ix[..=i] {
            let x = *c
                .get(tri(a.max(j)) + a.min(j))
                .context("坐标协方差索引不完整")?;
            ensure!(a != j || x >= -1e-15, "协方差矩阵包含负方差");
            out.push(x);
        }
    }
    Ok(Some(Arc::new(out)))
}
fn synchronize_links(m: &mut Model) -> Result<()> {
    let mut physical = m.clone();
    if !m.fvar.is_empty() {
        shelx::replace_fvars(&mut physical, m.fvar.clone())?
    }
    crate::native::shared::refresh(&mut physical)?;
    for (a, p) in m.atoms.iter_mut().zip(&physical.atoms) {
        if a.is_q() {
            continue;
        }
        ensure!(
            (p.p - a.p).amax() < 0.00006 && (p.occ - a.occ).abs() < 0.00051,
            "{} 与当前的坐标或占位 FVAR 不匹配",
            a.key()
        );
        ensure!(
            (p.u_cart(&m.cell) - a.u_cart(&m.cell)).amax() < 0.00055,
            "{} 与当前的位移参数关联不匹配",
            a.key()
        );
        a.p = p.p;
        a.occ = p.occ;
        a.u = p.u;
        a.aniso = p.aniso;
    }
    Ok(())
}
fn update(state: &mut State, b: &Model, name: &str, xyz: bool) -> Result<Value> {
    let a = &state.model;
    verify_frame(a, b)?;
    let map = b
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, t)| !t.is_q())
        .map(|(i, t)| (t.key().to_ascii_uppercase(), i))
        .collect::<BTreeMap<_, _>>();
    let old = a.atoms.iter().filter(|t| !t.is_q()).collect::<Vec<_>>();
    let n = old.len();
    ensure!(
        n > 0 && n == map.len(),
        "当前结构有 {n} 个原子，输入结构有 {} 个，请先核对位点",
        map.len()
    );
    let indices = old
        .iter()
        .map(|a| {
            let i = *map
                .get(&a.key().to_ascii_uppercase())
                .with_context(|| format!("输入模型缺少 {}", a.key()))?;
            let t = &b.atoms[i];
            ensure!(t.el == a.el, "{} 的元素从 {} 变为 {}", a.key(), a.el, t.el);
            Ok(i)
        })
        .collect::<Result<Vec<_>>>()?;
    let cov = if xyz {
        None
    } else {
        permute_covariance(b, &indices)?
    };
    let mut before_notes = vec![];
    let baseline = crate::quality::assess_update(state, &mut before_notes).map(|mut metrics| {
        metrics.result_source = Some("当前模型 · 当前反射重算".into());
        metrics
    });
    let recorded = a.metrics.clone();
    let collection = Collection::snapshot(state);
    let peaks = a
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, r)| r.is_q().then_some(i))
        .collect::<Vec<_>>();
    let prior = old.into_iter().cloned().collect::<Vec<_>>();
    if !peaks.is_empty() {
        edit_atoms::remove(state, &peaks)
    }
    let m = &mut state.model;
    let global = if xyz { vec![] } else { parameters(m, b)? };
    for (site, &j) in m.atoms.iter_mut().zip(&indices) {
        let other = &b.atoms[j];
        site.p = other.p;
        site.sigma = other.sigma;
        if xyz {
            continue;
        }
        ensure!(
            site.aniso.is_some() == other.aniso.is_some()
                || site.u_link.is_none() && site.u_code.iter().all(Option::is_none),
            "{} 的热运动模型与现有约束冲突",
            site.key()
        );
        if site.u_link.is_some() && other.u_link.is_some() {
            site.u_link = other.u_link
        }
        site.occ = other.occ;
        site.occ_su = other.occ_su;
        site.u = other.u;
        site.u_su = other.u_su;
        site.aniso = other.aniso;
        site.aniso_su = other.aniso_su;
        if let Some(u) = site.aniso {
            site.u = m.cell.cart_u(u).trace() / 3.
        }
    }
    synchronize_links(m)?;
    let mut rows = vec![];
    let mut sum = 0.;
    let mut max: f64 = 0.;
    let mut transitions = 0;
    for (site, old) in m.atoms.iter().zip(&prior) {
        let movement = (m.cell.a * (site.p - old.p)).norm();
        let delta = (site.u_cart(&m.cell) - old.u_cart(&m.cell)).norm();
        let occ = site.occ - old.occ;
        sum += movement.powi(2);
        max = max.max(movement);
        if site.aniso.is_some() != old.aniso.is_some() {
            transitions += 1
        }
        if movement > 1e-9
            || delta > 1e-9
            || occ.abs() > 1e-9
            || site.aniso.is_some() != old.aniso.is_some()
        {
            rows.push(json!({"label":site.key(),"before":old.p,"after":site.p,"distance":movement,
                "du":site.u-old.u,"tensor_change":delta,"docc":occ,"anisotropic":site.aniso.is_some()}));
        }
    }
    rows.sort_by(|a, b| {
        b["distance"]
            .as_f64()
            .unwrap()
            .total_cmp(&a["distance"].as_f64().unwrap())
    });
    if !xyz {
        m.atoms.extend(b.atoms.iter().filter(|a| a.is_q()).cloned())
    }
    m.validate()?;
    let mut report = json!({"kind":"parameter-update","name":name,"count":n,"changed":rows.len(),"rows":rows,"rms":(sum/n as f64).sqrt(),
        "maximum":max,"global":global,"new_peaks":m.atoms.len()-n,"old_peaks":peaks.len(),"covariance":cov.is_some(),
        "xyz_only":xyz,"transitions":transitions,"reported":b.metrics});
    state.model_changed();
    state.listing = None;
    state.model.xyz_cov = cov;
    if let Some(original) = collection {
        original.restore(state)
    }
    let mut notes = before_notes
        .into_iter()
        .map(|q| format!("导入前 · {q}"))
        .collect::<Vec<_>>();
    report["recorded"] = json!(recorded);
    report["baseline"] = json!(baseline);
    if let Some(q) = crate::quality::assess_update(state, &mut notes) {
        report["evaluation"] = json!(q);
        state.model.metrics = q;
    }
    report["notes"] = json!(notes);
    report["unit"] = json!(state.model.probe().units());
    Ok(report)
}
pub fn apply(
    s: &mut Session,
    name: &str,
    input: &Model,
    xyz: bool,
    preview: bool,
) -> Result<Answer> {
    let report = if preview {
        update(&mut s.state.clone(), input, name, xyz)?
    } else {
        update(&mut s.state, input, name, xyz)?
    };
    let msg = format!(
        "{} {} 个位点，坐标 RMSD {:.4} Å",
        if preview { "已核对" } else { "已更新" },
        report["count"],
        report["rms"].as_f64().unwrap()
    );
    let mut ans = Answer::data(msg, report);
    if !preview {
        ans = ans.remember();
        ans.keep_map = false
    }
    Ok(ans)
}
pub(super) fn command(s: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    let mut name = None;
    let mut xyz = false;
    let mut preview = false;
    for &v in t {
        match v {
            "-xyz" => xyz = true,
            "-preview" => preview = true,
            _ => {
                ensure!(
                    !v.starts_with('-') && name.is_none(),
                    "{cmd} [文件] [-xyz] [-preview]"
                );
                name = Some(v)
            }
        }
    }
    let name = name.unwrap_or("");
    if cmd == "updatejson" && !name.is_empty() {
        ensure!(suffix(name) == "json", "UpdateJSON 需要 .json 文件")
    }
    if !name.is_empty()
        && let Ok(bytes) = s.project_file(name)
    {
        let input = read(s, name, bytes, None)?;
        return apply(s, name, &input, xyz, preview);
    }
    Ok(Answer::event(
        "open",
        json!({"name":name,"mode":if preview{"update-preview"}else{"update"},
        "options":if xyz{vec!["-xyz"]}else{vec![]}}),
    ))
}
