//! Assemble agreement statistics once per fitted model. Agreement between
//! measured intensities and agreement with the model have separate sources.
pub mod agreement;
pub mod cycles;
pub mod history;
pub mod parameters;
pub(crate) mod progress;
use crate::{crystal::*, density, io, reflections::Data};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeSet, sync::Arc};

// Collection statistics describe the measurements, not the refined coordinates.
// Retain them through edits only while the data and grouping rules are unchanged.
impl Metrics {
    pub(crate) fn collection(&self) -> Self {
        Self {
            r_int: self.r_int,
            r_sigma: self.r_sigma,
            r_meas: self.r_meas,
            r_pim: self.r_pim,
            measured: self.measured,
            unique: self.unique,
            d_min: self.d_min,
            d_max: self.d_max,
            mean_i_sigma: self.mean_i_sigma,
            merged_i_sigma: self.merged_i_sigma,
            cc_half: self.cc_half,
            redundancy: self.redundancy,
            data_source: self.data_source.clone(),
            completeness: self.completeness,
            completeness_full: self.completeness_full,
            point_completeness: self.point_completeness,
            theta_min: self.theta_min,
            theta_max: self.theta_max,
            theta_full: self.theta_full,
            friedel_pairs: self.friedel_pairs,
            friedel_coverage: self.friedel_coverage,
            ..Default::default()
        }
    }
}

#[derive(PartialEq)]
struct Selection {
    cell: [f64; 6],
    wavelength: f64,
    ops: Vec<String>,
    omit: BTreeSet<H>,
    rules: Vec<String>,
    hklf: String,
}
impl Selection {
    fn of(m: &Model) -> Self {
        let mut ops = m.ops.iter().map(Op::xyz).collect::<Vec<_>>();
        ops.sort();
        let rules = m
            .cards
            .iter()
            .filter(|l| matches!(io::shelx::key(l).as_str(), "SHEL" | "OMIT" | "MERG"))
            .map(|l| {
                l.split_whitespace()
                    .collect::<Vec<_>>()
                    .join(" ")
                    .to_ascii_uppercase()
            })
            .collect();
        Self {
            cell: m.cell.params,
            wavelength: m.wavelength,
            ops,
            omit: m.omit.clone(),
            rules,
            hklf: m.hklf.clone(),
        }
    }
}
pub(crate) struct Collection {
    data: Option<Arc<Data>>,
    selection: Selection,
    method: Option<String>,
    metrics: Metrics,
}
impl Collection {
    pub(crate) fn snapshot(s: &crate::edit::State) -> Option<Self> {
        let m = &s.model;
        let q = &m.metrics;
        if q.r_int.is_none()
            && q.r_sigma.is_none()
            && q.completeness.is_none()
            && q.completeness_full.is_none()
            && q.measured.is_none()
            && q.unique.is_none()
            && q.d_min.is_none()
        {
            return None;
        }
        Some(Self {
            data: s.data.as_ref().or(s.fcf.as_ref()).cloned(),
            selection: Selection::of(m),
            method: m.metadata.get("studio.merge_method").cloned(),
            metrics: q.collection(),
        })
    }
    pub(crate) fn restore(self, s: &mut crate::edit::State) {
        let same = match (&self.data, &s.data) {
            (None, None) => true,
            (Some(a), Some(b)) => Arc::ptr_eq(a, b),
            _ => false,
        };
        if same
            && self.method.as_ref() == s.model.metadata.get("studio.merge_method")
            && self.selection == Selection::of(&s.model)
        {
            s.model.metrics = self.metrics;
        }
    }
}

/// A pre-merged file cannot reproduce the internal agreement of the original
/// measurements. When the unique count and selection agree, keep the recorded
/// collection values, with their source, separate from the new model residuals.
pub(crate) fn inherit_merged(m: &mut Model, input: &Model, stats: &Value) {
    let old = &input.metrics;
    let Some(n) = count(&stats["unique"]) else {
        return;
    };
    if stats["multiple"] != 0
        || n == 0
        || old.r_int.is_none()
        || old.unique.or(old.reflections) != Some(n)
        || old.measured.is_some_and(|x| x < n)
        || Selection::of(input) != Selection::of(m)
    {
        return;
    }
    let mut original = old.collection();
    let source = old
        .data_source
        .as_deref()
        .unwrap_or("原始记录")
        .trim_end_matches(" · 合并前");
    original.data_source = Some(format!("{source} · 合并前"));
    if original.redundancy.is_none() {
        original.redundancy = old.measured.map(|k| k as f64 / n as f64);
    }
    let mut next = std::mem::take(&mut m.metrics);
    next.r_int = original.r_int;
    next.r_sigma = original.r_sigma.or(next.r_sigma);
    next.measured = original.measured.or(next.measured);
    next.redundancy = original.redundancy.or(next.redundancy);
    next.mean_i_sigma = original.mean_i_sigma;
    next.data_source = original.data_source.clone();
    next.supplement(&original);
    m.metrics = next;
}
fn count(v: &Value) -> Option<usize> {
    v.as_u64().map(|n| n as usize)
}
pub fn friedel(m: &Model) -> bool {
    crate::reflections::merge_mode(m) >= 3
}
pub fn near(m: &Model, p: V) -> Option<ResidualSite> {
    let mut nearest = None;
    let mut best = f64::INFINITY;
    for op in &m.ops {
        let mate = op.apply(p);
        for a in m.atoms.iter().filter(|a| !a.is_q()) {
            let (shift, _, d) = m.cell.closest(mate - a.p);
            if d + 1e-9 < best {
                best = d;
                nearest = Some(ResidualSite {
                    frac: p,
                    near: a.key(),
                    distance: d,
                    display_frac: Some(mate + v(shift)),
                });
            }
        }
    }
    nearest
}
fn npd(m: &Model) -> usize {
    m.atoms
        .iter()
        .filter(|a| !a.is_q() && crate::adp::eigensystem(a.u_cart(&m.cell)).0[2] <= 0.)
        .count()
}
/// A separately attached log is available through Lst(). Auto-link only
/// a companion of a refined RES with matching final statistics.
pub fn matching_listing(m: &Model, log: &Value) -> bool {
    let q = &m.metrics;
    let t = &log["params"];
    let close = |k: &str, x: Option<f64>, tol: f64| {
        x.zip(t[k].as_f64())
            .is_some_and(|(a, b)| (a - b).abs() <= tol)
    };
    t["program"] == "SHELXL"
        && q.reflections.is_some()
        && q.reflections == count(&t["ref_used"])
        && close("R1", q.r1, 0.000051)
        && close("R1all", q.r1_all, 0.000051)
        && q.parameters
            .zip(count(&t["param_n"]))
            .is_none_or(|(a, b)| a == b)
        && [("peak", q.residual[1]), ("hole", q.residual[0])]
            .into_iter()
            .all(|(k, x)| x.is_none() || t[k].is_null() || close(k, x, 0.00551))
}
/// Attach a companion log whether it was opened with the model or later.
pub fn link_listing(m: &mut Model, model_name: &str, name: &str, raw: &[u8]) -> bool {
    let Some((base, ext)) = model_name.rsplit_once('.') else {
        return false;
    };
    if !ext.eq_ignore_ascii_case("res")
        || !name
            .rsplit_once('.')
            .is_some_and(|(n, t)| n.eq_ignore_ascii_case(base) && t.eq_ignore_ascii_case("lst"))
    {
        return false;
    }
    let Ok(v) = io::listing::parse(name, &String::from_utf8_lossy(raw)) else {
        return false;
    };
    if !matching_listing(m, &v) {
        return false;
    }
    from_listing(m, &v);
    m.metrics.result_source = Some("SHELXL · RES + LST".into());
    m.metadata
        .insert("studio.merge_method".into(), "shelx".into());
    true
}

/// Supplement a RES from the matching block of SHELXL's accompanying CIF.
/// The cell, number of data and final agreement factors identify the run.
/// Never import atom positions, scale, restraints or weights from a sidecar.
pub(crate) fn link_cif(
    m: &mut Model,
    model_name: &str,
    name: &str,
    blocks: &[io::cif::Block],
) -> bool {
    let Some((stem, extension)) = model_name.rsplit_once('.') else {
        return false;
    };
    if !extension.eq_ignore_ascii_case("res")
        || !name
            .rsplit_once('.')
            .is_some_and(|(n, _)| stem.eq_ignore_ascii_case(n))
    {
        return false;
    }
    let q = &m.metrics;
    let close = |a: Option<f64>, b: Option<f64>, eps: f64| {
        a.zip(b).is_some_and(|(u, v)| (u - v).abs() <= eps)
    };
    let mut candidates = blocks.iter().filter_map(|b| {
        let cell = b.cell().ok()?;
        if cell
            .params
            .iter()
            .zip(m.cell.params)
            .any(|(x, y)| (x - y).abs() > 0.0005 * y.abs().max(1.))
        {
            return None;
        }
        let t = io::cif::reported(b, m.wavelength);
        if q.reflections.is_none()
            || q.reflections != t.reflections
            || !close(q.r1, t.r1, 0.000051)
            || !close(q.r1_all, t.r1_all, 0.000051)
            || q.parameters.zip(t.parameters).is_some_and(|(x, y)| x != y)
            || q.residual
                .iter()
                .zip(t.residual)
                .any(|(&x, y)| x.is_some() && y.is_some() && !close(x, y, 0.00551))
        {
            return None;
        }
        Some(t)
    });
    let Some(t) = candidates.next() else {
        return false;
    };
    if candidates.next().is_some() {
        return false;
    }
    m.metrics.supplement(&t);
    if t.flack.is_some() {
        m.metrics.flack = t.flack;
    }
    if m.metrics.result_source.as_deref() != Some("SHELXL · RES + LST") {
        m.metrics.result_source = Some("SHELX · RES + CIF".into());
    }
    true
}
/// Only a listing generated with the candidate may supply its final values.
/// Keep the higher-precision extrema in the matching SHELX RES file.
pub fn from_listing(m: &mut Model, v: &Value) {
    let p = &v["params"];
    m.metrics.fit_parameters = parameters::from_listing(m, v);
    let t = &mut m.metrics;
    if let Some((a, b, rho)) = t
        .fit_parameters
        .as_ref()
        .and_then(|p| p.correlations.first())
    {
        t.max_correlation = Some(*rho);
        t.correlated_parameters = Some(format!("{a} / {b}"))
    }
    t.trace = cycles::Trace::from_listing(v);
    for (field, key) in [
        (&mut t.r1, "R1"),
        (&mut t.r1_all, "R1all"),
        (&mut t.wr2, "wR2"),
        (&mut t.gof, "S"),
        (&mut t.gof_restrained, "rS"),
        (&mut t.r_int, "Rint"),
        (&mut t.r_sigma, "Rsig"),
        (&mut t.shift, "max_shift/esd"),
        (&mut t.mean_shift, "mean_shift/esd"),
    ] {
        if let Some(x) = p[key].as_f64() {
            *field = Some(x)
        }
    }
    for (field, key) in [
        (&mut t.reflections, "ref_used"),
        (&mut t.observed, "ref_4sig"),
        (&mut t.parameters, "param_n"),
        (&mut t.restraints, "restraints"),
        (&mut t.measured, "ref_total"),
        (&mut t.unique, "ref_unique"),
    ] {
        if let Some(n) = count(&p[key]) {
            *field = Some(n)
        }
    }
    if let Some(key) = p["max_shift/esd_parameter"].as_str() {
        t.shift_parameter = Some(
            format!(
                "{} {}",
                p["max_shift/esd_object"].as_str().unwrap_or_default(),
                key
            )
            .trim()
            .to_owned(),
        )
    }
    t.shift = t.shift.map(f64::abs);
    // A deposited CIF may report the quotient estimate even when the LST
    // also includes a classical full-matrix estimate. Keep both methods.
    if t.flack.is_none()
        && let Some(x) = p["parson"].as_str().or_else(|| p["flack"].as_str())
    {
        t.flack = Some(x.into())
    }
    if t.r_int.is_some() || t.r_sigma.is_some() {
        t.data_source = Some("SHELXL · LST".into())
    }
    if let Some(rows) = v["extrema"].as_array() {
        for r in rows {
            let k = usize::from(r["type"] == "peak");
            if let Ok(frac) = serde_json::from_value::<V>(r["frac"].clone()) {
                m.metrics.residual_sites[k] = near(m, frac);
                if m.metrics.residual[k].is_none() {
                    m.metrics.residual[k] = r["height"].as_f64()
                }
            }
        }
    }
    if m.metrics.residual.iter().any(Option::is_some) {
        m.metrics.residual_source = Some("SHELXL".into())
    }
}
pub fn populate_data(m: &mut Model, d: &Data) -> Result<Value> {
    let stats = d.stats(m, friedel(m))?;
    let q = &mut m.metrics;
    if d.format != 5 {
        let method = if stats["merge_method"] == "shelx" {
            "SHELX 合并"
        } else {
            "方差倒数合并"
        };
        let original = (q.r_int.is_some(), q.r_sigma.is_some());
        q.r_int = q.r_int.or_else(|| stats["r_int"].as_f64());
        q.r_sigma = q.r_sigma.or_else(|| stats["r_sigma"].as_f64());
        let mut changed = vec![];
        if !original.0 && q.r_int.is_some() {
            changed.push("Rint")
        }
        if !original.1 && q.r_sigma.is_some() {
            changed.push("Rσ")
        }
        if !changed.is_empty() {
            q.data_source = Some(match &q.data_source {
                Some(label) if original.0 || original.1 => {
                    format!("{label} · {} 由{method}补算", changed.join("、"))
                }
                _ => method.into(),
            })
        }
    } else {
        q.measured = q.measured.or_else(|| count(&stats["overlap_groups"]));
    }
    q.r_meas = q.r_meas.or_else(|| stats["r_meas"].as_f64());
    q.r_pim = q.r_pim.or_else(|| stats["r_pim"].as_f64());
    q.cc_half = q.cc_half.or_else(|| stats["cc_half"].as_f64());
    q.merged_i_sigma = q
        .merged_i_sigma
        .or_else(|| stats["merged_i_sigma"].as_f64());
    q.friedel_coverage = q
        .friedel_coverage
        .or_else(|| stats["friedel_coverage"].as_f64());
    q.friedel_pairs = q.friedel_pairs.or_else(|| count(&stats["friedel_pairs"]));
    q.point_completeness = q
        .point_completeness
        .or_else(|| stats["point_completeness"].as_f64());
    q.measured = q.measured.or_else(|| count(&stats["used"]));
    q.unique = q.unique.or_else(|| count(&stats["unique"]));
    q.completeness = q
        .completeness
        .or_else(|| stats["laue_completeness"].as_f64());
    q.d_min = q.d_min.or_else(|| stats["d_min"].as_f64());
    q.d_max = q.d_max.or_else(|| stats["d_max"].as_f64());
    let theta = |d: f64| {
        (d > 0. && m.wavelength > 0. && m.wavelength <= 2. * d)
            .then(|| (m.wavelength / (2. * d)).asin().to_degrees())
    };
    q.theta_min = q.theta_min.or_else(|| q.d_max.and_then(theta));
    q.theta_max = q.theta_max.or_else(|| q.d_min.and_then(theta));
    if stats["multiple"] == 0 && q.r_int.is_some() {
        // The mean I/sigma in this file is for merged data. Only a recorded
        // multiplicity or compatible collection counts can describe raw data.
        if let (Some(n), Some(k)) = (q.measured, q.unique)
            && n > k
            && k > 0
            && count(&stats["unique"]) == Some(k)
        {
            q.redundancy.get_or_insert(n as f64 / k as f64);
        }
    } else {
        q.mean_i_sigma = q.mean_i_sigma.or_else(|| stats["mean_i_sigma"].as_f64());
        q.redundancy = q.redundancy.or_else(|| stats["redundancy"].as_f64());
    }
    Ok(stats)
}
pub fn map_step(m: &Model) -> f64 {
    // Keep the output near one million samples on large cells. dims_for()
    // also requires the Nyquist spacing of every symmetry equivalent.
    let approx = m.cell.params[..3].iter().product::<f64>();
    (approx / 1_400_000.).cbrt().clamp(0.14, 1.0)
}
fn residuals(
    m: &mut Model,
    d: &Data,
    fab: Option<&str>,
    kind: &str,
    replace: bool,
) -> Result<Vec<&'static str>> {
    let step = map_step(m);
    let grid = density::synthesis(m, d, kind, step, fab)?;
    let mut values = [None; 2];
    let mut sites = [None, None];
    for k in 0..2 {
        if let Some(p) = grid.peaks.iter().find(|p| (p.value > 0.) == (k == 1)) {
            values[k] = Some(p.value);
            sites[k] = near(m, p.p)
        } else {
            let val = if k == 0 { grid.min } else { grid.max };
            values[k] = Some(val);
            if grid.sigma > 0.
                && let Some(i) = grid.values.iter().position(|x| (*x as f64) == val)
            {
                sites[k] = near(m, density::frac(grid.dims, i))
            }
        }
    }
    let mut filled = vec![];
    let q = &mut m.metrics;
    for (k, label) in ["hole", "peak"].into_iter().enumerate() {
        if replace || q.residual[k].is_none() {
            q.residual[k] = values[k];
            q.residual_sites[k] = sites[k].take();
            filled.push(label);
        }
    }
    if replace || q.residual_rms.is_none() {
        q.residual_rms = Some(grid.sigma);
        filled.push("residual_rms");
    }
    let [x, y, z] = grid.dims;
    let from = if kind == "fcf" {
        "FCF · Fo−Fc"
    } else {
        "Fo−Fc"
    };
    let computed = format!("{from} · {x}×{y}×{z}");
    q.residual_source = Some(match &q.residual_source {
        Some(saved) if !replace && filled.len() != 3 => format!(
            "{saved} · {} 由 {computed} 补算",
            filled
                .iter()
                .map(|s| match *s {
                    "peak" => "Max peak",
                    "hole" => "Min hole",
                    _ => "RMS",
                })
                .collect::<Vec<_>>()
                .join("、")
        ),
        _ => computed,
    });
    Ok(filled)
}
pub fn complete(
    m: &mut Model,
    d: &Data,
    fab: Option<&str>,
    source: &str,
    detail: &Value,
    notes: &mut Vec<String>,
) {
    complete_from(m, d, fab, source, detail, notes, None)
}
pub(crate) fn complete_from(
    m: &mut Model,
    d: &Data,
    fab: Option<&str>,
    source: &str,
    detail: &Value,
    notes: &mut Vec<String>,
    input: Option<&Model>,
) {
    let fit = &detail["metrics"];
    if detail["scale"].is_number() || detail["parameter_names"].is_array() {
        m.metrics.fit_parameters = parameters::from_fit(m, detail, source)
    }
    m.metrics.npd = Some(npd(m));
    let q = &mut m.metrics;
    q.result_source = Some(source.into());
    if q.threshold.is_none()
        && matches!(source, "Rust" | "Ariadne Pro" | "Ariadne Do" | "SHELXL")
        && q.r1.is_some()
    {
        q.threshold = Some("I>2\\s(I)".into())
    }
    q.chi_squared = q.chi_squared.or_else(|| fit["chi_squared"].as_f64());
    q.wr2_gt = q.wr2_gt.or_else(|| fit["wr2_gt"].as_f64());
    q.sigma_rmse = q.sigma_rmse.or_else(|| fit["sigma_rmse"].as_f64());
    q.rank = q.rank.or_else(|| count(&fit["jacobian_rank"]));
    q.diffraction_rank = q
        .diffraction_rank
        .or_else(|| count(&fit["diffraction_jacobian_rank"]));
    q.dof = q.dof.or_else(|| fit["degrees_of_freedom"].as_i64());
    if let Some(n) = count(&fit["n_free"]).filter(|&n| n > 0) {
        q.n_free = Some(n);
        q.r1_free = fit["free"]["r1_all"].as_f64();
        q.wr2_free = fit["free"]["wr2"].as_f64()
    }
    if fit["identifiable"] != false && detail["status"] != "evaluation" {
        q.shift = q.shift.or_else(|| fit["max_shift_over_su"].as_f64());
        q.mean_shift = q.mean_shift.or_else(|| fit["mean_shift_over_su"].as_f64());
        q.shift_parameter = q
            .shift_parameter
            .take()
            .or_else(|| fit["max_shift_parameter"].as_str().map(str::to_owned));
    }
    if let Some(v) = detail["correlations"].as_array().and_then(|a| a.first())
        && let (Some(i), Some(j), Some(rho)) = (count(&v[0]), count(&v[1]), v[2].as_f64())
        && let (Some(a), Some(b)) = (
            detail["parameter_names"][i].as_str(),
            detail["parameter_names"][j].as_str(),
        )
    {
        q.max_correlation = Some(rho);
        q.correlated_parameters = Some(format!("{a} / {b}"))
    }
    q.observed = q.observed.or_else(|| count(&fit["n_gt"]));
    q.restraints = q
        .restraints
        .or_else(|| count(&fit["n_restraints"]))
        .or_else(|| count(&fit["restraint_residual_count"]));
    if let (Some(n), Some(p), Some(r), Some(chi), Some(extra)) = (
        q.reflections,
        q.parameters,
        q.restraints,
        fit["chi_squared"].as_f64(),
        fit["restraint_sum_squares"]
            .as_f64()
            .or_else(|| fit["restraint_sum"].as_f64()),
    ) && r > 0
        && n + r > p
        && fit["identifiable"] != false
    {
        q.gof_restrained = Some(((chi + extra) / (n + r - p) as f64).sqrt());
    }
    if q.trace.is_none() {
        q.trace = cycles::Trace::from_fit(q, detail, source)
    }
    match populate_data(m, d) {
        Ok(stats) => {
            if let Some(input) = input {
                inherit_merged(m, input, &stats)
            }
        }
        Err(e) => notes.push(format!("合并统计 · {e}")),
    }
    if (m.metrics.residual.iter().any(Option::is_none) || m.metrics.residual_rms.is_none())
        && let Err(e) = residuals(m, d, fab, "difference", false)
    {
        notes.push(format!("差值图峰谷 · {e}"))
    }
}
/// Evaluate the current coordinates without moving sites. The intensity scale
/// is refitted by scattering::evaluate. Only explicitly retained collection
/// statistics can accompany this model, never a previous shift or covariance.
fn fit_current(m: &mut Model, d: &Data, fab: Option<&str>, source: &str) -> Result<()> {
    let f = crate::scattering::evaluate(m, d, true, fab)?;
    let npd = Some(npd(m));
    m.metrics.fit_parameters = parameters::evaluation(m, f.scale, source);
    let q = &mut m.metrics;
    q.npd = npd;
    q.r1 = f.r1;
    q.r1_all = Some(f.r1_all);
    q.wr2 = Some(f.wr2);
    q.gof = f.gof;
    q.reflections = Some(f.n);
    q.observed = Some(f.observed);
    q.wr2_gt = f.wr2_gt;
    q.sigma_rmse = Some(f.sigma_rmse);
    q.chi_squared = Some(f.chi_squared);
    q.threshold = Some("I>2\\s(I)".into());
    q.result_source = Some(source.into());
    q.dof = q.parameters.map(|p| f.n as i64 - p as i64);
    Ok(())
}

/// Imported parameters belong to an external model. Rebuild the parameter
/// basis with the active document's constraints and evaluate its actual HKL.
pub(crate) fn assess_update(s: &crate::edit::State, notes: &mut Vec<String>) -> Option<Metrics> {
    let data = s.data().ok()?;
    let fab = s.fab.as_deref().map(String::as_str);
    let m = &s.model;
    let mut model = m.clone();
    model.metrics = Metrics::default();
    match crate::native::ls::parameter_counts(&model, data) {
        Ok((p, r)) => {
            model.metrics.parameters = Some(p);
            model.metrics.restraints = r
        }
        Err(e) => notes.push(format!("精修参数计数 · {e}")),
    }
    if let Err(e) = fit_current(&mut model, data, fab, "导入参数 · 当前反射重算") {
        notes.push(format!("拟合指标 · {e}"));
        return None;
    }
    match populate_data(&mut model, data) {
        Ok(stats) => inherit_merged(&mut model, m, &stats),
        Err(e) => notes.push(format!("合并统计 · {e}")),
    }
    if let Err(e) = residuals(&mut model, data, fab, "difference", true) {
        notes.push(format!("差值图峰谷 · {e}"))
    }
    Some(model.metrics)
}

pub fn readout(s: &crate::edit::State, calculate: bool) -> Result<Value> {
    let mut m = s.model.clone();
    let mut notes = vec![];
    let mut stats = Value::Null;
    let mut derived = vec![];
    m.metrics.npd = Some(npd(&m));
    if calculate {
        let d = s.data()?;
        let fab = s.fab.as_deref().map(String::as_str);
        m.metrics = Metrics {
            parameters: m.metrics.parameters,
            restraints: m.metrics.restraints,
            ..Default::default()
        };
        fit_current(&mut m, d, fab, "当前模型 · 重新计算")?;
        residuals(&mut m, d, fab, "difference", true)?;
    }
    if let Ok(d) = s.data() {
        let phased = s.data.is_none()
            && d.rows
                .iter()
                .any(|r| r.fc.is_some() && r.phase.is_some() && !r.excluded);
        let structural = m.atoms.iter().any(|a| !a.is_q());
        let q = &m.metrics;
        let reported = q.r1.is_some()
            || q.r1_all.is_some()
            || q.wr2.is_some()
            || q.gof.is_some()
            || q.residual.iter().any(Option::is_some)
            || q.residual_rms.is_some();
        if !calculate && (phased || structural && reported) {
            let fab = s.fab.as_deref().map(String::as_str);
            if structural
                && (m.metrics.wr2.is_none()
                    || m.metrics.gof.is_none() && m.metrics.parameters.is_some()
                    || m.metrics.r1_all.is_none()
                    || m.metrics.r1.is_none())
                && let Ok(f) = crate::scattering::evaluate(&m, d, true, fab)
            {
                let q = &mut m.metrics;
                for (k, field, x) in [
                    ("wr2", &mut q.wr2, Some(f.wr2)),
                    ("gof", &mut q.gof, f.gof),
                    ("r1_all", &mut q.r1_all, Some(f.r1_all)),
                    ("r1", &mut q.r1, f.r1),
                ] {
                    if field.is_none() && x.is_some() {
                        *field = x;
                        derived.push(k)
                    }
                }
            }
            if m.metrics.residual.iter().any(Option::is_none) || m.metrics.residual_rms.is_none() {
                match residuals(
                    &mut m,
                    d,
                    fab,
                    if phased { "fcf" } else { "difference" },
                    false,
                ) {
                    Ok(rows) => derived.extend(rows),
                    Err(e) => notes.push(format!("差值图峰谷 · {e}")),
                }
            }
        }
        match populate_data(&mut m, d) {
            Ok(v) => stats = v,
            Err(e) => notes.push(e.to_string()),
        }
    }
    let q = &m.metrics;
    let map_kind = if !calculate
        && s.data.is_none()
        && s.fcf.as_deref().is_some_and(|d| {
            d.rows
                .iter()
                .any(|r| r.fc.is_some() && r.phase.is_some() && !r.excluded)
        }) {
        "fcf"
    } else {
        "difference"
    };
    ensure!(
        !stats.is_null()
            || q.r1.is_some()
            || q.r1_all.is_some()
            || q.wr2.is_some()
            || q.gof.is_some()
            || q.r_int.is_some()
            || q.r_sigma.is_some()
            || q.reflections.is_some()
            || q.completeness.is_some()
            || q.completeness_full.is_some()
            || q.residual_rms.is_some()
            || q.residual.iter().any(Option::is_some),
        "请先加载反射文件或带精修结果的 RES、CIF"
    );
    Ok(
        json!({"kind":"refinement-summary","metrics":q,"unit":m.probe().units(),"stats":stats,"notes":notes,"derived":derived,"calculated":calculate,"map_kind":map_kind,"step":map_step(&m)}),
    )
}
