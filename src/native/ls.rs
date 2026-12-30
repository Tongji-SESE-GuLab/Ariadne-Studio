//! Damped full-matrix least squares on intensities. Weights are frozen inside
//! each trial step. Matrix assembly is blocked in observation space.
use super::{
    observations::{Kernel, Observations},
    params::{Point, Vars},
    restraint::Restraints,
};
use crate::{
    crystal::*,
    edit::{State, edit_atoms},
    engine::Outcome,
    reflections::Data,
    weighting::{self, Scheme},
};
use anyhow::{Context, Result, bail, ensure};
use nalgebra::{DMatrix as Matrix, DVector as Vector};
use serde_json::{Value, json};
use std::sync::atomic::{AtomicBool, Ordering};
use std::{fmt::Write as _, fs::File, io::Write as _, path::Path};

pub struct Fit {
    pub model: Model,
    pub detail: Value,
    pub notes: Vec<String>,
    pub report: String,
    pub intensities: String,
}
struct Problem<'a> {
    kernel: Kernel<'a>,
    vars: Vars,
    restraints: Restraints,
    obs: Observations,
    weights: Scheme,
    cancel: &'a AtomicBool,
}
struct Normal {
    ratios: [f64; 3],
    lhs: Matrix<f64>,
    rhs: Vector<f64>,
    weights: Vec<f64>,
    objective: f64,
    penalty: f64,
}
impl Problem<'_> {
    fn check(&self) -> Result<()> {
        ensure!(!self.cancel.load(Ordering::Relaxed), "计算已取消");
        Ok(())
    }
    fn predict(&self, p: &Point) -> Result<Vec<f64>> {
        let mut work = self.kernel.work(0);
        let mut y = Vec::with_capacity(self.obs.data.len());
        for (i, r) in self.obs.data.iter().enumerate() {
            if i % 512 == 0 {
                self.check()?
            }
            y.push(self.kernel.predict(&mut work, p, r, None));
        }
        Ok(y)
    }
    fn scale(&self, p: &Point) -> Result<f64> {
        let y = self.predict(p)?;
        let mut k = 1.;
        for it in 0..8 {
            let mut a = 0.;
            let mut b = 0.;
            let weights = if it == 0 {
                weighting::SIGMA
            } else {
                self.weights
            };
            for (&v, o) in y.iter().zip(&self.obs.data) {
                let w = weights.weight(&self.kernel.model.cell, &o.row, k * v);
                a += w * v * o.row.i;
                b += w * v * v;
            }
            ensure!(a > 0. && b > 0., "无法确定正的结构因子比例");
            k = a / b
        }
        Ok(k)
    }
    fn objective(&self, p: &Point, w: &[f64]) -> Result<f64> {
        let y = self.predict(p)?;
        let sum = y
            .iter()
            .zip(w)
            .zip(&self.obs.data)
            .map(|((&v, &w), q)| w * (q.row.i - v).powi(2))
            .sum::<f64>();
        Ok(sum + self.restraints.eval(p).iter().map(|x| x * x).sum::<f64>())
    }
    fn normal(&self, p: &Point) -> Result<Normal> {
        let n = self.vars.names.len();
        let mut lhs = Matrix::zeros(n, n);
        let mut rhs = Vector::zeros(n);
        let mut weights = Vec::with_capacity(self.obs.data.len());
        let mut objective = 0.;
        let mut work = self.kernel.work(n);
        let mut grad = vec![0.; n];
        let mut sums = [0.; 5];
        for chunk in self.obs.data.chunks(1024) {
            self.check()?;
            let mut j = Matrix::zeros(n, chunk.len());
            let mut r = Vector::zeros(chunk.len());
            for (q, (mut col, v)) in chunk.iter().zip(j.column_iter_mut().zip(r.iter_mut())) {
                grad.fill(0.);
                let y = self
                    .kernel
                    .predict(&mut work, p, q, Some((&self.vars, &mut grad)));
                let weight = self.weights.weight(&self.kernel.model.cell, &q.row, y);
                ensure!(weight > 0. && weight.is_finite(), "WGHT 生成无效权重");
                let fo = q.row.i.max(0.).sqrt();
                let diff = (fo - y.max(0.).sqrt()).abs();
                sums[0] += diff;
                sums[1] += fo;
                sums[2] += weight * q.row.i.powi(2);
                if q.row.i > 2. * q.row.sig {
                    sums[3] += diff;
                    sums[4] += fo
                }
                let w = weight.sqrt();
                for (a, &b) in col.iter_mut().zip(&grad) {
                    *a = b * w
                }
                *v = (q.row.i - y) * w;
                weights.push(weight);
            }
            objective += r.norm_squared();
            rhs += &j * r;
            lhs.gemm(1., &j, &j.transpose(), 1.);
        }
        let (pen, jac) = self.restraints.jacobian(p, &self.vars);
        let penalty = pen.norm_squared();
        if !pen.is_empty() {
            rhs -= jac.transpose() * pen;
            lhs += jac.transpose() * jac;
        }
        ensure!(
            lhs.iter().chain(rhs.iter()).all(|x| x.is_finite())
                && objective.is_finite()
                && penalty.is_finite(),
            "精修导数或残差非有限"
        );
        let ratios = [
            sums[0] / sums[1].max(1e-22),
            (objective / sums[2].max(1e-22)).sqrt(),
            if sums[4] > 0. {
                sums[3] / sums[4]
            } else {
                f64::NAN
            },
        ];
        Ok(Normal {
            ratios,
            lhs,
            rhs,
            objective: objective + penalty,
            weights,
            penalty,
        })
    }
}
fn invert(n: &Normal) -> (usize, Option<f64>, Option<Matrix<f64>>) {
    let mut scaled = n.lhs.clone();
    let d = n.lhs.diagonal().map(|x| 1. / x.max(1e-20).sqrt());
    for (i, mut col) in scaled.column_iter_mut().enumerate() {
        for (j, v) in col.iter_mut().enumerate() {
            *v *= d[i] * d[j]
        }
    }
    let e = scaled.symmetric_eigen();
    let top = e.eigenvalues.max();
    let rank = e.eigenvalues.iter().filter(|&&v| v > top * 1e-11).count();
    if rank < d.len() {
        return (rank, None, None);
    }
    let inv = Matrix::from_diagonal(&e.eigenvalues.map(|x| x.recip()));
    let u = Matrix::from_diagonal(&d) * e.eigenvectors;
    (
        rank,
        Some((top / e.eigenvalues.min()).sqrt()),
        Some(&u * inv * u.transpose()),
    )
}
pub(crate) fn clean(m: &Model) -> Model {
    let mut s = State::new(m.clone(), None);
    let q = m
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| a.is_q().then_some(i))
        .collect::<Vec<_>>();
    if !q.is_empty() {
        edit_atoms::remove(&mut s, &q)
    }
    s.model
}
/// Count columns and restraints for a new parameter set. Use the same
/// special-position, riding-atom and free-variable rules as the next fit.
pub(crate) fn parameter_counts(m: &Model, d: &Data) -> Result<(usize, Option<usize>)> {
    let mut work = clean(m);
    let mut options = json!({"same_phase":true});
    if work.tsc.is_some()
        && let Some(mode) = work.metadata.get("studio.tsc_hydrogens")
    {
        options["hydrogens"] = json!(mode);
    }
    let obs = Observations::new(&work, d, &options)?;
    let mut point = Point::new(&work, obs.fractions);
    if work.cards.iter().any(|l| crate::io::scoped::scoped(l)) {
        work.cards = crate::io::scoped::cards(&work)?;
    }
    let vars = Vars::new(&work, &mut point, &options, &mut vec![])?;
    let n = Restraints::new(&work, true, &mut vec![])
        .ok()
        .map(|r| r.eval(&point).len());
    Ok((vars.names.len(), n))
}

pub fn refine(
    m: &Model,
    d: &Data,
    options: &Value,
    fab: Option<&str>,
    cancel: &AtomicBool,
    log: Option<&mut File>,
) -> Result<Fit> {
    refine_tracked(m, d, options, fab, cancel, log, None)
}
fn refine_tracked(
    m: &Model,
    d: &Data,
    options: &Value,
    fab: Option<&str>,
    cancel: &AtomicBool,
    mut log: Option<&mut File>,
    mut progress: Option<File>,
) -> Result<Fit> {
    use crate::quality::progress::record;
    let defaults;
    let options = if m.tsc.is_some()
        && options.get("hydrogens").is_none()
        && let Some(mode) = m.metadata.get("studio.tsc_hydrogens")
    {
        let mut o = options.clone();
        o["hydrogens"] = json!(mode);
        defaults = o;
        &defaults
    } else {
        options
    };
    let mut notes = vec![];
    let model = clean(m);
    let obs = Observations::new(&model, d, options)?;
    let mut point = Point::new(&model, obs.fractions.clone());
    let expanded;
    let work = if options["controls"] != false
        && model.cards.iter().any(|l| crate::io::scoped::scoped(l))
    {
        let mut copy = model.clone();
        copy.cards = crate::io::scoped::cards(&model)?;
        expanded = copy;
        &expanded
    } else {
        &model
    };
    let vars = Vars::new(work, &mut point, options, &mut notes)?;
    let restraints = Restraints::new(work, options["controls"] != false, &mut notes)?;
    let kernel = Kernel::new(&model, fab)?;
    let weights = if let Some(w) = options.get("wght") {
        Scheme::from_slice(&serde_json::from_value::<Vec<f64>>(w.clone())?)?
    } else {
        Scheme::active(&model)?
    };
    let initial_restraints = restraints.eval(&point);
    let mut problem = Problem {
        vars,
        obs,
        restraints,
        kernel,
        weights,
        cancel,
    };
    let n = problem.vars.names.len();
    let rows = problem.obs.data.len();
    let cycles = options["cycles"].as_u64().unwrap_or(12).min(500) as usize;
    let tolerance = options["tolerance"]
        .as_f64()
        .unwrap_or(1e-8)
        .clamp(1e-15, 1e-2);
    let positive = options["positive_adp"] == true;
    let restraints = problem.restraints.eval(&point).len();
    ensure!(
        cycles == 0 || rows + restraints > n,
        "观测与限制合计 {}，精修参数 {n}。请固定部分变量",
        rows + restraints
    );
    if positive {
        ensure!(point.viable(true), "输入模型存在非正定张量或无效占位")
    }
    point.k = problem.scale(&point)?;
    let mut history = vec![];
    let mut lambda = 1e-4;
    let mut success = false;
    let mut termination = "maximum_cycles";
    let mut steps = Vec::with_capacity(cycles);
    let mut final_change = None;
    let mut report = String::from(
        "Ariadne Studio / Rust F-squared refinement\ncycle   diffraction  restraints  max_step  scale    damping\n",
    );
    let mut normal = problem.normal(&point)?;
    let start = normal.objective;
    let evaluate_row = |normal: &Normal| {
        json!({"r1_all":normal.ratios[0],"wr2":normal.ratios[1],
        "r1_gt":normal.ratios[2],"chi_squared":normal.objective-normal.penalty,"restraint_sum":normal.penalty})
    };
    let initial = evaluate_row(&normal);
    record(&mut progress, &initial, 0, rows, n, "initial");
    let mut scan = None;
    if cycles > 0 && options["scan_rotors"] == true && !problem.vars.rotors.is_empty() {
        let mut best = normal.objective;
        for group in &problem.vars.rotors {
            if let Some(j) = group.angle {
                let mut winner = point.clone();
                for k in 1..6 {
                    let mut step = Vector::zeros(n);
                    step[j] = group.period() * k as f64 / 6.;
                    let trial = point.step(&problem.vars, &step, 1.);
                    let y = problem.objective(&trial, &normal.weights)?;
                    if y < best {
                        best = y;
                        winner = trial
                    }
                }
                point = winner;
            }
        }
        problem.vars.update_jacobian(&point);
        normal = problem.normal(&point)?;
        if best < start {
            let values = evaluate_row(&normal);
            record(&mut progress, &values, 0, rows, n, "scan");
            scan = Some(values);
        }
    }
    for cycle in 0..cycles {
        problem.check()?;
        let prev = normal.objective;
        if prev < 1e-20 {
            success = true;
            termination = "zero_residual";
            break;
        }
        let mut update = None;
        for _trial in 0..10 {
            let mut lhs = normal.lhs.clone();
            for i in 0..n {
                lhs[(i, i)] += lambda * normal.lhs[(i, i)].max(1e-6)
            }
            let Some(chol) = lhs.cholesky() else {
                lambda *= 10.;
                continue;
            };
            let dy = chol.solve(&normal.rhs);
            let mut scale = dy
                .iter()
                .zip(&problem.vars.limits)
                .fold(1.0_f64, |s, (&delta, &max)| s.min(max / delta.abs()));
            for _ in 0..10 {
                let mut yp = point.step(&problem.vars, &dy, scale);
                if !yp.viable(positive) {
                    scale *= 0.5;
                    continue;
                }
                if problem.vars.swat.is_some() {
                    yp.swat[1] = yp.swat[1].max(1e-4)
                }
                if yp.exti < 0. && problem.vars.exti.is_some() {
                    yp.exti = 0.
                }
                let next = problem.objective(&yp, &normal.weights)?;
                if next <= prev * (1. + 1e-13) {
                    let step = &dy * scale;
                    let predicted = step.dot(&(2. * &normal.rhs - &normal.lhs * &step));
                    let ratio = (prev - next) / predicted.max(1e-20);
                    update = Some((yp, step, next, ratio));
                    break;
                }
                scale *= 0.5;
            }
            if update.is_some() {
                break;
            }
            lambda *= 10.;
        }
        let Some((yp, step, next, ratio)) = update else {
            termination = "step_rejected";
            break;
        };
        let relative = (prev - next).abs() / prev.max(1e-20);
        point = yp;
        problem.vars.update_jacobian(&point);
        let new = problem.normal(&point)?;
        let max_weight_change = normal
            .weights
            .iter()
            .zip(&new.weights)
            .fold(0.0_f64, |v, (a, b)| v.max((b / a - 1.).abs()));
        final_change = Some(max_weight_change);
        let step_norm = step.amax();
        steps.push(step);
        let entry = json!({"cycle":cycle+1,"r1_all":new.ratios[0],"wr2":new.ratios[1],"r1_gt":new.ratios[2],"chi_squared":new.objective-new.penalty,"restraint_sum":new.penalty,"scale":point.k,"max_shift":step_norm,"frozen_objective_decrease":prev-next,"relative_change":relative,"max_weight_change":max_weight_change,"damping":lambda});
        let line = format!(
            "{:>4} {:15.6} {:11.6} {:11.4e} {:10.7} {:10.2e}",
            cycle + 1,
            new.objective - new.penalty,
            new.penalty,
            step_norm,
            point.k,
            lambda
        );
        writeln!(report, "{line}")?;
        if let Some(f) = log.as_deref_mut() {
            writeln!(f, "{line}")?;
            f.flush()?
        }
        record(&mut progress, &entry, cycle + 1, rows, n, "step");
        history.push(entry);
        normal = new;
        if (relative < tolerance || step_norm < 1e-9) && max_weight_change < 1e-3 {
            termination = "converged";
            success = true;
            break;
        }
        lambda = if ratio > 0.75 {
            (lambda / 3.).max(1e-10)
        } else if ratio < 0.25 {
            (lambda * 4.).min(1e8)
        } else {
            lambda
        };
    }
    problem.check()?;
    if cycles == 0 {
        termination = "evaluation"
    }
    let (rank, condition, mut covariance) = invert(&normal);
    if rank < n {
        notes.push(format!("法方程秩为 {rank}/{n}，请检查占位、位移与约束"))
    }
    if !success && cycles > 0 {
        notes.push(format!(
            "精修终止于 {termination}，建议检查最后一轮参数移动量"
        ))
    }
    let y = problem.predict(&point)?;
    let mut sum = [0.; 9];
    let mut n_gt = 0;
    let mut intensities = String::from("h,k,l,I_observed,sigma,I_calc,weight,weighted_residual\n");
    let mut outliers = vec![];
    for ((r, &ic), &wt) in problem.obs.data.iter().zip(&y).zip(&normal.weights) {
        let obs = r.row.i;
        let sigma = r.row.sig;
        let fo = obs.max(0.).sqrt();
        let diff = (fo - ic.sqrt()).abs();
        let v = (obs - ic) * wt.sqrt();
        let [h, k, l] = r.row.h;
        writeln!(intensities, "{h},{k},{l},{obs},{sigma},{ic},{wt},{v}")?;
        sum[0] += diff;
        sum[1] += fo;
        sum[2] += v * v;
        sum[3] += wt * obs * obs;
        if obs > 2. * sigma {
            sum[4] += diff;
            sum[5] += fo;
            sum[7] += v * v;
            sum[8] += wt * obs * obs;
            n_gt += 1
        }
        sum[6] += ((obs - ic) / sigma).powi(2);
        outliers.push((v, r.row.h, obs, ic, sigma))
    }
    let r1 = (sum[5] > 0.).then(|| sum[4] / sum[5]);
    let wr2 = (sum[2] / sum[3].max(1e-22)).sqrt();
    let r_all = sum[0] / sum[1].max(1e-22);
    let gof = (rows > rank).then(|| (sum[2] / (rows - rank) as f64).sqrt());
    if options["covariance"] == "gof"
        && let (Some(g), Some(c)) = (gof, &mut covariance)
    {
        *c *= g * g
    }
    // Compare every accepted step to the same final standard uncertainties.
    // Only the n-column step vectors are retained until the final inversion.
    let mut max_shift = None;
    let mut mean_shift = None;
    if let Some(c) = covariance.as_ref().filter(|_| rank == n) {
        let su = c.diagonal().map(f64::sqrt);
        for (row, step) in history.iter_mut().zip(&steps) {
            let mut peak = None;
            let mut sum = 0.;
            let mut count = 0;
            for (i, (&x, &s)) in step.iter().zip(su.iter()).enumerate() {
                if s <= 0. || !s.is_finite() {
                    continue;
                }
                let raw = x.abs() / s;
                sum += raw;
                count += 1;
                if peak.is_none_or(|(_, y)| raw >= y) {
                    peak = Some((i, raw))
                }
            }
            if let Some((i, ratio)) = peak {
                max_shift = peak;
                mean_shift = Some(sum / count as f64);
                row["shift"] = json!(ratio);
                row["mean_shift"] = json!(mean_shift);
                row["shift_parameter"] = json!(problem.vars.names[i]);
            }
        }
    }
    let shift = max_shift.map(|(_, x)| x);
    let shift_parameter = max_shift.map(|(i, _)| problem.vars.names[i].clone());
    let wr2_gt = (sum[8] > 0.).then(|| (sum[7] / sum[8]).sqrt());
    let mut out = model.clone();
    let esds = point.update(&mut out, &problem.vars, covariance.as_ref())?;
    if options.get("wght").is_some() {
        weighting::use_scheme(&mut out, weights)
    }
    let proposed = weighting::estimate(
        problem.obs.data.iter().zip(&y).map(|(r, &ic)| (r.row, ic)),
        rank,
    );
    weighting::store(&mut out, proposed);
    if let Some(q) = proposed {
        writeln!(
            report,
            "Proposed {} (binned residual variance fit)",
            q.card()
        )?
    }
    outliers.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    let outliers = outliers
        .into_iter()
        .take(100)
        .map(|(v, h, obs, ic, s)| json!({"hkl":h,"I":obs,"sigma":s,"Ic":ic,"z":v}))
        .collect::<Vec<_>>();
    out.metrics = Metrics {
        r1,
        mean_shift,
        wr2_gt,
        shift_parameter,
        dof: Some(rows as i64 - rank as i64),
        observed: Some(n_gt),
        restraints: Some(restraints),
        r1_all: Some(r_all),
        wr2: Some(wr2),
        gof,
        shift,
        reflections: Some(rows),
        parameters: Some(n),
        ..Default::default()
    };
    if let Some(laws) = options["twin_laws"].as_array().filter(|a| !a.is_empty()) {
        out.cards.retain(|c| crate::io::shelx::key(c) != "TWIN");
        let law = problem.obs.laws[1];
        let mut power = law;
        let same = problem.obs.laws[1..].iter().all(|q| {
            let ok = (q - power).norm() < 1e-6;
            power *= law;
            ok
        });
        if same {
            let matrix = law
                .transpose()
                .as_slice()
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(" ");
            out.cards.push(format!("TWIN {matrix} {}", laws.len() + 1));
        } else {
            notes.push("孪晶矩阵无法用单个 TWIN 指令表示，原始矩阵保存在任务选项中".into())
        }
    }
    writeln!(
        report,
        "R1(I > 2 sigma) = {r1:?}    wR2 = {wr2:.7}   S = {gof:?}"
    )?;
    writeln!(
        report,
        "observations {rows}    rank {rank}/{n}    {termination}"
    )?;
    let mut corr = vec![];
    if let Some(c) = &covariance {
        for i in 0..n {
            for j in 0..i {
                let value = c[(i, j)] / (c[(i, i)] * c[(j, j)]).sqrt();
                if value.abs() > 0.7 {
                    corr.push((i, j, value))
                }
            }
        }
    }
    corr.sort_by(|a, b| b.2.abs().total_cmp(&a.2.abs()));
    corr.truncate(200);
    let domains = &problem.vars.domains;
    let mut d_status = vec![];
    let mut d_est = vec![];
    let mut d_su = vec![];
    for (i, &fraction) in point.fractions.iter().enumerate() {
        let terms = domains
            .iter()
            .filter(|(_, j)| i == 0 || *j == i)
            .map(|q| q.0)
            .collect::<Vec<_>>();
        let status = if terms.is_empty() {
            "fixed"
        } else if rank < n || covariance.is_none() {
            "unidentifiable"
        } else if fraction < 1e-7 || fraction > 1. - 1e-7 {
            "boundary"
        } else {
            "estimable"
        };
        let su = if status == "estimable" {
            covariance.as_ref().map(|c| {
                // The reference fraction is 1 - sum of every added fraction.
                terms
                    .iter()
                    .map(|&j| terms.iter().map(|&k| c[(j, k)]).sum::<f64>())
                    .sum::<f64>()
                    .max(0.)
                    .sqrt()
            })
        } else {
            None
        };
        d_status.push(status);
        d_est.push((status != "unidentifiable").then_some(fraction));
        d_su.push(su)
    }
    let mut detail = json!({
        "domain_fraction_status":d_status,"domain_fraction_estimates":d_est,"domain_fraction_standard_uncertainties":d_su,
        "status":termination,"success":success,"scale":point.k,"parameter_names":problem.vars.names,
        "independent_su":covariance.as_ref().map(|c|c.diagonal().map(f64::sqrt).as_slice().to_vec()),
        "last_parameter_step":steps.last().map(|v|v.as_slice()),
        "standard_uncertainties":esds,"correlations":corr,"domain_fractions":point.fractions,"history":history,
        "initial":initial,"metrics":{"n_work":rows,"n_gt":n_gt,"n_parameters":n,"n_restraints":restraints,"identifiable":rank==n,"jacobian_rank":rank,
         "scaled_jacobian_condition":condition,"covariance_scaling":if options["covariance"]=="gof"{"gof"}else{"absolute"},"chi_squared":sum[2],"sigma_rmse":(sum[6]/rows as f64).sqrt(),
         "restraint_sum":normal.penalty,"initial_objective":start,"final_objective":normal.objective,
         "final_weight_relative_change":final_change,"R1_all":r_all,"r1_all":r_all,"r1_gt":r1,"wr2":wr2,"wr2_gt":wr2_gt,"gof":gof,"max_shift_over_su":shift,"mean_shift_over_su":mean_shift,"max_shift_parameter":out.metrics.shift_parameter,
         "diffraction_derivatives":"analytic","weighting":weights,"proposed_weighting":proposed},
        "outliers":outliers
    });
    if let Some(v) = scan {
        detail["rotor_scan"] = v
    }
    if !initial_restraints.is_empty() {
        detail["shelx_restraints"] = problem
            .restraints
            .report(&initial_restraints, &problem.restraints.eval(&point))?;
    }
    if let Some(tab) = &m.tsc {
        let mode = options["hydrogens"].as_str().unwrap_or("riding");
        out.metadata
            .insert("studio.tsc_hydrogens".into(), mode.to_string());
        if out.atoms.iter().any(Atom::is_h) {
            let treatment = match mode {
                "free"
                    if out
                        .atoms
                        .iter()
                        .filter(|a| a.is_h())
                        .all(|a| a.afix == 0 && !a.fixed[..3].iter().any(|x| *x)) =>
                {
                    "refall"
                }
                "fixed" => "noref",
                _ => "mixed",
            };
            out.metadata
                .insert("refine_ls_hydrogen_treatment".into(), treatment.into());
        }
        detail["scattering_table"] = tab.describe();
        writeln!(
            report,
            "Tabulated form factors, {} columns and {} indices, {}",
            tab.labels.len(),
            tab.count(),
            tab.name
        )?;
    }
    Ok(Fit {
        model: out,
        detail,
        notes,
        report,
        intensities,
    })
}

pub fn run(
    out: &mut Outcome,
    m: &Model,
    data: &Data,
    o: &Value,
    fab: Option<&str>,
    dir: &Path,
    cancel: &AtomicBool,
) -> Result<()> {
    if out.action == "joint-refine" && data.format != 5 {
        bail!("联合精修需要 HKLF 5 输入")
    }
    let mut log = File::create(dir.join("run.log"))?;
    let progress = File::create(dir.join(crate::quality::progress::FILE)).ok();
    let fit = refine_tracked(m, data, o, fab, cancel, Some(&mut log), progress)
        .context("Rust 全矩阵精修")?;
    std::fs::write(dir.join("refinement.lst"), &fit.report)?;
    std::fs::write(dir.join("intensities.csv"), &fit.intensities)?;
    std::fs::write(dir.join("response.json"), serde_json::to_vec(&fit.detail)?)?;
    out.model = Some(fit.model);
    out.notes = fit.notes;
    out.details = fit.detail;
    Ok(())
}
