//! Disorder models for ab initio solution. Work on independent copies of the
//! same model. Compare their intensities after optimizing all free variables.
use super::{ls::Fit, solve::intensity_fit};
use crate::{adp::eigensystem, crystal::*, reflections::Data};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::BTreeSet,
    sync::atomic::{AtomicBool, Ordering},
};

/// Identify the connected part of the skeleton which may be related to a
/// second orientation by an involution fixing the special sites in the ASU.
fn domain(m: &Model) -> Option<(BTreeSet<usize>, Op)> {
    let mut group = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.occ == 0.5 && a.part == 0 && a.el == "C")
        .map(|(i, _)| i)
        .collect::<BTreeSet<_>>();
    if group.len() < 2 {
        return None;
    }
    loop {
        let n = group.len();
        for (i, a) in m.atoms.iter().enumerate() {
            if a.el != "C" || a.occ != 1. || a.part != 0 || group.contains(&i) {
                continue;
            }
            let (lam, _) = eigensystem(a.u_cart(&m.cell));
            if lam[0] < 0.075 || lam[0] < 2.5 * lam[1] {
                continue;
            }
            if group
                .iter()
                .any(|&j| (m.cell.a * (m.atoms[j].p - a.p)).norm() < 1.83)
            {
                group.insert(i);
            }
        }
        if group.len() == n {
            break;
        }
    }
    let mut op = None;
    for &i in &group {
        let p = m.atoms[i].p;
        if m.mult(p) == m.ops.len() {
            continue;
        }
        if m.mult(p) * 2 != m.ops.len() || m.atoms[i].occ != 1. {
            return None;
        }
        let mut sym = m
            .ops
            .iter()
            .find(|b| {
                (b.r - M::identity()).norm() > 1e-5
                    && (m.cell.a * (b.apply(p) - p).map(|t| t - t.round())).norm() < 0.002
            })?
            .clone();
        sym.t -= (sym.apply(p) - p).map(f64::round);
        if let Some(ref known) = op {
            let x: &Op = known;
            if (x.r - sym.r).norm() > 1e-6 || (x.t - sym.t).norm() > 1e-6 {
                return None;
            }
        } else {
            op = Some(sym)
        }
    }
    Some((group, op?))
}

fn displaced(m: &Model, group: &BTreeSet<usize>) -> Result<Model> {
    let mut trial = m.clone();
    trial.xyz_cov = None;
    for &i in group {
        let a = &m.atoms[i];
        let (lambda, axes) = eigensystem(a.u_cart(&m.cell));
        let mut b = a.clone();
        b.occ = 0.5;
        b.sof = None;
        b.part = -1;
        b.aniso = None;
        b.aniso_su = None;
        b.sigma = None;
        b.u = if a.occ == 1. { lambda[1] } else { a.u }.clamp(0.012, 0.065);
        if a.occ == 1. {
            // Uobs = Uthermal + d dᵀ, where d is half a separation.
            let d = m.cell.inv * axes[0] * (lambda[0] - lambda[1]).sqrt().clamp(0.12, 0.52);
            b.p -= d;
            ensure!(m.mult(b.p) == m.ops.len(), "位移与特殊位置的约束方向平行");
            if m.mult(a.p) == m.ops.len() {
                let mut other = b.clone();
                other.p += 2. * d;
                other.label = trial.new_label(&other.el);
                trial.atoms.push(other);
            }
        }
        trial.atoms[i] = b;
    }
    ensure!(trial.counts() == m.counts(), "无序模型未保持组成");
    trial.validate()?;
    Ok(trial)
}

/// A diffraction fit cannot choose which side of a twofold each half atom
/// belongs to. Select one conformer using its local bond lengths and valence.
/// Switch every site together to obtain the equivalent second solution.
fn orient(m: &mut Model, op: &Op, cancel: &AtomicBool) -> Result<Value> {
    let ids = m
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (a.part == -1).then_some(i))
        .collect::<Vec<_>>();
    let n = ids.len();
    ensure!((2..=18).contains(&n), "局部无序组大小不适合穷举");
    let pos = ids
        .iter()
        .map(|&i| {
            let p = m.atoms[i].p;
            [m.cell.a * p, m.cell.a * op.apply(p)]
        })
        .collect::<Vec<_>>();
    let static_pos = m
        .atoms
        .iter()
        .filter(|a| a.part == 0 && !a.is_h() && !a.is_q())
        .map(|a| m.cell.a * a.p)
        .collect::<Vec<_>>();
    let mut pairs = vec![];
    for i in 0..n {
        for j in 0..i {
            let d = [0, 1].map(|f| (pos[i][0] - pos[j][f]).norm());
            if d[0].min(d[1]) < 2.18 {
                pairs.push((i, j, d))
            }
        }
    }
    let mut best = f64::INFINITY;
    let mut pick = None;
    let mut degree = [0; 18];
    let mut directions = [[V::zeros(); 4]; 18];
    let fixed = pos
        .iter()
        .map(|p| {
            p.map(|x| {
                static_pos
                    .iter()
                    .map(|z| z - x)
                    .filter(|v| v.norm() < 1.78)
                    .collect::<Vec<_>>()
            })
        })
        .collect::<Vec<_>>();
    'pattern: for mask in 0..1usize << (n - 1) {
        if mask % 1024 == 0 {
            ensure!(!cancel.load(Ordering::Relaxed), "求解已取消")
        }
        let side = |i: usize| (mask >> i) & 1;
        degree.fill(0);
        let mut loss = 0.;
        for i in 0..n {
            for u in &fixed[i][side(i)] {
                if degree[i] >= 3 {
                    continue 'pattern;
                }
                directions[i][degree[i]] = u.normalize();
                degree[i] += 1;
            }
        }
        for &(i, j, dist) in &pairs {
            let d = dist[side(i) ^ side(j)];
            if d < 1.08 {
                continue 'pattern;
            }
            if d > 1.73 {
                loss += ((2.07 - d).max(0.) / 0.15).powi(2);
                continue;
            }
            if degree[i] >= 3 || degree[j] >= 3 {
                continue 'pattern;
            }
            let v = (pos[i][side(i)] - pos[j][side(j)]) / d;
            directions[i][degree[i]] = -v;
            directions[j][degree[j]] = v;
            degree[i] += 1;
            degree[j] += 1;
            let error = (d - 1.405)
                .abs()
                .min((d - 1.20).abs() + 0.035)
                .min((d - 1.52).abs() + 0.04);
            loss += (error / 0.065).powi(2);
        }
        for i in 0..n {
            let cn = degree[i];
            if cn == 0 {
                continue 'pattern;
            }
            if cn == 1 {
                loss += 13.;
                continue;
            }
            let mut central = V::zeros();
            for (j, u) in directions[i][..cn].iter().enumerate() {
                for v in &directions[i][..j] {
                    let dot = u.dot(v);
                    let mut residual = (dot + 0.5).abs();
                    if cn == 2 {
                        residual = residual.min((dot + 1.).abs())
                    }
                    loss += (residual / 0.13).powi(2);
                }
                central += u;
            }
            if cn == 3 {
                loss += 8. * central.norm_squared()
            }
        }
        if loss < best {
            best = loss;
            pick = Some(mask)
        }
    }
    let mask = pick.context("无法分配具有合理键长的构象")?;
    ensure!(
        best < 4. * n as f64,
        "构象键长或键角异常，{n} 个位点，评分 {best:.2}"
    );
    for (k, &i) in ids.iter().enumerate() {
        if (mask >> k) & 1 != 0 {
            let a = &mut m.atoms[i];
            a.p = op.apply(a.p);
            a.sigma = None;
        }
    }
    m.xyz_cov = None;
    Ok(
        json!({"symmetry":op.xyz(),"orientation_cost":best,"part":-1,"occupancy":0.5,"labels":ids.iter().map(|&i|m.atoms[i].key()).collect::<Vec<_>>()}),
    )
}

pub(super) fn symmetric(
    m: &Model,
    d: &Data,
    o: &Value,
    cancel: &AtomicBool,
) -> Result<Option<(Fit, Value)>> {
    let Some((group, op)) = domain(m) else {
        return Ok(None);
    };
    let trial = displaced(m, &group)?;
    let mut f = intensity_fit(&trial, d, o, 18, cancel)?;
    ensure!(
        f.detail["metrics"]["identifiable"] == true,
        "半占位精修法方程降秩"
    );

    let mut info = orient(&mut f.model, &op, cancel)?;
    let fit = intensity_fit(&f.model, d, o, 8, cancel)?;
    ensure!(
        fit.detail["metrics"]["identifiable"] == true,
        "构象精修法方程降秩"
    );
    let check = comparison(m, &fit.model, d)?;
    let delta = check["delta_bic"].as_f64().unwrap_or(f64::INFINITY);
    ensure!(
        delta < -6.,
        "拆分未改善共同权重下的模型评分 ΔBIC = {delta:.1}（{} 个位点，精修 R1 {:.4}）",
        group.len(),
        fit.model.metrics.r1.unwrap_or_default()
    );
    info["comparison"] = check;
    info["initial"] = json!(m.metrics);
    info["fit"] = json!(fit.model.metrics);
    Ok(Some((fit, info)))
}

/// Common weights avoid giving either model credit for reducing the weight
/// of poorly fitted reflections. Use a BIC difference with profiled variance.
fn comparison(m: &Model, test: &Model, d: &Data) -> Result<Value> {
    let a = crate::scattering::Scatter::new(m)?;
    let b = crate::scattering::Scatter::new(test)?;
    let w = crate::weighting::Scheme::active(m)?;
    let rows = crate::reflections::merge(m, &d.usable(m), false);
    let (mut old, mut new, mut n) = (0., 0., 0usize);
    for r in &rows.rows {
        if m.is_absent(r.h) {
            continue;
        }
        let p = a.fc(r.h).norm_sqr() * m.fvar[0].powi(2);
        let q = b.fc(r.h).norm_sqr() * test.fvar[0].powi(2);
        let wt = w.weight(&m.cell, r, (p + q) * 0.5);
        old += wt * (r.i - p).powi(2);
        new += wt * (r.i - q).powi(2);
        n += 1;
    }
    let k = test.metrics.parameters.context("待比较模型缺少参数数")? as f64
        - m.metrics.parameters.context("缺少对照模型参数数")? as f64;
    ensure!(n > 0 && old > 0. && new > 0., "残差不足以比较模型");
    let delta = n as f64 * (new / old).ln() + k * (n as f64).ln();
    Ok(json!({"n":n,"delta_k":k,"delta_bic":delta,"base":old,"trial":new}))
}

/// Revisit a broad maximum assigned one full atom if an independent residual
/// maximum can account for half of its scattering. The refined trial must
/// explain the observations better without changing the chemical contents.
pub(super) fn redistribute(
    m: &Model,
    d: &Data,
    o: &Value,
    cancel: &AtomicBool,
) -> Result<Option<(Fit, Value)>> {
    if m.atoms.iter().filter(|a| a.occ == 0.5).count() < 2
        || m.atoms.len() > 50
        || m.metrics.r1.unwrap_or_default() < 0.18
    {
        return Ok(None);
    }
    let g = crate::density::fourier(m, d, "difference", 0.18)?;
    let mut donors = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.occ == 1. && m.mult(a.p) == m.ops.len() && a.u > 0.042 && a.el == "C")
        .collect::<Vec<_>>();
    donors.sort_by(|(_, a), (_, b)| b.u.total_cmp(&a.u));
    let mut trials = vec![];
    for q in g.peaks.iter().filter(|q| q.value >= 3. * g.sigma).take(8) {
        let orbit = m.orbit(q.p);
        if orbit.len() != m.ops.len() {
            continue;
        }
        let Some((j, delta, dist)) = m
            .atoms
            .iter()
            .enumerate()
            .flat_map(|(i, a)| {
                orbit.iter().map(move |(_, p)| {
                    let (_, v, d) = m.cell.closest(*p - a.p);
                    (i, v, d)
                })
            })
            .min_by(|a, b| a.2.total_cmp(&b.2))
        else {
            continue;
        };
        let parent = &m.atoms[j];
        if dist < 0.18 || dist < 0.85 && (parent.occ != 0.5 || parent.el != "C") {
            continue;
        }
        for &(i, a) in donors.iter().take(4) {
            ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
            let mut trial = m.clone();
            let p = parent.p + m.cell.inv * delta;
            let mut b = Atom::new(&m.new_label(&a.el), &a.el, p);
            b.occ = 0.5;
            trial.atoms[i].u = 0.038;
            trial.atoms[i].occ = 0.5;
            if dist < 0.74 {
                trial.atoms[j].p -= m.cell.inv * delta * ((0.65 - dist) / dist).clamp(0.25, 1.35);
            }
            trial.atoms.push(b);
            let rank = crate::scattering::eval(&trial, d, true)?.wr2;
            trials.push((
                rank,
                trial,
                json!({"from":a.key(),"Q":p,"sigma":q.value/g.sigma}),
            ));
        }
    }
    trials.sort_by(|a, b| a.0.total_cmp(&b.0));
    let mut best = None;
    let mut low = -10.;
    for (_, trial, mut info) in trials.into_iter().take(4) {
        if let Ok(f) = intensity_fit(&trial, d, o, 10, cancel) {
            if f.detail["metrics"]["identifiable"] != true || f.model.metrics.wr2 >= m.metrics.wr2 {
                continue;
            }
            let check = comparison(m, &f.model, d)?;
            let delta = check["delta_bic"].as_f64().unwrap_or(f64::INFINITY);
            if delta < low {
                low = delta;
                info["comparison"] = check;
                best = Some((f, info))
            }
        }
    }
    Ok(best)
}

/// Two bonded methylene sites with correlated, transverse excess displacement
/// are candidates for a coupled alternate conformation.
fn pairs(m: &Model) -> Vec<(usize, usize)> {
    let bonds = crate::geometry::direct_bonds(m);
    let mut degree = vec![0; m.atoms.len()];
    for &(i, j) in &bonds {
        if !m.atoms[i].is_h() && !m.atoms[j].is_h() {
            degree[i] += 1;
            degree[j] += 1
        }
    }
    let mut list = vec![];
    for (i, j) in bonds {
        let sites = [i, j].map(|k| &m.atoms[k]);
        if degree[i] != 2
            || degree[j] != 2
            || !sites.iter().all(|a| {
                a.el == "C"
                    && a.aniso.is_some()
                    && a.occ == 1.
                    && a.part == 0
                    && m.mult(a.p) == m.ops.len()
            })
        {
            continue;
        }
        let bond = m.cell.a * (sites[1].p - sites[0].p);
        if !(1.41..1.64).contains(&bond.norm()) {
            continue;
        }
        let eig = sites.map(|a| eigensystem(a.u_cart(&m.cell)));
        if eig.iter().any(|(lam, v)| {
            lam[2] <= 0.
                || lam[0] / lam[2] < 2.1
                || lam[0] - lam[1] < 0.012
                || v[0].dot(&bond.normalize()).abs() > 0.75
        }) {
            continue;
        }
        let parallel = eig[0].1[0].dot(&eig[1].1[0]).abs();
        if parallel < 0.72 {
            continue;
        }
        list.push((parallel * (eig[0].0[0] + eig[1].0[0]), i, j))
    }
    list.sort_by(|a, b| b.0.total_cmp(&a.0));
    list.iter().map(|&(_, i, j)| (i, j)).collect()
}

fn paired_model(m: &Model, sites: [usize; 2], pattern: usize) -> Result<Model> {
    use crate::edit::{self, State};
    let mut t = State::new(m.clone(), None);
    let pop = 0.85;
    t.model.fvar.push(pop);
    let code = t.model.fvar.len() as f64 * 10. + 1.;
    let mut labels = vec![];
    let mut remove = vec![];
    for (k, i) in sites.into_iter().enumerate() {
        let a = &m.atoms[i];
        let (lambda, axes) = eigensystem(a.u_cart(&m.cell));
        let excess = lambda[0] - lambda[1];
        let sep = (excess / (pop * (1. - pop))).sqrt().clamp(0.42, 0.86);
        let sign = if (pattern >> k) & 1 == 1 { 1. } else { -1. };
        let shift = m.cell.inv * axes[0] * (sign * sep);
        let mut major = a.clone();
        let thermal = a.u_cart(&m.cell) - excess * (axes[0] * axes[0].transpose());
        major.u = thermal.trace() / 3.;
        major.aniso = Some(m.cell.cif_u(thermal));
        major.label = format!("{}A", a.label);
        major.part = 1;
        major.sof = Some(code);
        major.occ = pop;
        major.p = a.p - (1. - pop) * shift;
        let mut minor = major.clone();
        minor.label = format!("{}B", a.label);
        minor.part = 2;
        minor.sof = Some(-code);
        minor.occ = 1. - pop;
        minor.p = a.p + pop * shift;
        t.model
            .cards
            .push(format!("EADP {} {}", major.key(), minor.key()));
        labels.extend([major.key(), minor.key()]);
        t.model.atoms[i] = major;
        t.model.atoms.push(minor);
        for (j, h) in m
            .atoms
            .iter()
            .enumerate()
            .skip(i + 1)
            .take_while(|(_, a)| a.is_h())
        {
            ensure!(h.afix == 23, "候选碳上需要 CH₂ 骑乘组");
            remove.push(j)
        }
    }
    t.model.xyz_cov = None;
    if !remove.is_empty() {
        ensure!(remove.len() == 4, "候选构象的氢数不匹配");
        edit::edit_atoms::remove(&mut t, &remove);
        let mut args = vec!["23", "-geometry"];
        args.extend(labels.iter().map(String::as_str));
        edit::hydrogen::run(&mut t, "hadd", &args)?;
        t.model.unit = m.unit.clone();
        t.model.sfac = m.sfac.clone();
    }
    let counts = t.model.counts();
    ensure!(
        m.counts()
            .iter()
            .all(|(e, n)| (counts.get(e).copied().unwrap_or_default() - n).abs() < 1e-5),
        "两组构象的组成发生改变"
    );
    t.model.validate()?;
    Ok(t.model)
}

pub(super) fn paired(
    m: &Model,
    d: &Data,
    o: &Value,
    cancel: &AtomicBool,
) -> Result<Option<(Fit, Value)>> {
    if m.atoms.len() > 110 || m.atoms.iter().any(|a| a.part != 0 || a.occ != 1.) {
        return Ok(None);
    }
    let mut best = None;
    let mut low = -10.;
    let pairs = pairs(m);
    if pairs.is_empty() {
        return Ok(None);
    }
    let Ok(g) = evidence_map(m, d) else {
        return Ok(None);
    };
    for (i, j) in pairs.into_iter().take(3) {
        let (Some(a), Some(b)) = (along(m, i, &g), along(m, j, &g)) else {
            continue;
        };
        if a.rank == b.rank || a.sigma.min(b.sigma) < 3.5 || a.sigma.max(b.sigma) < 5. {
            continue;
        }
        let pattern = usize::from(a.cosine > 0.) + 2 * usize::from(b.cosine > 0.);
        {
            ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
            let Ok(trial) = paired_model(m, [i, j], pattern) else {
                continue;
            };
            let Ok(fit) = intensity_fit(&trial, d, o, 16, cancel) else {
                continue;
            };
            if fit.detail["metrics"]["identifiable"] != true
                || fit.model.metrics.wr2 >= m.metrics.wr2
            {
                continue;
            }
            let heavy = fit
                .model
                .atoms
                .iter()
                .filter(|a| a.part != 0 && !a.is_h())
                .collect::<Vec<_>>();
            if heavy.len() != 4 {
                continue;
            }
            let pop = fit.model.fvar.last().copied().unwrap();
            let su = heavy[0].occ_su.unwrap_or(f64::INFINITY);
            if !(0.49..0.97).contains(&pop) || (1. - pop) < 3. * su {
                continue;
            }
            let distances = [0, 1].map(|k| (m.cell.a * (heavy[k + 2].p - heavy[k].p)).norm());
            if !distances.iter().all(|v| (0.28..=1.3).contains(v)) {
                continue;
            }
            let lengths = [0, 2].map(|k| (m.cell.a * (heavy[k + 1].p - heavy[k].p)).norm());
            if !lengths.iter().all(|v| (1.30..=1.76).contains(v)) {
                continue;
            }
            let check = comparison(m, &fit.model, d)?;
            let delta = check["delta_bic"].as_f64().unwrap_or(f64::INFINITY);
            if delta < low {
                low = delta;
                let info = json!({"labels":heavy.iter().map(|a|a.key()).collect::<Vec<_>>(),"parts":[1,2],
                    "separations_A":distances,"bonds_A":lengths,"occupancy":pop,"evidence":[a,b],"su":su,"comparison":check,
                    "initial":m.metrics,"fit":fit.model.metrics});
                best = Some((fit, info));
            }
        }
    }
    Ok(best)
}

/// Locate a distinct positive residual along the long principal axis.
/// Use the closest symmetry equivalent before comparing directions.
#[derive(Clone, Copy, serde::Serialize)]
struct Evidence {
    sigma: f64,
    distance: f64,
    cosine: f64,
    peak: V,
    rank: usize,
}
fn along(m: &Model, i: usize, g: &crate::density::Grid) -> Option<Evidence> {
    let a = &m.atoms[i];
    let p = a.p;
    let (_, axes) = eigensystem(a.u_cart(&m.cell));
    let mut result = None;
    for q in g.peaks.iter().filter(|q| q.value > 0.) {
        let (_, dx, d) = m
            .ops
            .iter()
            .map(|op| m.cell.closest(op.apply(q.p) - p))
            .min_by(|x, y| x.2.total_cmp(&y.2))?;
        if !(0.36..=1.16).contains(&d) {
            continue;
        }
        let cosine = dx.dot(&axes[0]) / d;
        if cosine.abs() < 0.84 {
            continue;
        }
        let peak = p + m.cell.inv * dx;
        if m.atoms.iter().filter(|x| !x.is_q()).any(|x| {
            m.ops
                .iter()
                .any(|h| m.cell.closest(h.apply(x.p) - peak).2 < 0.27)
        }) {
            continue;
        }
        result = Some(Evidence {
            sigma: (q.value - g.mean) / g.sigma,
            distance: d,
            cosine,
            peak,
            rank: q.rank,
        });
        break;
    }
    result
}
fn evidence_map(m: &Model, d: &Data) -> Result<crate::density::Grid> {
    ensure!(
        !m.cards.iter().any(|q| matches!(
            crate::io::shelx::key(q).as_str(),
            "TWIN" | "ABIN" | "SWAT" | "EXTI"
        )),
        "无序检查需要单畴、未加校正项的模型"
    );
    let mut grid = crate::density::fourier(m, d, "difference", 0.16)?;
    if m.atoms.len() > 24 {
        grid.peaks = grid.extrema(m, m.atoms.len().clamp(24, 160), 0.48)
    }
    Ok(grid)
}
pub fn survey(m: &Model, d: Option<&Data>, sel: &[usize]) -> Result<Value> {
    ensure!(!m.atoms.is_empty(), "请先载入结构模型");
    let (grid, note) = match d.map(|d| evidence_map(m, d)) {
        Some(Ok(g)) => (Some(g), None),
        Some(Err(e)) => (None, Some(e.to_string())),
        None => (None, Some("载入衍射数据可对照差值峰".into())),
    };
    let mut rows = vec![];
    let candidates = pairs(m);
    for (i, a) in m.atoms.iter().enumerate() {
        if !sel.is_empty() && !sel.contains(&i) || a.is_q() || a.is_h() {
            continue;
        }
        let (lam, _) = eigensystem(a.u_cart(&m.cell));
        let ratio = (lam[2] > 0.).then(|| (lam[0] / lam[2]).sqrt());
        let evidence = grid
            .as_ref()
            .filter(|_| a.aniso.is_some() && lam[2] > 0.)
            .and_then(|g| along(m, i, g));
        let partner = candidates
            .iter()
            .find(|(x, y)| *x == i || *y == i)
            .map(|(x, y)| m.atoms[if *x == i { *y } else { *x }].key());
        let state = if lam[2] <= 0. {
            "非正定"
        } else if a.part != 0 || a.occ < 0.99 {
            "已分组或部分占位"
        } else if evidence.is_some_and(|e| e.sigma >= 3.5) && ratio.is_some_and(|v| v >= 1.45) {
            "核对长轴峰"
        } else if ratio.is_some_and(|v| v >= 1.7) {
            "主轴差异较大"
        } else if a.aniso.is_none() {
            "各向同性"
        } else {
            "常规"
        };
        rows.push(json!({"atom":a.key(),"site":i,"part":a.part,"occ":a.occ,"ratio":ratio,"u_max":lam[0],"u_min":lam[2],
            "sigma":evidence.map(|e|e.sigma),"distance":evidence.map(|e|e.distance),"cosine":evidence.map(|e|e.cosine.abs()),
            "peak":evidence.map(|e|e.peak),"linked":partner,"finding":state}))
    }
    rows.sort_by(|a, b| {
        let score = |x: &Value| {
            if x["finding"] == "非正定" {
                1e4
            } else {
                x["sigma"].as_f64().unwrap_or(0.) + 0.3 * x["ratio"].as_f64().unwrap_or(0.)
            }
        };
        score(b).total_cmp(&score(a))
    });
    Ok(
        json!({"kind":"disorder","rows":rows,"note":note,"sigma":grid.as_ref().map(|g|g.sigma),"units":m.probe().units()}),
    )
}
