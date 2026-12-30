//! Coordinate symmetry search. Derive translations from equivalent sites;
//! fit the origin modulo lattice translations against the operation tables.
use crate::{
    crystal::*,
    geometry::{self, Replica},
    symmetry,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap, HashSet};

struct Index<'a> {
    m: &'a Model,
    cell: Vec<Replica>,
    bins: HashMap<H, Vec<usize>>,
    dim: H,
    pivot: usize,
    peers: Vec<usize>,
}
fn bin(d: H, x: V) -> H {
    std::array::from_fn(|i| ((x[i].rem_euclid(1.) * d[i] as f64).floor() as i32).rem_euclid(d[i]))
}
impl<'a> Index<'a> {
    fn new(m: &'a Model, tol: f64, hydrogen: bool) -> Result<Self> {
        let dim = std::array::from_fn(|i| {
            ((1. / m.cell.inv.row(i).norm() / tol / 2.2).floor() as i32).max(1)
        });
        let mut bins = HashMap::<H, Vec<usize>>::new();
        let mut types = BTreeMap::<String, Vec<usize>>::new();
        let mut cell = geometry::unit_sites(m);
        if !hydrogen {
            cell.retain(|q| !m.atoms[q.site].is_h())
        }
        for (i, q) in cell.iter().enumerate() {
            bins.entry(bin(dim, q.frac)).or_default().push(i);
            types.entry(m.atoms[q.site].el.clone()).or_default().push(i);
        }
        let peers = types
            .into_values()
            .min_by_key(|v| v.len())
            .context("没有可分析的位点")?;
        Ok(Self {
            m,
            cell,
            bins,
            dim,
            pivot: peers[0],
            peers,
        })
    }
    fn find(&self, id: usize, p: V, tol: f64, used: &[bool]) -> Option<(usize, V, f64)> {
        let h = bin(self.dim, p);
        let a = &self.m.atoms[self.cell[id].site];
        let mut best = None;
        let mut radius = tol;
        for x in -1..=1 {
            for y in -1..=1 {
                for z in -1..=1 {
                    let key =
                        std::array::from_fn(|j| (h[j] + [x, y, z][j]).rem_euclid(self.dim[j]));
                    if let Some(items) = self.bins.get(&key) {
                        for &index in items {
                            if used[index] {
                                continue;
                            }
                            let q = &self.cell[index];
                            let b = &self.m.atoms[q.site];
                            if a.el != b.el || (a.occ - b.occ).abs() > 0.075 {
                                continue;
                            }
                            let (_, dif, d) = self.m.cell.closest(q.frac - p);
                            if d <= radius {
                                radius = d;
                                best = Some((index, self.m.cell.inv * dif, d))
                            }
                        }
                    }
                }
            }
        }
        best
    }
    fn check(&self, op: &Op, tol: f64, fit: bool) -> Option<Match> {
        let mut op = op.clone();
        let mut rms = 0.;
        let mut worst: f64 = 0.;
        let mut moves = Vec::with_capacity(self.cell.len());
        let mut used = vec![false; self.cell.len()];
        for round in 0..=usize::from(fit) {
            let cutoff = if round == 0 && fit { 2. * tol } else { tol };
            let mut translation = V::zeros();
            moves.clear();
            used.fill(false);
            rms = 0.;
            worst = 0.;
            for (idx, q) in self.cell.iter().enumerate() {
                let (j, d, v) = self.find(idx, op.apply(q.frac), cutoff, &used)?;
                used[j] = true;
                translation += d;
                rms += v * v;
                worst = worst.max(v);
                moves.push((j, d));
            }
            if fit && round == 0 {
                op.t = wrap(op.t + translation / self.cell.len() as f64)
            }
        }
        Some(Match {
            op,
            rms: (rms / self.cell.len() as f64).sqrt(),
            worst,
            moves,
        })
    }
}
struct Match {
    op: Op,
    rms: f64,
    worst: f64,
    moves: Vec<(usize, V)>,
}
pub struct Found {
    pub operations: Vec<Op>,
    pub candidates: Vec<(&'static Group, V, f64)>,
    pub info: Value,
}
fn rank(rows: &[V]) -> usize {
    let mut a = M::zeros();
    for (i, v) in rows.iter().enumerate().take(3) {
        a.set_column(i, v)
    }
    a.svd(false, false).rank(1e-7)
}
/// Fit s so (R,t) in the measured cell becomes (R,t+(I-R)s) in the table.
pub(crate) fn origin(c: &Cell, obs: &[Op], table: &[Op], tol: f64) -> Option<(V, f64)> {
    if obs.len() < table.len() {
        return None;
    }
    let mut rows = vec![];
    let mut rhs = Vec::<Vec<f64>>::new();
    for t in table {
        let ts = obs
            .iter()
            .filter(|o| o.r == t.r)
            .map(|o| t.t - o.t)
            .collect::<Vec<_>>();
        if ts.is_empty() {
            return None;
        }
        let a = M::identity() - t.r;
        for i in 0..3 {
            if rows.len() == 3 {
                break;
            }
            let row = a.row(i).transpose();
            if row.norm() < 1e-8 {
                continue;
            }
            rows.push(row);
            if rank(&rows) != rows.len() {
                rows.pop();
                continue;
            }
            let mut options = vec![];
            let low = row.iter().filter(|&&x| x < 0.).sum::<f64>() - 0.1;
            let high = row.iter().filter(|&&x| x > 0.).sum::<f64>() + 0.1;
            for tr in &ts {
                let val = tr[i];
                for k in (low - val).ceil() as i32..=(high - val).floor() as i32 {
                    let x = val + f64::from(k);
                    if options.iter().all(|&v: &f64| (x - v).abs() > 1e-6) {
                        options.push(x)
                    }
                }
            }
            options.sort_by(|a, b| a.abs().total_cmp(&b.abs()));
            rhs.push(options)
        }
    }
    let mut a = M::zeros();
    for (i, r) in rows.iter().enumerate() {
        a.set_row(i, &r.transpose())
    }
    while rhs.len() < 3 {
        rhs.push(vec![0.])
    }
    let inv = a.svd(true, true).pseudo_inverse(1e-8).ok()?;
    let mut best: Option<(V, f64)> = None;
    for &x in &rhs[0] {
        for &y in &rhs[1] {
            for &z in &rhs[2] {
                let s = (inv * V::new(x, y, z)).map(|v| v - v.round());
                let mut sum = 0.;
                let mut ok = true;
                for item in table {
                    let expected = item.t + item.r * s - s;
                    let min = obs
                        .iter()
                        .filter(|o| o.r == item.r)
                        .map(|o| c.closest(o.t - expected).2)
                        .fold(f64::INFINITY, f64::min);
                    if min > tol {
                        ok = false;
                        break;
                    }
                    sum += min * min;
                }
                if ok {
                    let error = (sum / table.len() as f64).sqrt();
                    if best.as_ref().is_none_or(|(p, r)| {
                        error < *r - 1e-7 || (error - r).abs() < 1e-7 && s.norm() < p.norm()
                    }) {
                        best = Some((s, error));
                        if error < 1e-8 && s.norm() < 1e-8 {
                            return best;
                        }
                    }
                }
            }
        }
    }
    best
}
pub fn recognize(m: &Model, tol: f64, hydrogen: bool) -> Result<Found> {
    ensure!(
        (1e-5..=1.).contains(&tol),
        "位点匹配容差应在 0.00001 至 1 Å 之间"
    );
    let idx = Index::new(m, tol, hydrogen)?;
    let mut rotations = vec![];
    let mut seen = HashSet::<[i32; 9]>::new();
    let mut groups = vec![];
    for g in GROUPS.iter() {
        let ops = group_ops(g);
        if symmetry::metric(&m.cell, &ops) > 0.008 {
            continue;
        }
        for op in &ops {
            if seen.insert(std::array::from_fn(|j| op.r[j] as i32)) {
                rotations.push(op.r)
            }
        }
        groups.push((g, ops))
    }
    let mut operations = vec![];
    let mut values = vec![];
    for r in rotations {
        for &j in &idx.peers {
            let t = wrap(idx.cell[j].frac - r * idx.cell[idx.pivot].frac);
            if operations
                .iter()
                .any(|o: &Op| o.r == r && m.cell.closest(t - o.t).2 < tol * 0.1)
            {
                continue;
            }
            if let Some(hit) = idx.check(&Op { r, t }, tol, true) {
                if operations
                    .iter()
                    .any(|o: &Op| o.r == r && m.cell.closest(hit.op.t - o.t).2 < tol * 0.1)
                {
                    continue;
                }
                let known = m.ops.iter().any(|o| o.eq_mod(&hit.op));
                values.push(
                    json!({"op":hit.op.xyz(),"rms_A":hit.rms,"max_A":hit.worst,"in_model":known}),
                );
                operations.push(hit.op);
            }
        }
    }
    let mut candidates = vec![];
    for (g, table) in groups {
        if let Some((s, rms)) = origin(&m.cell, &operations, &table, tol) {
            candidates.push((g, s, rms))
        }
    }
    candidates.sort_by(|a, b| {
        b.0.ops
            .len()
            .cmp(&a.0.ops.len())
            .then(b.0.reference.cmp(&a.0.reference))
            .then(a.1.norm().total_cmp(&b.1.norm()))
    });
    let summary=candidates.iter().map(|(g,s,r)|json!({"group":g.xhm,"number":g.no,"order":g.ops.len(),"origin_shift":s,"rms_A":r})).collect::<Vec<_>>();
    let info = json!({"sites":idx.cell.len(),"tested_hydrogen":hydrogen,"tolerance":tol,"operations":values,"groups":summary});
    Ok(Found {
        operations,
        candidates,
        info,
    })
}
/// Project a full P1 model onto a validated Wyckoff orbit. U tensors are
/// averaged in the common Cartesian frame and special positions are included.
pub fn project(m: &Model, g: &Group, shift: V, tol: f64) -> Result<Model> {
    ensure!(
        m.ops.len() == 1,
        "先展开成 P1，再将等价位点合并到目标空间群"
    );
    let mut work = m.clone();
    for a in &mut work.atoms {
        a.p += shift
    }
    let idx = Index::new(&work, tol, true)?;
    let ops = group_ops(g);
    ensure!(
        symmetry::metric(&m.cell, &ops) < 0.0001,
        "目标空间群与当前晶胞度量不兼容"
    );
    let hits = ops
        .iter()
        .map(|o| {
            idx.check(o, tol, false)
                .with_context(|| format!("{} 与模型位点不匹配", o.xyz()))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut result = Model::new(&m.title, m.cell.clone(), ops);
    result.wavelength = m.wavelength;
    result.z = m.z;
    result.fvar = m.fvar.iter().copied().take(1).collect();
    result.hklf = m.hklf.clone();
    result.omit = m.omit.clone();
    result.metadata = m
        .metadata
        .iter()
        .filter(|(k, _)| !k.starts_with("dispersion.atom."))
        .map(|(k, v)| (k.clone(), v.clone()))
        .collect();
    result.extra = m
        .extra
        .iter()
        .filter(|s| matches!(crate::io::shelx::key(s).as_str(), "ZERR" | "SFAC"))
        .cloned()
        .collect();
    result.cards = m
        .cards
        .iter()
        .filter(|l| {
            matches!(
                crate::io::shelx::key(l).as_str(),
                "L.S."
                    | "TEMP"
                    | "SIZE"
                    | "WGHT"
                    | "SHEL"
                    | "OMIT"
                    | "MERG"
                    | "DISP"
                    | "TWIN"
                    | "BASF"
                    | "ACTA"
                    | "LIST"
                    | "FMAP"
                    | "PLAN"
            )
        })
        .cloned()
        .collect();
    let mut used = vec![false; idx.cell.len()];
    let n = hits.len() as f64;
    for (i, item) in idx.cell.iter().enumerate() {
        if used[i] {
            continue;
        }
        let mut a = work.atoms[item.site].clone();
        let mut u = M::zeros();
        let mut occ = 0.;
        let mut offset = V::zeros();
        let mut orbit = HashSet::new();
        for hit in &hits {
            let (j, d) = hit.moves[i];
            ensure!(!used[j], "位点的等价关系冲突，请减小容差");
            orbit.insert(j);
            let inv = hit.op.r.try_inverse().unwrap();
            offset += inv * d;
            let rot = m.cell.a * inv * m.cell.inv;
            u += rot * tensor(idx.cell[j].u) * rot.transpose();
            occ += work.atoms[idx.cell[j].site].occ;
        }
        a.p += offset / n;
        ensure!(
            result.mult(a.p) == orbit.len(),
            "{} 的特殊位置与等价关系冲突",
            a.key()
        );
        for j in orbit {
            used[j] = true
        }
        a.occ = occ / n;
        a.sof = None;
        a.occ_su = None;
        a.afix = 0;
        a.u_link = None;
        a.u_code = [None; 6];
        a.coord_code = [None; 3];
        a.sigma = None;
        a.u_su = None;
        a.aniso_su = None;
        a.u = u.trace() / n / 3.;
        if a.aniso.is_some() {
            a.aniso = Some(m.cell.cif_u(u / n))
        }
        result.atoms.push(a)
    }
    result.sfac = m.sfac.clone();
    result.fix_unit();
    m.probe().set(&mut result);
    result.notes.push(format!(
        "按 {} 合并 P1 等价位点。旧位点关联指令保存在上一版本",
        g.xhm
    ));
    result.validate()?;
    Ok(result)
}
