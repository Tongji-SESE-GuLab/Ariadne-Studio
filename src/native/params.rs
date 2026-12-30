//! Linear parameterisation of the independent atom model. Site symmetry is
//! imposed on displacements in Cartesian space, not by zeroing small entries.
use crate::{crystal::*, io::shelx};
use anyhow::{Context, Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Default)]
pub struct Site {
    pub xyz: Vec<(usize, V)>, // fractional increments per unit of a positional parameter
    pub adp: Vec<(usize, M)>, // Cartesian U increments in Å²
    pub occ: Vec<(usize, f64)>,
}
#[derive(Clone)]
pub struct Vars {
    pub sites: Vec<Site>,
    pub names: Vec<String>,
    pub fvars: Vec<(usize, usize)>,
    pub domains: Vec<(usize, usize)>,
    pub exti: Option<usize>,
    pub swat: Option<[usize; 2]>,
    pub limits: Vec<f64>,
    pub rotors: Vec<super::riding::Rotor>,
    pub geometries: Vec<super::riding::GeometryGroup>,
    pub bodies: Vec<super::rigid::Body>,
    pub copies: Vec<super::rigid::CopyGroup>,
    pub sharing: Vec<super::shared::Share>,
}
#[derive(Clone)]
pub struct Point {
    pub orientations: Vec<M>,
    pub adp_values: Vec<super::shared::AdpValues>,
    pub positions: Vec<V>,
    pub thermal: Vec<M>,
    pub occupancy: Vec<f64>,
    pub fvar: Vec<f64>,
    pub fractions: Vec<f64>,
    pub k: f64,
    pub exti: f64,
    pub swat: [f64; 2],
}
impl Point {
    pub fn new(m: &Model, fractions: Vec<f64>) -> Self {
        let exti = m
            .cards
            .iter()
            .find(|l| shelx::key(l) == "EXTI")
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|x| number(x).ok())
            .unwrap_or_default();
        let swat = m
            .cards
            .iter()
            .find(|l| shelx::key(l) == "SWAT")
            .map(|line| {
                let mut t = line.split_whitespace().skip(1);
                [
                    t.next().and_then(|x| number(x).ok()).unwrap_or(0.),
                    t.next().and_then(|x| number(x).ok()).unwrap_or(2.),
                ]
            })
            .unwrap_or([0., 2.]);
        Self {
            orientations: vec![],
            adp_values: vec![],
            positions: m.atoms.iter().map(|a| a.p).collect(),
            thermal: m.atoms.iter().map(|a| a.u_cart(&m.cell)).collect(),
            occupancy: m.atoms.iter().map(|a| a.occ).collect(),
            fvar: m.fvar.clone(),
            fractions,
            k: 1.,
            exti,
            swat,
        }
    }
    pub fn step(&self, var: &Vars, dx: &DVector<f64>, scale: f64) -> Self {
        let mut out = self.clone();
        out.k *= (dx[0] * scale).exp();
        for (i, s) in var.sites.iter().enumerate() {
            for &(j, dp) in &s.xyz {
                out.positions[i] += dp * (dx[j] * scale)
            }
            for &(j, du) in &s.adp {
                out.thermal[i] += du * (dx[j] * scale)
            }
            for &(j, d) in &s.occ {
                out.occupancy[i] += d * dx[j] * scale
            }
        }
        for &(j, f) in &var.fvars {
            out.fvar[f] += dx[j] * scale;
        }
        for &(j, t) in &var.domains {
            out.fractions[0] -= dx[j] * scale;
            out.fractions[t] += dx[j] * scale
        }
        if let Some(j) = var.exti {
            out.exti += dx[j] * scale
        }
        if let Some([g, u]) = var.swat {
            out.swat[0] += dx[g] * scale;
            out.swat[1] += dx[u] * scale
        }
        for group in &var.bodies {
            group.step(self, &mut out, dx, scale)
        }
        for group in &var.copies {
            group.step(self, &mut out, dx, scale)
        }
        for group in &var.rotors {
            group.step(self, &mut out, dx, scale)
        }
        for group in &var.geometries {
            group.step(&mut out)
        }
        for group in &var.sharing {
            group.step(self, &mut out, dx, scale)
        }
        out
    }
    pub fn viable(&self, positive: bool) -> bool {
        self.k.is_finite()
            && self.k > 0.
            && self.swat[1] >= 0.
            && self.swat.iter().all(|x| x.is_finite())
            && self
                .fractions
                .iter()
                .all(|&f| (-1e-9..=1.00000001).contains(&f))
            && self.occupancy.iter().all(|&o| (-1e-6..=1.5).contains(&o))
            && self
                .thermal
                .iter()
                .all(|u| u.norm() < 15. && (!positive || u.cholesky().is_some()))
    }
    pub fn update(&self, m: &mut Model, var: &Vars, cov: Option<&DMatrix<f64>>) -> Result<Value> {
        let mut esds = BTreeMap::new();
        m.fvar = self.fvar.clone();
        m.xyz_cov = cov.filter(|_| var.sites.len() <= 450).map(|c| {
            let n = 3 * var.sites.len();
            let mut out = Vec::with_capacity(n * (n + 1) / 2);
            for i in 0..n {
                for j in 0..=i {
                    let mut num = 0.;
                    for &(a, x) in &var.sites[i / 3].xyz {
                        for &(b, y) in &var.sites[j / 3].xyz {
                            num += c[(a, b)] * x[i % 3] * y[j % 3]
                        }
                    }
                    out.push(num);
                }
            }
            std::sync::Arc::new(out)
        });
        if m.fvar.is_empty() {
            m.fvar.push(1.)
        }
        m.fvar[0] = self.k.sqrt();
        let cov_projection = |weights: Vec<(usize, f64)>| -> Option<f64> {
            let c = cov?;
            if weights.is_empty() {
                return None;
            }
            let mut v = 0.;
            for &(i, x) in &weights {
                for &(j, y) in &weights {
                    v += x * y * c[(i, j)]
                }
            }
            (v > 0.).then(|| v.sqrt())
        };
        // The first solver variable is ln(k), whereas OSF = sqrt(k).
        esds.insert("intensity_scale".into(), cov_projection(vec![(0, self.k)]));
        for &(j, index) in &var.fvars {
            esds.insert(format!("FVAR{}", index + 1), cov_projection(vec![(j, 1.)]));
        }
        for (i, (a, s)) in m.atoms.iter_mut().zip(&var.sites).enumerate() {
            a.p = self.positions[i];
            a.u = self.thermal[i].trace() / 3.;
            if a.aniso.is_some() {
                a.aniso = Some(m.cell.cif_u(self.thermal[i]))
            }
            a.occ = self.occupancy[i];
            let key = a.key();
            a.sigma = None;
            let mut v = V::zeros();
            for k in 0..3 {
                let e = cov_projection(s.xyz.iter().map(|(j, d)| (*j, d[k])).collect());
                v[k] = e.unwrap_or_default();
                esds.insert(format!("{key}.{}", ["x", "y", "z"][k]), e);
            }
            if v.norm_squared() > 0. {
                a.sigma = Some(v)
            }
            a.u_su = cov_projection(s.adp.iter().map(|(j, d)| (*j, d.trace() / 3.)).collect());
            esds.insert(format!("{key}.Ueq"), a.u_su);
            a.aniso_su = None;
            if a.aniso.is_some() {
                let mut err = [0.; 6];
                for (k, v) in ["11", "22", "33", "12", "13", "23"].iter().enumerate() {
                    let e = cov_projection(
                        s.adp
                            .iter()
                            .map(|(j, d)| (*j, m.cell.cif_u(*d)[k]))
                            .collect(),
                    );
                    err[k] = e.unwrap_or_default();
                    esds.insert(format!("{key}.U{v}"), e);
                }
                if err.iter().any(|x| *x > 0.) {
                    a.aniso_su = Some(err)
                }
            }
            a.occ_su = cov_projection(s.occ.clone());
            esds.insert(format!("{key}.occupancy"), a.occ_su);
            if !s.occ.is_empty() && a.sof.is_none_or(|x| x.abs() < 20.) {
                a.sof = None;
                a.fixed[3] = false
            }
        }
        for group in &var.sharing {
            group.store(self, m)?
        }
        if let Some([g, u]) = var.swat {
            m.cards.retain(|c| shelx::key(c) != "SWAT");
            m.cards
                .push(format!("SWAT {:.8} {:.8}", self.swat[0], self.swat[1]));
            esds.insert("SWAT.g".into(), cov_projection(vec![(g, 1.)]));
            esds.insert("SWAT.U".into(), cov_projection(vec![(u, 1.)]));
        }
        if let Some(j) = var.exti {
            esds.insert("EXTI".into(), cov_projection(vec![(j, 1.)]));
            m.cards.retain(|c| shelx::key(c) != "EXTI");
            m.cards.push(format!("EXTI {:.8}", self.exti))
        }
        if self.fractions.len() > 1 {
            m.cards.retain(|c| shelx::key(c) != "BASF");
            m.cards.push(format!(
                "BASF {}",
                self.fractions[1..]
                    .iter()
                    .map(|x| format!("{x:.8}"))
                    .collect::<Vec<_>>()
                    .join(" ")
            ))
        }
        m.validate()?;
        Ok(json!(esds))
    }
}

fn stabilizer(m: &Model, a: &Atom) -> Vec<M> {
    m.ops
        .iter()
        .filter(|op| {
            let p = op.apply(a.p) - a.p;
            (m.cell.a * p.map(|x| x - x.round())).norm() < 0.002
        })
        .map(|op| m.cell.a * op.r * m.cell.inv)
        .collect()
}
fn basis3(projector: M) -> Vec<V> {
    let mut vectors = vec![];
    for i in 0..3 {
        let mut a = projector.column(i).into_owned();
        for b in &vectors {
            a -= b * a.dot(b)
        }
        if a.norm() > 1e-7 {
            vectors.push(a.normalize())
        }
    }
    vectors
}
fn translation(m: &Model) -> M {
    let avg = m.ops.iter().map(|x| m.cell.a * x.r * m.cell.inv).sum::<M>() / (m.ops.len() as f64);
    basis3(avg).iter().map(|v| v * v.transpose()).sum()
}
pub(crate) fn xyz_basis(m: &Model, ops: &[M], fixed: &[bool; 5], polar: M) -> Vec<V> {
    let mut forbidden: Vec<V> = vec![];
    let mut forbid = |mut a: V| {
        for b in &forbidden {
            a -= b * a.dot(b)
        }
        if a.norm() > 1e-9 {
            forbidden.push(a.normalize())
        }
    };
    for op in ops {
        for row in (op - M::identity()).row_iter() {
            forbid(row.transpose().into_owned())
        }
    }
    for i in 0..3 {
        if fixed[i] {
            forbid(m.cell.inv.row(i).transpose().normalize())
        }
    }
    for v in basis3(polar) {
        forbid(v)
    }
    let allowed = M::identity() - forbidden.iter().map(|b| b * b.transpose()).sum::<M>();
    basis3(allowed)
        .into_iter()
        .map(|v| m.cell.inv * v)
        .collect()
}
pub(crate) fn adp_basis(ops: &[M]) -> Vec<M> {
    let mut basis = vec![];
    for i in 0..6 {
        let mut seed = [0.; 6];
        seed[i] = 1.;
        let src = tensor(seed);
        let mut v = ops.iter().map(|r| r * src * r.transpose()).sum::<M>() / (ops.len() as f64);
        for b in &basis {
            v -= b * v.dot(b)
        }
        if v.norm() > 1e-8 {
            basis.push(v.normalize())
        }
    }
    basis
}
/// Remove directions that would change explicitly fixed or FVAR-linked CIF components.
/// The Cartesian Frobenius inner product is also used by the site-symmetry projector.
fn free_adp_basis(m: &Model, mut basis: Vec<M>, codes: [Option<f64>; 6]) -> Vec<M> {
    for (k, c) in codes.iter().enumerate() {
        if c.is_none() {
            continue;
        }
        let g = basis.iter().map(|b| b * m.cell.cif_u(*b)[k]).sum::<M>();
        if g.norm() <= 1e-9 {
            continue;
        }
        let g = g.normalize();
        let mut next = vec![];
        for mut v in basis {
            v -= g * v.dot(&g);
            for b in &next {
                v -= b * v.dot(b)
            }
            if v.norm() > 1e-8 {
                next.push(v.normalize())
            }
        }
        basis = next;
    }
    basis
}
pub fn lookup(m: &Model) -> BTreeMap<String, usize> {
    m.atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.key().to_ascii_uppercase(), i))
        .collect()
}
pub fn atom_tokens(
    m: &Model,
    ids: &BTreeMap<String, usize>,
    tokens: &[&str],
) -> Option<Vec<usize>> {
    let mut out = vec![];
    let mut i = 0;
    while i < tokens.len() {
        let name = tokens[i].to_ascii_uppercase();
        if name == "<" || name == ">" {
            let end = *ids.get(&tokens.get(i + 1)?.to_ascii_uppercase())?;
            let start = *out.last()?;
            if end > start {
                out.extend(start + 1..=end)
            } else {
                out.extend((end..start).rev())
            }
            i += 2;
            continue;
        } else if let Some(el) = name.strip_prefix('$') {
            out.extend(
                m.atoms
                    .iter()
                    .enumerate()
                    .filter_map(|(i, a)| a.el.eq_ignore_ascii_case(el).then_some(i)),
            )
        } else {
            out.push(*ids.get(&name)?)
        }
        i += 1
    }
    Some(out)
}
fn tied_group(pairs: &[Vec<usize>], n: usize) -> Vec<usize> {
    let mut root = (0..n).collect::<Vec<_>>();
    for g in pairs {
        let set = g.iter().map(|i| root[*i]).collect::<BTreeSet<_>>();
        if let Some(&r) = set.first() {
            for u in &mut root {
                if set.contains(u) {
                    *u = r
                }
            }
        }
    }
    root
}

impl Vars {
    pub(super) fn add(&mut self, name: String, limit: f64) -> usize {
        let i = self.names.len();
        self.names.push(name);
        self.limits.push(limit);
        i
    }
    pub fn new(m: &Model, p: &mut Point, o: &Value, notes: &mut Vec<String>) -> Result<Self> {
        let mut vars = Self {
            sites: vec![Site::default(); m.atoms.len()],
            names: vec![],
            fvars: vec![],
            domains: vec![],
            exti: None,
            swat: None,
            limits: vec![],
            rotors: vec![],
            geometries: vec![],
            bodies: vec![],
            copies: vec![],
            sharing: vec![],
        };
        vars.add("log_intensity_scale".into(), 1.5);
        let constrained = o["controls"] != false;
        let mut adp_groups = vec![];
        let mut xyz_groups = vec![];
        let names = lookup(m);
        let mut linked = BTreeMap::new();
        if constrained {
            for card in &m.cards {
                let code = shelx::key(card);
                if matches!(code.as_str(), "EXYZ" | "EADP") {
                    let t = card.split_whitespace().skip(1).collect::<Vec<_>>();
                    let ids = atom_tokens(m, &names, &t)
                        .with_context(|| format!("等价位点不存在 {card}"))?;
                    ensure!(ids.len() >= 2, "{card} 需要至少两个位点");
                    if code == "EXYZ" {
                        xyz_groups.push(ids)
                    } else {
                        adp_groups.push(ids)
                    }
                }
            }
        }
        let n = m.atoms.len();
        let xr = tied_group(&xyz_groups, n);
        let ur = tied_group(&adp_groups, n);
        let mut xf = vec![[false; 5]; n];
        for (i, a) in m.atoms.iter().enumerate() {
            for j in 0..3 {
                xf[xr[i]][j] |= a.fixed[j]
            }
            xf[ur[i]][4] |= a.fixed[4]
        }
        let hydrogen = o["hydrogens"].as_str().unwrap_or("riding");
        let mut polar = translation(m);
        if m.atoms
            .iter()
            .any(|a| !a.is_h() && a.fixed[..3].iter().all(|x| *x))
        {
            polar = M::zeros()
        }
        let copies = if constrained && o["xyz"] != false {
            vars.copies(m, p, notes)?
        } else {
            BTreeSet::new()
        };
        let anchor = m
            .atoms
            .iter()
            .enumerate()
            .filter(|(i, a)| xr[*i] == *i && !a.is_h() && !copies.contains(i))
            .max_by_key(|(_, a)| a.z())
            .map(|(i, _)| i);
        if polar.norm() > 1e-5
            && o["xyz"] != false
            && let Some(i) = anchor
        {
            notes.push(format!("以 {} 固定连续原点自由度", m.atoms[i].key()));
        }
        let mut rigid = if constrained && o["xyz"] != false {
            vars.bodies(m, p, anchor, polar, notes)?
        } else {
            BTreeSet::new()
        };
        ensure!(rigid.is_disjoint(&copies), "从属片段与刚体约束冲突");
        rigid.extend(copies);
        ensure!(
            !xr.iter()
                .enumerate()
                .any(|(i, &j)| i != j && (rigid.contains(&i) || rigid.contains(&j))),
            "刚体和 EXYZ 不能共用位点"
        );
        let rotated = if constrained {
            vars.sharing(m, p, o["adp"] != false, notes)?
        } else {
            BTreeSet::new()
        };
        ensure!(
            !ur.iter()
                .enumerate()
                .any(|(i, &j)| i != j && (rotated.contains(&i) || rotated.contains(&j))),
            "RADP 和 EADP 存在冲突"
        );
        let mut parent = None;
        let mut riding = vec![];
        let mut free_variables = BTreeSet::new();
        let mut assign = |index: usize, component: usize, code: f64| {
            if code.abs() >= 20. && constrained {
                let id = (code.abs() / 10.) as usize - 1;
                free_variables.insert(id);
                linked.insert((index, component), id);
            }
        };
        for (i, a) in m.atoms.iter().enumerate() {
            if o["xyz"] != false {
                for k in 0..3 {
                    if let Some(code) = a.coord_code[k] {
                        assign(i, k, code)
                    }
                }
            }
            if let Some(code) = a.sof {
                assign(i, 3, code)
            }
            if o["adp"] != false && (!a.is_h() || hydrogen == "free") {
                for (k, code) in a.u_code.iter().enumerate() {
                    if let Some(code) = code {
                        assign(i, k + 4, *code)
                    }
                }
            }
        }
        let mut fcoords = BTreeMap::new();
        for id in free_variables {
            ensure!(id < m.fvar.len(), "缺少 FVAR {}", id + 1);
            let v = vars.add(format!("FVAR{}", id + 1), 0.2);
            vars.fvars.push((v, id));
            fcoords.insert(id, v);
        }
        for (i, a) in m.atoms.iter().enumerate() {
            let key = a.key();
            let h = a.is_h();
            let st = stabilizer(m, a);
            if !a.is_h() && a.u_link.is_none() {
                parent = Some(i)
            }
            let parent = parent.filter(|j| *j != i);
            let movable = !h || hydrogen == "free";
            if xr[i] != i {
                p.positions[i] = p.positions[xr[i]];
                vars.sites[i].xyz = vars.sites[xr[i]].xyz.clone()
            } else if movable && o["xyz"] != false && !rigid.contains(&i) {
                let basis = xyz_basis(
                    m,
                    &st,
                    &xf[i],
                    if Some(i) == anchor { polar } else { M::zeros() },
                );
                for (k, d) in basis.into_iter().enumerate() {
                    let j = vars.add(format!("{key}.position{}", k + 1), 0.18);
                    vars.sites[i].xyz.push((j, d))
                }
                for k in 0..3 {
                    if let Some(id) = linked.get(&(i, k)) {
                        let raw = a.coord_code[k].unwrap();
                        let mut inc = V::zeros();
                        inc[k] = raw.trunc() % 10. + raw.fract();
                        vars.sites[i].xyz.push((fcoords[id], inc))
                    }
                }
            }
            if ur[i] != i {
                ensure!(
                    a.aniso.is_some() == m.atoms[ur[i]].aniso.is_some(),
                    "EADP 的位移类型不一致"
                );
                p.thermal[i] = p.thermal[ur[i]];
                vars.sites[i].adp = vars.sites[ur[i]].adp.clone()
            } else if movable && o["adp"] != false && !xf[i][4] && !rotated.contains(&i) {
                let mut basis = if a.aniso.is_some() {
                    adp_basis(&st)
                } else {
                    vec![M::identity()]
                };
                let u = basis
                    .iter()
                    .map(|t| t * (p.thermal[i].dot(t) / t.norm_squared()))
                    .sum::<M>();
                if a.u_code.iter().any(Option::is_some) {
                    ensure!(
                        (p.thermal[i] - u).norm() < 0.0001,
                        "{key} 的 Uij 固定分量与位点对称性冲突"
                    );
                    if a.aniso.is_some() {
                        basis = free_adp_basis(m, basis, a.u_code)
                    } else {
                        basis.clear()
                    }
                    let mut gradients = BTreeMap::<usize, M>::new();
                    for k in 0..6 {
                        if let Some(id) = linked.get(&(i, k + 4)) {
                            let d = a.u_code[k].unwrap() % 10.;
                            let du = if a.aniso.is_some() {
                                let mut v = [0.; 6];
                                v[k] = d;
                                m.cell.cart_u(v)
                            } else {
                                M::identity() * d
                            };
                            *gradients.entry(fcoords[id]).or_insert_with(M::zeros) += du
                        }
                    }
                    for (j, du) in gradients {
                        ensure!(
                            st.iter()
                                .all(|r| (r * du * r.transpose() - du).norm() < 1e-7),
                            "{key} 的 Uij 自由变量与位点对称性冲突"
                        );
                        vars.sites[i].adp.push((j, du));
                    }
                }
                for (k, t) in basis.into_iter().enumerate() {
                    let j = vars.add(format!("{key}.U{}", k + 1), 0.035);
                    vars.sites[i].adp.push((j, t));
                }
                p.thermal[i] = u
            }
            if h && hydrogen == "riding" {
                let bonded = parent.filter(|&j| {
                    (m.cell.a * (p.positions[i] - p.positions[j])).norm() < 2.1
                        && !m.atoms[j].is_h()
                });
                if let Some(j) = bonded {
                    riding.push((i, j));
                    if a.afix != 0 && !a.fixed[..3].iter().any(|x| *x) {
                        vars.sites[i].xyz = vars.sites[j].xyz.clone()
                    }
                    if let Some(u) = a.u_link {
                        p.thermal[i] = M::identity() * (-u * p.thermal[j].trace() / 3.);
                        vars.sites[i].adp = vars.sites[j]
                            .adp
                            .iter()
                            .map(|(k, t)| (*k, M::identity() * (-u * t.trace() / 3.)))
                            .collect()
                    }
                }
            }
            if let Some(id) = linked.get(&(i, 3)) {
                let code = a.sof.unwrap();
                let d = (code % 10.) * m.ops.len() as f64 / m.mult(a.p) as f64;
                vars.sites[i].occ.push((fcoords[id], d))
            } else if !h && (!a.fixed[3] || o["occupancy"] == true) {
                let j = vars.add(format!("{key}.occupancy"), 0.2);
                vars.sites[i].occ.push((j, 1.));
            }
        }
        for body in &mut vars.bodies {
            body.followers(&riding, m);
            body.jacobian(p, &mut vars.sites);
        }
        for group in &mut vars.copies {
            group.followers(&riding, m);
            group.jacobian(p, &mut vars.sites)
        }
        if !riding.is_empty() {
            notes.push(format!(
                "{} 个氢位点采用母原子的位移及关联参数",
                riding.len()
            ));
            if o["xyz"] != false && o["rotors"] != false {
                vars.riding_groups(m, p, &riding, notes)
            }
            if o["riding_geometry"] != false && o["xyz"] != false {
                vars.geometry_groups(m, p, &riding, notes)
            }
        }
        for group in &vars.sharing {
            group.jacobian(p, &mut vars.sites)
        }
        if constrained && m.cards.iter().any(|q| shelx::key(q) == "EXTI") {
            let j = vars.add("extinction".to_string(), 0.01);
            vars.exti = Some(j)
        }
        if constrained && m.cards.iter().any(|q| shelx::key(q) == "SWAT") {
            ensure!(p.swat[1] >= 0., "SWAT 的 U 应为非负数");
            vars.swat = Some([
                vars.add("SWAT.g".into(), 0.2),
                vars.add("SWAT.U".into(), 0.5),
            ]);
        }
        if o["fit_fractions"] != false {
            for i in 1..p.fractions.len() {
                let j = vars.add(format!("BASF{i}"), 0.15);
                vars.domains.push((j, i))
            }
        }
        ensure!(vars.names.len() <= 3200, "全矩阵参数过多，请分块固定参数");
        Ok(vars)
    }
}
