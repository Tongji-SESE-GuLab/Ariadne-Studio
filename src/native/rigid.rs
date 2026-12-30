//! Nonlinear rigid fragments. Exact exponential-map updates avoid the bond
//! drift produced by accumulating only first-order rotation increments.
use super::params::{Point, Site, Vars, atom_tokens, lookup, xyz_basis};
use crate::{crystal::*, geometry, io::shelx};
use anyhow::{Context, Result, ensure};
use nalgebra::{DVector, Rotation3};
use std::collections::BTreeSet;

#[derive(Clone)]
pub struct Body {
    members: Vec<usize>,
    attached: Vec<usize>,
    pub shift: Vec<(usize, V)>,
    rot: [usize; 3],
    scale: Option<usize>,
    a: M,
    inv: M,
}
impl Body {
    fn center(&self, p: &Point) -> V {
        self.members.iter().map(|&i| p.positions[i]).sum::<V>() / self.members.len() as f64
    }
    pub fn step(&self, from: &Point, to: &mut Point, dx: &DVector<f64>, f: f64) {
        let origin = self.center(from);
        let t = self.shift.iter().map(|&(i, r)| r * dx[i]).sum::<V>() * f;
        let r = Rotation3::new(V::from(self.rot.map(|i| dx[i] * f)));
        let k = self.scale.map_or(1., |i| (dx[i] * f).exp());
        let q = self.inv * r.matrix() * self.a * k;
        for &i in self.members.iter().chain(&self.attached) {
            to.positions[i] = origin + t + q * (from.positions[i] - origin)
        }
    }
    pub fn jacobian(&self, p: &Point, sites: &mut [Site]) {
        let c = self.center(p);
        for &i in self.members.iter().chain(&self.attached) {
            let d = p.positions[i] - c;
            let x = self.a * d;
            let mut params = self.shift.clone();
            for (k, j) in self.rot.iter().enumerate() {
                params.push((*j, self.inv * V::ith(k, 1.).cross(&x)))
            }
            if let Some(s) = self.scale {
                params.push((s, d))
            }
            sites[i].xyz = params;
        }
    }
    pub fn followers(&mut self, riding: &[(usize, usize)], m: &Model) {
        for &(h, pivot) in riding {
            if self.members.contains(&pivot)
                && !self.members.contains(&h)
                && m.atoms[h].afix != 0
                && !m.atoms[h].fixed[..3].iter().any(|x| *x)
            {
                self.attached.push(h)
            }
        }
    }
}

/// For the standard ring templates, order is the order of the AFIX members
/// in the instruction file. Fit by a proper rotation in Cartesian space.
pub fn template(code: i32, length: f64) -> Vec<V> {
    let order = if matches!(code / 10, 5 | 10) { 5 } else { 6 };
    let radius = length / (2. * (std::f64::consts::PI / order as f64).sin());
    let mut ideal = (0..order)
        .map(|i| {
            let a = std::f64::consts::TAU * i as f64 / order as f64;
            V::new(radius * a.cos(), radius * a.sin(), 0.)
        })
        .collect::<Vec<_>>();
    if code / 10 == 10 {
        for i in 0..5 {
            ideal.push(ideal[i] * (1. + 1.51 / radius))
        }
    } else if code / 10 == 11 {
        let offset = ideal[4] + ideal[5];
        for i in [0, 5, 4, 3] {
            ideal.push(ideal[i] + offset)
        }
    }
    ideal
}
pub fn ring(m: &Model, ids: &[usize], code: i32, length: f64) -> Result<Vec<V>> {
    let ideal = template(code, length);
    ensure!(
        ids.len() == ideal.len(),
        "AFIX {code} 每组需要 {} 个位点",
        ideal.len()
    );
    let real = ids
        .iter()
        .map(|&j| m.cell.a * m.atoms[j].p)
        .collect::<Vec<_>>();
    let (r, t, rms) = geometry::best_fit(&ideal, &real, false)?;
    ensure!(
        rms < 0.8,
        "AFIX {code} 的原子顺序不符合环模板，RMSD = {rms:.3} Å"
    );
    Ok(ideal.iter().map(|x| m.cell.inv * (r * x + t)).collect())
}

pub fn specifications(m: &Model) -> Result<Vec<(Vec<usize>, bool, i32)>> {
    let mut specs = vec![];
    let map = lookup(m);
    for l in m.cards.iter().filter(|l| shelx::key(l) == "RIGID") {
        let mut t = l.split_whitespace().skip(1).collect::<Vec<_>>();
        let stretch = t.first() == Some(&"SCALE");
        if stretch {
            t.remove(0);
        }
        let ids = atom_tokens(m, &map, &t).context("刚体成员未找到")?;
        ensure!(ids.len() >= 3, "刚体需要至少三个原子");
        specs.push((ids, stretch, 0))
    }
    let starts = m
        .extra
        .iter()
        .filter_map(|s| {
            s.strip_prefix("AFIX@")
                .and_then(|s| s.split_whitespace().next()?.parse::<usize>().ok())
        })
        .collect::<BTreeSet<_>>();
    let mut k = 0;
    while k < m.atoms.len() {
        let code = m.atoms[k].afix;
        if !matches!(
            code,
            6 | 9 | 56 | 59 | 66 | 69 | 76 | 79 | 106 | 109 | 116 | 119
        ) || m.atoms[k].is_h()
        {
            k += 1;
            continue;
        }
        let n = match code / 10 {
            5 => 5,
            6 | 7 => 6,
            10 | 11 => 10,
            _ => m.atoms.len(),
        };
        let start = k;
        let mut g = vec![];
        while k < m.atoms.len() && g.len() < n {
            let a = &m.atoms[k];
            if k > start && code < 10 && a.afix == code && starts.contains(&k) {
                break;
            }
            if a.is_h() && a.afix != 0 && a.afix != code {
                k += 1;
                continue;
            }
            if a.afix != code && (code < 10 || a.afix != code / 10 * 10 + 5) {
                break;
            }
            g.push(k);
            k += 1;
        }
        ensure!(
            g.len() >= 3 && (code < 10 || g.len() == n),
            "AFIX {code} 的刚体不完整，请检查组首 {}",
            m.atoms[start].key()
        );
        specs.push((g, code % 10 == 9, code));
    }
    Ok(specs)
}

impl Vars {
    pub(super) fn bodies(
        &mut self,
        m: &Model,
        p: &mut Point,
        anchor: Option<usize>,
        polar: M,
        notes: &mut Vec<String>,
    ) -> Result<BTreeSet<usize>> {
        let mut used = BTreeSet::new();
        for (members, scale, code) in specifications(m)? {
            for &i in &members {
                let a = &m.atoms[i];
                ensure!(used.insert(i), "{} 位于重叠的刚体组", a.key());
                ensure!(
                    !a.fixed[..3].iter().any(|x| *x) && m.mult(a.p) == m.ops.len(),
                    "{} 存在固定坐标或位点对称性，与整体刚体运动冲突",
                    a.key()
                );
            }
            let positions = members
                .iter()
                .map(|&i| m.cell.a * p.positions[i])
                .collect::<Vec<_>>();
            geometry::axes(&positions, true)?;
            if code >= 50 {
                let key = format!("AFIX@{} ", members[0]);
                let dist = m
                    .extra
                    .iter()
                    .find(|s| s.starts_with(&key))
                    .and_then(|s| s.split_whitespace().nth(3))
                    .and_then(|x| number(x).ok())
                    .filter(|&q| q > 0.)
                    .unwrap_or(if matches!(code / 10, 5 | 10) {
                        1.42
                    } else {
                        1.39
                    });
                for (&i, q) in members.iter().zip(ring(m, &members, code, dist)?) {
                    let d = q - p.positions[i];
                    p.positions[i] = q;
                    for j in i + 1..m.atoms.len() {
                        if !m.atoms[j].is_h() || m.atoms[j].afix == 0 {
                            break;
                        }
                        p.positions[j] += d;
                    }
                }
            }
            let first = m.atoms[members[0]].key();
            let hold = if anchor.is_some_and(|k| members.contains(&k)) {
                polar
            } else {
                M::zeros()
            };
            let mut shift = vec![];
            for (axis, x) in xyz_basis(m, &[M::identity()], &[false; 5], hold)
                .into_iter()
                .enumerate()
            {
                shift.push((self.add(format!("rigid.{first}.t{}", axis + 1), 0.15), x))
            }
            let rot = [0, 1, 2].map(|i| self.add(format!("rigid.{first}.r{}", i + 1), 0.12));
            let scale = scale.then(|| self.add(format!("rigid.{first}.ln_scale"), 0.025));
            let body = Body {
                members,
                attached: vec![],
                shift,
                rot,
                scale,
                a: m.cell.a,
                inv: m.cell.inv,
            };
            notes.push(format!(
                "刚体 {first}，{} 个位点，{} 个运动参数",
                body.members.len(),
                body.shift.len() + 3 + scale.is_some() as usize
            ));
            self.bodies.push(body);
        }
        Ok(used)
    }
}

/// Non-crystallographic symmetry. The first fragment is flexible. Each copy
/// follows all internal coordinates of the template with six extra pose DOFs.
#[derive(Clone)]
pub struct CopyGroup {
    pairs: Vec<(usize, usize)>,
    rot: [usize; 3],
    shift: [usize; 3],
    q: usize,
    a: M,
    inv: M,
    followers: Vec<(usize, usize)>,
}
impl CopyGroup {
    fn center(&self, p: &Point) -> V {
        self.pairs.iter().map(|&(_, i)| p.positions[i]).sum::<V>() / self.pairs.len() as f64
    }
    pub fn step(&self, from: &Point, to: &mut Point, dx: &DVector<f64>, f: f64) {
        let o = self.center(from);
        let t = self.inv * V::from(self.shift.map(|j| dx[j] * f));
        let r = Rotation3::new(V::from(self.rot.map(|j| dx[j] * f))).into_inner();
        let q = from.orientations[self.q];
        to.orientations[self.q] = r * q;
        for &(i, j) in &self.pairs {
            let d = self.a * (from.positions[j] - o)
                + q * self.a * (to.positions[i] - from.positions[i]);
            to.positions[j] = o + t + self.inv * r * d
        }
        for &(h, j) in &self.followers {
            to.positions[h] =
                to.positions[j] + self.inv * r * self.a * (from.positions[h] - from.positions[j]);
        }
    }
    pub fn jacobian(&self, p: &Point, sites: &mut [Site]) {
        let c = self.center(p);
        let q = self.inv * p.orientations[self.q] * self.a;
        for &(i, j) in &self.pairs {
            let d = self.a * (p.positions[j] - c);
            let mut pars = sites[i]
                .xyz
                .iter()
                .map(|&(k, x)| (k, q * x))
                .collect::<Vec<_>>();
            for t in 0..3 {
                let v = V::ith(t, 1.);
                pars.push((self.shift[t], self.inv * v));
                pars.push((self.rot[t], self.inv * v.cross(&d)))
            }
            sites[j].xyz = pars;
        }
        for &(h, j) in &self.followers {
            let d = self.a * (p.positions[h] - p.positions[j]);
            let mut pars = sites[j].xyz.clone();
            for (k, v) in &mut pars {
                if let Some(r) = self.rot.iter().position(|i| i == k) {
                    *v += self.inv * V::ith(r, 1.).cross(&d)
                }
            }
            sites[h].xyz = pars;
        }
    }
    pub fn followers(&mut self, groups: &[(usize, usize)], m: &Model) {
        for &(h, j) in groups {
            if self.pairs.iter().any(|x| x.1 == j)
                && m.atoms[h].afix != 0
                && !m.atoms[h].fixed[..3].iter().any(|x| *x)
            {
                self.followers.push((h, j))
            }
        }
    }
}
impl Vars {
    pub(super) fn copies(
        &mut self,
        m: &Model,
        p: &mut Point,
        notes: &mut Vec<String>,
    ) -> Result<BTreeSet<usize>> {
        let mut used = BTreeSet::new();
        let mut copy = BTreeSet::new();
        let map = lookup(m);
        for line in m.cards.iter().filter(|l| shelx::key(l) == "SAMEGROUP") {
            let t = line.split_whitespace().skip(1).collect::<Vec<_>>();
            let count = t.first().context("SAMEGROUP 需要组数")?.parse::<usize>()?;
            let ids = atom_tokens(m, &map, &t[1..]).context("SAMEGROUP 位点未知")?;
            ensure!(
                count >= 2 && ids.len() % count == 0 && ids.len() / count >= 3,
                "每个相同片段需要至少 3 个原子"
            );
            for &i in &ids {
                let a = &m.atoms[i];
                ensure!(
                    used.insert(i)
                        && !a.is_h()
                        && m.mult(a.p) == m.ops.len()
                        && !a.fixed[..3].iter().any(|x| *x),
                    "{} 与已有组、特殊位置或固定坐标冲突，氢由母原子带动",
                    a.key()
                );
            }
            let size = ids.len() / count;
            let cart = |q: &[usize]| {
                q.iter()
                    .map(|&i| m.cell.a * m.atoms[i].p)
                    .collect::<Vec<_>>()
            };
            let template = &ids[..size];
            let master = cart(template);
            for (j, set) in ids[size..].chunks(size).enumerate() {
                let (r, t, rmsd) = geometry::best_fit(&master, &cart(set), false)?;
                let first = m.atoms[template[0]].key();
                let shift = [0, 1, 2]
                    .map(|i| self.add(format!("samegroup.{first}.{}.t{}", j + 2, i + 1), 0.2));
                let rot = [0, 1, 2]
                    .map(|i| self.add(format!("samegroup.{first}.{}.r{}", j + 2, i + 1), 0.15));
                let pairs = template
                    .iter()
                    .copied()
                    .zip(set.iter().copied())
                    .collect::<Vec<_>>();
                for &(i, k) in &pairs {
                    let delta = m.cell.inv * (r * m.cell.a * p.positions[i] + t) - p.positions[k];
                    p.positions[k] += delta;
                    copy.insert(k);
                    for h in k + 1..m.atoms.len() {
                        if !m.atoms[h].is_h() || m.atoms[h].afix == 0 {
                            break;
                        }
                        p.positions[h] += delta;
                    }
                }
                let q = p.orientations.len();
                p.orientations.push(r);
                self.copies.push(CopyGroup {
                    pairs,
                    q,
                    rot,
                    shift,
                    a: m.cell.a,
                    inv: m.cell.inv,
                    followers: vec![],
                });
                notes.push(format!(
                    "非晶体学对称组 {first} → {}，{size} 个对应位点，初始 RMSD {rmsd:.5} Å",
                    m.atoms[set[0]].key()
                ));
            }
        }
        Ok(copy)
    }
}
