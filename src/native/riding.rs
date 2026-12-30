//! Nonlinear rotating riding groups. Parallel transport keeps the cone angle
//! fixed when the bond acting as the rotation axis tilts. The Jacobian is
//! renewed at each accepted step of the nonlinear least squares.
use super::params::{Point, Site, Vars};
use crate::{crystal::*, geometry};
use nalgebra::{DVector, Rotation3, Unit};
use std::collections::BTreeMap;

#[derive(Clone)]
pub struct Rotor {
    pivot: usize,
    anchor: usize,
    symmetry: Op,
    group: Vec<usize>,
    basis: M,
    inv: M,
    pub angle: Option<usize>,
    length: Option<usize>,
}
impl Rotor {
    fn axis(&self, p: &Point) -> V {
        self.basis * (p.positions[self.pivot] - self.symmetry.apply(p.positions[self.anchor]))
    }
    fn vec(&self, p: &Point, i: usize) -> V {
        self.basis * (p.positions[i] - p.positions[self.pivot])
    }
    pub fn step(&self, from: &Point, to: &mut Point, dx: &DVector<f64>, scale: f64) {
        let a = self.axis(from);
        let b = self.axis(to);
        let old = a.normalize();
        let new = b.normalize();
        let cross = old.cross(&new);
        let dot = old.dot(&new);
        // Rodrigues formula in terms of sin and cos avoids acos near 1.
        let align =
            |r: V| r + cross.cross(&r) + cross.cross(&cross.cross(&r)) / (1. + dot).max(1e-12);
        let twist = self.angle.map_or_else(Rotation3::identity, |j| {
            Rotation3::from_axis_angle(&Unit::new_normalize(b), scale * dx[j])
        });
        let dr = self.length.map_or(0., |j| dx[j] * scale);
        for &i in &self.group {
            let r = self.vec(from, i);
            to.positions[i] =
                to.positions[self.pivot] + self.inv * (twist * align(r + dr * r.normalize()))
        }
    }
    pub fn jacobian(&self, p: &Point, sites: &mut [Site]) {
        let pivot = sites[self.pivot].xyz.clone();
        let axis = self.axis(p);
        let n = axis.normalize();
        let mut angular = BTreeMap::<usize, V>::new();
        for &(j, d) in &pivot {
            *angular.entry(j).or_default() += n.cross(&(self.basis * d)) / axis.norm()
        }
        for &(j, d) in &sites[self.anchor].xyz {
            *angular.entry(j).or_default() -=
                n.cross(&(self.basis * self.symmetry.r * d)) / axis.norm()
        }
        if let Some(j) = self.angle {
            angular.insert(j, n);
        }
        for &i in &self.group {
            let r = self.vec(p, i);
            let mut dp = BTreeMap::<usize, V>::new();
            for &(j, d) in &pivot {
                *dp.entry(j).or_default() += d
            }
            for (&j, w) in &angular {
                *dp.entry(j).or_default() += self.inv * w.cross(&r)
            }
            if let Some(j) = self.length {
                dp.insert(j, self.inv * r.normalize());
            }
            sites[i].xyz = dp.into_iter().collect()
        }
    }
    pub fn period(&self) -> f64 {
        std::f64::consts::TAU / self.group.len() as f64
    }
}
impl Vars {
    pub(super) fn riding_groups(
        &mut self,
        m: &Model,
        p: &Point,
        pairs: &[(usize, usize)],
        notes: &mut Vec<String>,
    ) {
        let mut by_parent = BTreeMap::<usize, Vec<usize>>::new();
        for &(i, pivot) in pairs {
            let a = &m.atoms[i];
            if matches!(a.afix % 10, 4 | 7 | 8) && !a.fixed[..3].iter().any(|x| *x) {
                by_parent.entry(pivot).or_default().push(i)
            }
        }
        if by_parent.is_empty() {
            return;
        }
        let cell = geometry::unit_sites(m);
        for (pivot, group) in by_parent {
            let a = &m.atoms[pivot];
            let code = m.atoms[group[0]].afix;
            let mut axes = vec![];
            geometry::neighbors(m, &cell, a.p, 3., |r, d| {
                if !m.atoms[r.site].is_h() && geometry::bonded_to(m, pivot, &r, d) {
                    axes.push((r, d))
                }
            });
            axes.sort_by(|a, b| a.1.total_cmp(&b.1));
            let Some((r, _)) = axes.first() else {
                notes.push(format!("{} 缺少 AFIX 旋转轴，按平移骑乘处理", a.key()));
                continue;
            };
            let anchor = r.site;
            let mut symmetry = m.ops[r.op].clone();
            symmetry.t += v(r.shift);
            let angle = matches!(code % 10, 7 | 8)
                .then(|| self.add(format!("{}.torsion_rad", a.key()), 0.45));
            let length = matches!(code % 10, 4 | 8)
                .then(|| self.add(format!("{}.XH_length", a.key()), 0.05));
            let rotor = Rotor {
                pivot,
                anchor,
                symmetry,
                group,
                basis: m.cell.a,
                inv: m.cell.inv,
                angle,
                length,
            };
            rotor.jacobian(p, &mut self.sites);
            self.rotors.push(rotor);
        }
        if !self.rotors.is_empty() {
            notes.push(format!(
                "{} 组 AFIX 的旋转角或键长参与精修",
                self.rotors.len()
            ))
        }
    }
    pub fn update_jacobian(&mut self, p: &Point) {
        for g in &self.bodies {
            g.jacobian(p, &mut self.sites)
        }
        for g in &self.copies {
            g.jacobian(p, &mut self.sites)
        }
        for g in &self.rotors {
            g.jacobian(p, &mut self.sites)
        }
        for g in &self.geometries {
            g.jacobian(p, &mut self.sites)
        }
        for g in &self.sharing {
            g.jacobian(p, &mut self.sites)
        }
    }
}

/// AFIX 13/23/43/163 follow the angular bisector of the current heavy-atom
/// bonds. For CH₂, keep the input H-C-H angle and update the unit normal.
#[derive(Clone)]
pub struct GeometryGroup {
    pivot: usize,
    anchors: Vec<(usize, Op)>,
    children: Vec<(usize, f64, f64)>,
    basis: M,
    inv: M,
}
fn unit_and_derivative(x: V, dx: V) -> (V, V) {
    let len = x.norm().max(1e-12);
    let u = x / len;
    (u, (dx - u.dot(&dx) * u) / len)
}
impl GeometryGroup {
    fn frame(&self, p: &Point, pivot_d: V, anchors: &[V; 3]) -> (V, V, V, V) {
        let mut sum = V::zeros();
        let mut delta = V::zeros();
        let mut e = [V::zeros(); 2];
        let mut de = e;
        for (k, (j, op)) in self.anchors.iter().enumerate() {
            let r = self.basis * (op.apply(p.positions[*j]) - p.positions[self.pivot]);
            let dv = self.basis * (op.r * anchors[k] - pivot_d);
            let (u, du) = unit_and_derivative(r, dv);
            if k < 2 {
                e[k] = u;
                de[k] = du
            }
            sum += u;
            delta += du;
        }
        let (v, dv) = unit_and_derivative(-sum, -delta);
        let (z, dz) =
            unit_and_derivative(e[0].cross(&e[1]), de[0].cross(&e[1]) + e[0].cross(&de[1]));
        (v, z, dv, dz)
    }
    pub fn step(&self, p: &mut Point) {
        let (v, z, _, _) = self.frame(p, V::zeros(), &[V::zeros(); 3]);
        for &(i, a, b) in &self.children {
            p.positions[i] = p.positions[self.pivot] + self.inv * (v * a + z * b)
        }
    }
    pub fn jacobian(&self, p: &Point, sites: &mut [Site]) {
        let mut terms = BTreeMap::<usize, (V, [V; 3])>::new();
        for &(j, u) in &sites[self.pivot].xyz {
            terms.entry(j).or_default().0 += u
        }
        for (k, (i, _)) in self.anchors.iter().enumerate() {
            for &(j, u) in &sites[*i].xyz {
                terms.entry(j).or_default().1[k] += u
            }
        }
        for &(i, _, _) in &self.children {
            sites[i].xyz.clear()
        }
        for (j, (dp, du)) in terms {
            let (_, _, dv, dz) = self.frame(p, dp, &du);
            for &(i, a, b) in &self.children {
                sites[i].xyz.push((j, dp + self.inv * (dv * a + dz * b)));
            }
        }
    }
}
impl Vars {
    pub(super) fn geometry_groups(
        &mut self,
        m: &Model,
        p: &mut Point,
        pairs: &[(usize, usize)],
        notes: &mut Vec<String>,
    ) {
        let mut groups = BTreeMap::<usize, Vec<usize>>::new();
        for &(i, j) in pairs {
            let a = &m.atoms[i];
            if matches!(a.afix, 13 | 23 | 43 | 163)
                && !a.fixed[..3].iter().any(|x| *x)
                && a.coord_code.iter().all(Option::is_none)
            {
                groups.entry(j).or_default().push(i)
            }
        }
        if groups.is_empty() {
            return;
        }
        let cell = geometry::unit_sites(m);
        for (pivot, children) in groups {
            let code = m.atoms[children[0]].afix;
            let n = match code {
                13 => 3,
                23 | 43 => 2,
                163 => 1,
                _ => continue,
            };
            if children.len() != if code == 23 { 2 } else { 1 }
                || !children.iter().all(|&i| m.atoms[i].afix == code)
            {
                continue;
            }
            let mut anchors = vec![];
            geometry::neighbors(m, &cell, m.atoms[pivot].p, 2.7, |r, d| {
                if !m.atoms[r.site].is_h() && geometry::bonded_to(m, pivot, &r, d) {
                    let mut op = m.ops[r.op].clone();
                    op.t += v(r.shift);
                    anchors.push((r.site, op))
                }
            });
            if anchors.len() != n {
                continue;
            }
            let mut group = GeometryGroup {
                pivot,
                anchors,
                children: vec![],
                basis: m.cell.a,
                inv: m.cell.inv,
            };
            let (v, z, _, _) = group.frame(p, V::zeros(), &[V::zeros(); 3]);
            if v.norm_squared() < 0.99 || code == 23 && z.norm_squared() < 0.99 {
                continue;
            }
            let vectors = children
                .iter()
                .map(|&i| m.cell.a * (p.positions[i] - p.positions[pivot]))
                .collect::<Vec<_>>();
            if vectors.iter().any(|u| !(0.35..=1.8).contains(&u.norm())) {
                continue;
            }
            let (s, c) = if code == 23 {
                let angle = vectors[0].angle(&vectors[1]);
                if !(1.2..=2.55).contains(&angle) {
                    continue;
                }
                (0.5 * angle).sin_cos()
            } else {
                (0., 1.)
            };
            let sign = vectors[0].dot(&z).signum();
            for (k, &i) in children.iter().enumerate() {
                let len = vectors[k].norm();
                group
                    .children
                    .push((i, c * len, s * len * if k == 0 { sign } else { -sign }));
            }
            group.step(p);
            group.jacobian(p, &mut self.sites);
            self.geometries.push(group)
        }
        if !self.geometries.is_empty() {
            notes.push(format!(
                "{} 组 AFIX 随相邻键方向更新",
                self.geometries.len()
            ))
        }
    }
}
