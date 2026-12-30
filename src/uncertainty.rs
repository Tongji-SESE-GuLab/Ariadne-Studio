//! First-order uncertainty propagation through the ellipsoidal metric.
//! An ASU coordinate that occurs multiple times in an image contributes one
//! derivative, equal to the sum of its symmetry-transformed derivatives.
use crate::{
    crystal::*,
    geometry::{self, Replica},
};
use std::collections::BTreeMap;

pub fn method(m: &Model) -> &'static str {
    if m.xyz_cov.is_some() {
        "coordinate_covariance"
    } else if m.atoms.iter().any(|a| a.sigma.is_some()) {
        "marginal_su"
    } else if m.cell_su().iter().any(|&v| v > 0.) {
        "cell_su_only"
    } else {
        "unavailable"
    }
}

pub struct GeometrySu<'a> {
    m: &'a Model,
    cell_terms: Vec<(M, M, f64)>,
}
impl<'a> GeometrySu<'a> {
    pub fn new(m: &'a Model) -> Self {
        let mut cell_terms = Vec::new();
        let sig = m.cell_su();
        if sig.iter().any(|e| *e > 0.) {
            let mut tied = [0, 1, 2, 3, 4, 5];
            // A rotation carrying an entire direct lattice axis onto another
            // imposes a single lattice parameter. Rhombohedral axes also
            // share a single angle.
            for op in &m.ops {
                for i in 0..3 {
                    for j in 0..i {
                        let dir = op.r.column(i).map(f64::abs);
                        if (dir - M::identity().column(j)).norm() < 1e-7
                            && (m.cell.params[i] - m.cell.params[j]).abs() < 1e-6
                        {
                            tied[i] = tied[j]
                        }
                    }
                }
            }
            if tied[..3] == [0, 0, 0]
                && (m.cell.params[3] - m.cell.params[4]).abs() < 1e-6
                && (m.cell.params[4] - m.cell.params[5]).abs() < 1e-6
            {
                tied[4] = 3;
                tied[5] = 3
            }
            for k in 0..6 {
                if tied[k] != k {
                    continue;
                }
                let mut plus = m.cell.params;
                let mut minus = plus;
                let h = 1e-5;
                let mut su = 0.0_f64;
                for j in 0..6 {
                    if tied[j] == k {
                        plus[j] += h;
                        minus[j] -= h;
                        su = su.max(sig[j])
                    }
                }
                if su > 0.
                    && let (Ok(a), Ok(b)) = (Cell::new(plus), Cell::new(minus))
                {
                    cell_terms.push((a.a, b.a, su / (2. * h)));
                }
            }
        }
        Self { m, cell_terms }
    }
    pub fn volume(&self) -> Option<f64> {
        let v = self
            .cell_terms
            .iter()
            .map(|(a, b, k)| ((a.determinant() - b.determinant()) * k).powi(2))
            .sum::<f64>();
        (v > 1e-25).then(|| v.sqrt())
    }
    pub fn measure(&self, atoms: &[&Replica]) -> Option<f64> {
        let points = atoms
            .iter()
            .map(|a| (a.site, self.m.ops[a.op].r, a.frac))
            .collect::<Vec<_>>();
        self.calculate(&points)
    }
    pub fn calculate(&self, points: &[(usize, M, V)]) -> Option<f64> {
        if self.m.xyz_cov.is_none() && points.iter().any(|p| self.m.atoms[p.0].sigma.is_none()) {
            return None;
        }
        self.scalar(points, points.len() == 4, |q| {
            let value = geometry::measure(q).ok()?.0;
            if q.len() == 3 && value.to_radians().sin().abs() < 1e-8 {
                return None;
            }
            Some(value)
        })
    }
    /// A scalar evaluated in Cartesian coordinates. Each occurrence of a site
    /// shares the parameters of its parent, including symmetry rotations.
    pub fn scalar(
        &self,
        points: &[(usize, M, V)],
        periodic_deg: bool,
        measure: impl Fn(&[V]) -> Option<f64>,
    ) -> Option<f64> {
        let m = self.m;
        let missing = m.xyz_cov.is_none() && points.iter().any(|p| m.atoms[p.0].sigma.is_none());
        if missing
            && (self.cell_terms.is_empty() || points.iter().any(|p| m.atoms[p.0].sigma.is_some()))
        {
            return None;
        }
        let xyz = points.iter().map(|x| m.cell.a * x.2).collect::<Vec<_>>();
        measure(&xyz)?;
        let diff = |a: f64, b: f64| {
            if periodic_deg {
                (a - b + 180.).rem_euclid(360.) - 180.
            } else {
                a - b
            }
        };
        let mut grad = BTreeMap::new();
        for (i, (idx, r, _)) in points.iter().enumerate() {
            if missing {
                break;
            }
            for k in 0..3 {
                let h = 1e-6 / m.cell.params[k];
                let dx = m.cell.a * r.column(k) * h;
                let mut q = xyz.clone();
                q[i] += dx;
                let plus = measure(&q)?;
                q[i] -= dx * 2.;
                let minus = measure(&q)?;
                *grad.entry(3 * idx + k).or_insert(0.) += diff(plus, minus) / (2. * h);
            }
        }
        let mut var = 0.;
        if let Some(c) = &m.xyz_cov {
            for (&i, &g) in &grad {
                for (&j, &t) in &grad {
                    let row = i.max(j);
                    let col = i.min(j);
                    var += g * t * c.get(row * (row + 1) / 2 + col)?;
                }
            }
        } else {
            for (&i, &g) in &grad {
                var += (g * m.atoms[i / 3].sigma?[i % 3]).powi(2)
            }
        }
        for (a, b, k) in &self.cell_terms {
            let model = |a: &M| measure(&points.iter().map(|q| a * q.2).collect::<Vec<_>>());
            var += (diff(model(a)?, model(b)?) * k).powi(2);
        }
        (var.is_finite() && var > 1e-22).then(|| var.sqrt())
    }
}
