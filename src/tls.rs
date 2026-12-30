//! Translation/libration/screw analysis of an anisotropic rigid group.
//! U = T + A L A' + A S + S' A', A(r)w = w cross r, trace(S) = 0.
//! T and L are symmetric. A length is reported in Å, a rotation in radians.
use crate::{
    crystal::*,
    geometry::{self, Replica},
    lattice::rows,
};
use anyhow::{Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug)]
pub struct Tls {
    pub origin: V,
    pub t: M,
    pub l: M,
    pub s: M,
}

fn a(r: V) -> M {
    M::new(0., r.z, -r.y, -r.z, 0., r.x, r.y, -r.x, 0.)
}
impl Tls {
    fn from_params(origin: V, b: &[f64]) -> Self {
        let mut s = M::zeros();
        for i in 0..8 {
            s[(i / 3, i % 3)] = b[12 + i];
        }
        s[(2, 2)] = -s.trace();
        Self {
            origin,
            t: tensor(b[..6].try_into().unwrap()),
            l: tensor(b[6..12].try_into().unwrap()),
            s,
        }
    }
    pub fn u(&self, x: V) -> M {
        let r = a(x - self.origin);
        let g = r * self.s;
        self.t + r * self.l * r.transpose() + g + g.transpose()
    }
    pub fn shift(&self, o: V) -> Self {
        Self {
            origin: o,
            t: self.u(o),
            s: self.s + self.l * a(o - self.origin).transpose(),
            l: self.l,
        }
    }
    /// At the centre of reaction the screw tensor is symmetric.
    pub fn center(&self) -> Option<Self> {
        let d = self.s - self.s.transpose();
        let b = V::new(d[(1, 2)], d[(2, 0)], d[(0, 1)]);
        let h = (self.l.trace() * M::identity() - self.l).try_inverse()? * b;
        if h.norm() > 1e5 {
            return None;
        }
        Some(self.shift(self.origin + h))
    }
    pub fn principal(&self) -> Value {
        let v = self.l.symmetric_eigen();
        let mut q = v.eigenvectors;
        if q.determinant() < 0. {
            q.column_mut(2).neg_mut()
        }
        let r = q.transpose();
        json!({"origin":self.origin,"axes":rows(q),"T":rows(r*self.t*q),"S":rows(r*self.s*q),"L":rows(r*self.l*q),"rms_deg":v.eigenvalues.map(|x|x.max(0.).sqrt().to_degrees())})
    }
}
pub struct Fit {
    pub tls: Tls,
    pub stats: Value,
    pub predicted: Vec<M>,
}

pub fn fit(m: &Model, sites: &[Replica], off_diagonal_weight: f64) -> Result<Fit> {
    let n = sites.len();
    ensure!(
        (4..=25_000).contains(&n),
        "TLS 需要选取 4 至 25000 个带各向异性位移的原子"
    );
    ensure!(
        off_diagonal_weight > 0. && off_diagonal_weight <= 10.,
        "非对角项权重无效"
    );
    let origin = sites.iter().map(|x| x.pos).sum::<V>() / (n as f64);
    let weight = |i: usize| if i % 6 >= 3 { off_diagonal_weight } else { 1. };
    let mut design = DMatrix::<f64>::zeros(6 * n, 20);
    for j in 0..20 {
        let mut p = [0.; 20];
        p[j] = 1.;
        let b = Tls::from_params(origin, &p);
        for (i, r) in sites.iter().enumerate() {
            for (k, x) in six(b.u(r.pos)).into_iter().enumerate() {
                design[(i * 6 + k, j)] = weight(k) * x;
            }
        }
    }
    let obs = DVector::from_fn(6 * n, |i, _| weight(i) * sites[i / 6].u[i % 6]);
    let svd = design.svd(true, true);
    let max = svd.singular_values.max();
    let min = svd.singular_values.min();
    ensure!(
        min > max * 1e-10,
        "TLS 参数线性相关，请增加空间分布更广的原子"
    );
    let b = svd.solve(&obs, max * 1e-10).map_err(anyhow::Error::msg)?;
    let tls = Tls::from_params(origin, b.as_slice());
    let mut predicted = vec![];
    let mut atoms = vec![];
    let mut error = [0.; 9];
    let mut bad = 0;
    let volume = |t: M| {
        if t.cholesky().is_some() {
            Some(t.determinant().sqrt() * 4. * std::f64::consts::PI / 3.)
        } else {
            None
        }
    };
    for r in sites {
        let u = tensor(r.u);
        let calc = tls.u(r.pos);
        let d = u - calc;
        predicted.push(calc);
        for (j, (&x, y)) in r.u.iter().zip(six(d)).enumerate() {
            error[0] += y.abs();
            error[1] += x.abs();
            error[8] += (weight(j) * y).powi(2)
        }
        error[2] += d.norm_squared();
        error[3] += u.norm_squared();
        let (v, w) = (volume(u), volume(calc));
        if let (Some(v), Some(w)) = (v, w) {
            error[4] += (v - w).abs();
            error[5] += v;
            error[6] += (v - w).powi(2);
            error[7] += v * v;
        } else {
            bad += 1
        }
        atoms.push(json!({"site":r.site,"atom":m.atoms[r.site].key(),"symmetry":r.desc(m)["code"],"U_obs":r.u,"U_tls":six(calc),"delta":six(d),"rms":(d.norm_squared()/9.).sqrt(),"volume_obs":v,"volume_tls":w,"volume_change":v.zip(w).map(|(v,w)|(v-w)/v)}));
    }
    let dof = 6 * n - 20;
    let mse = error[8] / dof as f64;
    let vt = svd.v_t.unwrap();
    let su = (0..20)
        .map(|j| {
            ((0..20)
                .map(|k| (vt[(k, j)] / svd.singular_values[k]).powi(2))
                .sum::<f64>()
                * mse)
                .sqrt()
        })
        .collect::<Vec<_>>();
    let mut corrected = vec![];
    for bond in geometry::edges(m, sites) {
        let (x, y) = (&sites[bond.a], &sites[bond.b]);
        if bond.length < 1e-8 {
            continue;
        }
        let d = (x.pos - y.pos) / bond.length;
        let correction = 0.5 * bond.length * (tls.l.trace() - d.dot(&(tls.l * d)));
        corrected.push(json!({"a":m.atoms[x.site].key(),"b":m.atoms[y.site].key(),"length":bond.length,"correction":correction,"corrected":bond.length+correction}));
    }
    let stats = json!({"count":n,"origin":origin,"T":rows(tls.t),"L":rows(tls.l),"S":rows(tls.s),"principal":tls.center().map(|z|z.principal()),
        "positive_T":tls.t.cholesky().is_some(),"positive_L":tls.l.cholesky().is_some(),"non_positive_volumes":bad,
        "R1":error[0]/error[1],"R2":(error[2]/error[3]).sqrt(),"R1_vol":error[4]/error[5],"R2_vol":(error[6]/error[7]).sqrt(),
        "dof":dof,"sigma":mse.sqrt(),"parameter_su":su,"condition":max/min,"off_diagonal_weight":off_diagonal_weight,
        "components":["11","22","33","12","13","23"],"sites":atoms,"libration_correction":corrected});
    Ok(Fit {
        tls,
        stats,
        predicted,
    })
}

pub fn apply(m: &mut Model, sites: &[Replica], fit: &Fit) -> Result<()> {
    ensure!(
        sites.len() == fit.predicted.len(),
        "TLS 输入与预测数目不一致"
    );
    let mut done = std::collections::BTreeSet::new();
    for (r, &u) in sites.iter().zip(&fit.predicted) {
        ensure!(
            done.insert(r.site),
            "同一位点的多个对称等价原子不能同时写回"
        );
        ensure!(
            u.cholesky().is_some(),
            "{} 的 TLS 张量非正定",
            m.atoms[r.site].key()
        );
        let rot = m.cell.a * m.ops[r.op].inv().r * m.cell.inv;
        let t = rot * u * rot.transpose();
        let x = &mut m.atoms[r.site];
        x.aniso = Some(m.cell.cif_u(t));
        x.u = t.trace() / 3.;
        x.aniso_su = None;
        x.u_su = None;
    }
    Ok(())
}
