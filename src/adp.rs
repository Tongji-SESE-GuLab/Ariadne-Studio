//! Atomic displacements. The probability surface is xᵀ Ucart⁻¹ x = χ²₃(p).
use crate::crystal::*;
use serde_json::{Value, json};

// Lower incomplete gamma series for shape 3/2. In the UI p <= 99.99%.
fn enclosed(r: f64) -> f64 {
    let x = 0.5 * r * r;
    let mut term = 2.0 / 3.0;
    let mut sum = term;
    for i in 1..160 {
        term *= x / (1.5 + i as f64);
        sum += term;
        if term < sum * 1e-16 {
            break;
        }
    }
    (2. / std::f64::consts::PI.sqrt()) * x * x.sqrt() * (-x).exp() * sum
}
pub fn factor(percent: f64) -> f64 {
    let (mut lo, mut hi) = (0., 7.);
    for _ in 0..52 {
        let r = (lo + hi) * 0.5;
        if enclosed(r) < percent / 100. {
            lo = r
        } else {
            hi = r
        }
    }
    (lo + hi) / 2.
}

/// Jacobi rotations avoid loss of precision for nearly equal displacements.
pub fn eigensystem(u: M) -> ([f64; 3], [V; 3]) {
    let mut m = u;
    let mut q = M::identity();
    let scale = m.amax();
    for _ in 0..32 {
        let (i, j) = [(0, 1), (0, 2), (1, 2)]
            .into_iter()
            .max_by(|&a, &b| m[a].abs().total_cmp(&m[b].abs()))
            .unwrap();
        if m[(i, j)].abs() <= scale * f64::EPSILON {
            break;
        }
        let (s, c) = (0.5 * (2. * m[(i, j)]).atan2(m[(j, j)] - m[(i, i)])).sin_cos();
        let mut g = M::identity();
        g[(i, i)] = c;
        g[(j, j)] = c;
        g[(i, j)] = s;
        g[(j, i)] = -s;
        q *= g;
        m = g.transpose() * m * g;
        m[(i, j)] = 0.;
        m[(j, i)] = 0.;
    }
    let mut indices = [0, 1, 2];
    indices.sort_by(|&i, &j| m[(j, j)].total_cmp(&m[(i, i)]));
    (
        indices.map(|i| m[(i, i)]),
        indices.map(|i| q.column(i).into_owned()),
    )
}

pub fn describe(m: &Model, i: usize, p: f64, k: f64) -> Value {
    let a = &m.atoms[i];
    let u = a.u_cart(&m.cell);
    let (lambda, axes) = eigensystem(u);
    let pd = lambda[2] > 0.;
    let rms = lambda.map(|v| (v > 0.).then(|| v.sqrt()));
    let ueq = u.trace() / 3.;
    json!({"site":i,"atom":a.key(),"element":a.el,"frac":a.p,"cart":m.cell.a*a.p,"occ":a.occ,"u":a.u,
        "Uij":a.aniso,"Uij_su":a.aniso_su,"Ucart":six(u),"Ueq":ueq,"Ueq_su":a.u_su,
        "Beq":8.*std::f64::consts::PI.powi(2)*ueq,"eigenvalues":lambda,
        "principal_axes":M::from_columns(&axes),"rms":rms,"npd":!pd,
        "rms_ratio":pd.then(||(lambda[0]/lambda[2]).sqrt()),
        "percent":p,"semiaxes":pd.then(||lambda.map(|v|v.sqrt()*k)),
        "mult":m.mult(a.p),"part":a.part,"afix":a.afix,"peak":a.peak})
}
