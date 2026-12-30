//! Primitive bases and Niggli reduction in the direct lattice. The columns
//! of T are the reduced basis in the input cell, h' = T^T h and x' = T^-1 x.
use crate::crystal::*;
use anyhow::{Result, bail, ensure};
use serde_json::{Value, json};

pub fn primitive(symbol: char) -> Result<M> {
    Ok(match symbol.to_ascii_uppercase() {
        'P' => M::identity(),
        'A' => M::new(2., 0., 0., 0., 1., -1., 0., 1., 1.) / 2.,
        'B' => M::new(1., 0., -1., 0., 2., 0., 1., 0., 1.) / 2.,
        'C' => M::new(1., -1., 0., 1., 1., 0., 0., 0., 2.) / 2.,
        'I' => M::new(-1., 1., 1., 1., -1., 1., 1., 1., -1.) / 2.,
        'F' => M::new(0., 1., 1., 1., 0., 1., 1., 1., 0.) / 2.,
        'H' | 'R' => M::new(2., -1., -1., 1., 1., -2., 1., 1., 1.) / 3.,
        _ => bail!("点阵类型应为 P, A, B, C, I, F 或 R"),
    })
}
pub fn centering(m: &Model) -> char {
    let (lat, _) = crate::io::shelx::lattice(&m.ops);
    [' ', 'P', 'I', 'R', 'F', 'A', 'B', 'C'][lat.unsigned_abs() as usize]
}
fn step(a: M, eps: f64) -> Option<M> {
    let g = a.transpose() * a;
    let [a, b, c, x, y, z] = [
        g[(0, 0)],
        g[(1, 1)],
        g[(2, 2)],
        2. * g[(1, 2)],
        2. * g[(0, 2)],
        2. * g[(0, 1)],
    ];
    let lt = |v: f64, w: f64| v < w - eps;
    let eq = |v: f64, w: f64| (v - w).abs() <= eps;
    if lt(b, a) || eq(b, a) && lt(y.abs(), x.abs()) {
        return Some(M::new(0., -1., 0., -1., 0., 0., 0., 0., -1.));
    }
    if lt(c, b) || eq(b, c) && lt(z.abs(), y.abs()) {
        return Some(M::new(-1., 0., 0., 0., 0., -1., 0., -1., 0.));
    }
    let positive = x * y * z > 0. && [x, y, z].iter().all(|q| q.abs() > eps);
    for [i, j, k] in [[1., 1., 1.], [1., -1., -1.], [-1., 1., -1.], [-1., -1., 1.]] {
        let ok = [j * k * x, i * k * y, i * j * z]
            .iter()
            .all(|&x| if positive { x > eps } else { x <= eps });
        if ok {
            if i < 0. || j < 0. || k < 0. {
                return Some(M::from_diagonal(&V::new(i, j, k)));
            }
            break;
        }
    }
    let mut s = M::identity();
    if lt(b, x.abs()) || eq(b, x) && lt(2. * y, z) || eq(-b, x) && lt(z, 0.) {
        s[(1, 2)] = -x.signum();
        return Some(s);
    }
    if lt(a, y.abs()) || eq(a, y) && lt(2. * x, z) || eq(-a, y) && lt(z, 0.) {
        s[(0, 2)] = -y.signum();
        return Some(s);
    }
    if lt(a, z.abs()) || eq(a, z) && lt(2. * x, y) || eq(-a, z) && lt(y, 0.) {
        s[(0, 1)] = -z.signum();
        return Some(s);
    }
    let sum = a + b + x + y + z;
    if lt(sum, 0.) || eq(sum, 0.) && lt(0., 2. * (a + y) + z) {
        s[(0, 2)] = 1.;
        s[(1, 2)] = 1.;
        return Some(s);
    }
    None
}
pub struct Reduction {
    pub cell: Cell,
    pub basis: M,
    pub cycles: usize,
    pub lattice: char,
}
pub fn rows(m: M) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| m[(i, j)]))
}
impl Reduction {
    pub fn info(&self) -> Value {
        json!({"cell":self.cell.params,"volume":self.cell.volume,"lattice":self.lattice.to_string(),
            "direct":rows(self.basis),"reindex":rows(self.basis.transpose()),"cycles":self.cycles})
    }
}
pub fn reduce(c: &Cell, lattice: char) -> Result<Reduction> {
    let mut t = primitive(lattice)?;
    let v = c.volume * t.determinant();
    let tol = v.powf(2. / 3.) * 1e-10;
    for cycles in 0..1000 {
        let Some(next) = step(c.a * t, tol) else {
            let cell = Cell::from_matrix(c.a * t)?;
            ensure!((cell.volume - v).abs() < 1e-6 * v, "晶胞体积不守恒");
            return Ok(Reduction {
                cell,
                basis: t,
                cycles,
                lattice,
            });
        };
        t *= next;
    }
    bail!("Niggli 约化未收敛，请检查输入晶胞")
}
