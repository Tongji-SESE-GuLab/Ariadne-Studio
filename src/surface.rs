//! Periodic isosurfaces in oblique cells. Each cube is split along its
//! 000–111 diagonal. Opposite faces have identical triangulations.
use crate::{
    crystal::*,
    density::{Grid, idx},
};
use anyhow::{Result, ensure};
use std::fmt::Write;
#[derive(Clone, Copy)]
struct Point {
    p: V,
    n: V,
}
impl Point {
    fn edge(a: &Self, b: &Self, t: f64) -> Self {
        Self {
            p: a.p + (b.p - a.p) * t,
            n: (a.n + (b.n - a.n) * t)
                .try_normalize(1e-12)
                .unwrap_or_default(),
        }
    }
}
#[derive(Default)]
pub struct Mesh {
    pub vertices: Vec<[f32; 6]>,
    pub area: f64,
}
impl Mesh {
    fn face(&mut self, a: Point, mut b: Point, mut c: Point) {
        let g = (b.p - a.p).cross(&(c.p - a.p));
        let area = g.norm() * 0.5;
        if area < 1e-14 {
            return;
        }
        if g.dot(&(a.n + b.n + c.n)) < 0. {
            std::mem::swap(&mut b, &mut c)
        }
        self.area += area;
        for x in [a, b, c] {
            self.vertices
                .push([x.p.x, x.p.y, x.p.z, x.n.x, x.n.y, x.n.z].map(|y| y as f32))
        }
    }
    pub fn bytes(&self) -> Vec<u8> {
        self.vertices
            .iter()
            .flatten()
            .flat_map(|x| x.to_le_bytes())
            .collect()
    }
    pub fn obj(&self) -> String {
        let mut s = String::from("# Ariadne Studio | distances in angstroms\n");
        for &[x, y, z, nx, ny, nz] in &self.vertices {
            writeln!(s, "v {x:.6} {y:.6} {z:.6}\nvn {nx:.6} {ny:.6} {nz:.6}").unwrap()
        }
        for i in (1..=self.vertices.len()).step_by(3) {
            writeln!(s, "f {i}//{i} {0}//{0} {1}//{1}", i + 1, i + 2).unwrap()
        }
        s
    }
}
const TET: [[usize; 4]; 6] = [
    [0, 1, 3, 7],
    [0, 3, 2, 7],
    [0, 2, 6, 7],
    [0, 6, 4, 7],
    [0, 4, 5, 7],
    [0, 5, 1, 7],
];
pub fn contour(m: &Model, g: &Grid, level: f64, bounds: [f64; 6], negative: bool) -> Result<Mesh> {
    ensure!(level.is_finite(), "无效等值面");
    let mut out = Mesh::default();
    let d = g.dims;
    let dim = V::from(d.map(|x| x as f64));
    if level < g.min || level > g.max {
        return Ok(out);
    }
    let mut lo = [0; 3];
    let mut hi = [0; 3];
    let mut total = 1usize;
    for i in 0..3 {
        let l = bounds[i * 2];
        let r = bounds[i * 2 + 1];
        ensure!(
            l >= -1e5 && r <= 1e5 && r > l && r - l <= 15.,
            "等值面的范围无效"
        );
        lo[i] = (l * dim[i]).floor() as i32;
        hi[i] = (r * dim[i]).ceil() as i32;
        total = total.saturating_mul((hi[i] - lo[i]) as usize);
    }
    ensure!(
        total <= 22_000_000,
        "需要计算的区域过大，请缩小范围或增大步长"
    );
    let sign = if negative { -1. } else { 1. };
    let val = |q| sign * (g.values[idx(d, q)] as f64 - level);
    let at = |q: H| {
        let grad = V::from_fn(|k, _| {
            let mut a = q;
            let mut b = q;
            a[k] -= 1;
            b[k] += 1;
            (val(a) - val(b)) * dim[k] * 0.5
        });
        Point {
            p: m.cell.a * v(q).component_div(&dim),
            n: m.cell.inv.transpose() * grad,
        }
    };
    for k in lo[2]..hi[2] {
        for j in lo[1]..hi[1] {
            for i in lo[0]..hi[0] {
                let corners = std::array::from_fn::<_, 8, _>(|l| {
                    [
                        i + (l & 1) as i32,
                        j + ((l >> 1) & 1) as i32,
                        k + ((l >> 2) & 1) as i32,
                    ]
                });
                let values = corners.map(val);
                if values.iter().all(|&x| x >= 0.) || values.iter().all(|&x| x < 0.) {
                    continue;
                }
                let points = corners.map(at);
                let lerp = |a: usize, b: usize| {
                    Point::edge(&points[a], &points[b], values[a] / (values[a] - values[b]))
                };
                for t in TET {
                    let mut pos = [0; 4];
                    let mut neg = [0; 4];
                    let mut n = 0;
                    let mut u = 0;
                    for x in t {
                        if values[x] >= 0. {
                            pos[n] = x;
                            n += 1
                        } else {
                            neg[u] = x;
                            u += 1
                        }
                    }
                    match n {
                        1 | 3 => {
                            if n == 3 {
                                std::mem::swap(&mut neg, &mut pos)
                            }
                            let x = pos[0];
                            out.face(lerp(x, neg[0]), lerp(x, neg[1]), lerp(x, neg[2]));
                        }
                        2 => {
                            let a = lerp(pos[0], neg[0]);
                            let b = lerp(pos[0], neg[1]);
                            let c = lerp(pos[1], neg[1]);
                            let e = lerp(pos[1], neg[0]);
                            out.face(a, b, c);
                            out.face(c, e, a)
                        }
                        _ => (),
                    }
                }
                ensure!(
                    out.vertices.len() < 4_500_000,
                    "表面过于复杂，请提高阈值或增大步长"
                );
            }
        }
    }
    Ok(out)
}
