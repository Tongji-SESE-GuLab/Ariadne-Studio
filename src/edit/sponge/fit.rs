//! Fit a tris(4-pyridyl)triazine ligand. The central and terminal rings
//! are constructed in Cartesian space. Each pyridyl arm has its own twist.
use super::{
    net::{Triangle, ZN_N, ray},
    *,
};
use std::f64::consts::PI;

pub struct Position {
    pub el: &'static str,
    pub pos: V,
    pub matched: Option<(Replica, f64)>,
    pub clash: Option<(String, f64)>,
}
pub struct Ligand {
    pub atoms: Vec<Position>,
    pub twists: [f64; 3],
    pub density: Option<f64>,
}
struct Context<'a> {
    m: &'a Model,
    points: Vec<Replica>,
    grid: Option<&'a Grid>,
}
fn circular(x: V, y: V, theta: f64) -> V {
    x * theta.cos() + y * theta.sin()
}

impl Context<'_> {
    fn nearest(&self, point: V, el: &str, limit: f64) -> Option<(&Replica, f64)> {
        let mut best = limit * limit;
        let mut closest = None;
        for a in &self.points {
            if self.m.atoms[a.site].el != el {
                continue;
            }
            let r = (point - a.pos).norm_squared();
            if r < best {
                best = r;
                closest = Some(a)
            }
        }
        closest.map(|q| (q, best.sqrt()))
    }
    fn signal(&self, pos: V) -> f64 {
        self.grid
            .map_or(0., |g| g.sample(self.m.cell.inv * pos) / g.sigma.max(1e-10))
    }
    fn score(&self, p: V, el: &str) -> f64 {
        let mut score = 0.;
        if let Some((_, d)) = self.nearest(p, el, 1.2) {
            score += 7. * (-0.5 * (d / 0.4).powi(2)).exp()
        }
        if self.grid.is_some() {
            score += self.signal(p).clamp(-3., 6.) * 0.6
        }
        score
    }
    fn position(&self, el: &'static str, pos: V) -> Position {
        let matched = self.nearest(pos, el, 0.84).map(|(a, d)| (a.clone(), d));
        let clash = self
            .points
            .iter()
            .filter_map(|a| {
                let x = &self.m.atoms[a.site];
                if x.is_h() || matched.as_ref().is_some_and(|(b, _)| b.site == a.site) {
                    return None;
                }
                let d = (pos - a.pos).norm();
                (d < if net::metal(x) || net::halide(x) {
                    1.72
                } else {
                    1.03
                })
                .then_some((a, d))
            })
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .map(|(a, d)| (self.m.atoms[a.site].key(), d));
        Position {
            el,
            pos,
            matched,
            clash,
        }
    }
    fn core(&self, t: &Triangle) -> (V, M) {
        let mut centre = t.centre;
        let mut rot = t.rotation;
        // The three triazine nitrogens usually persist in a broken ligand.
        // Determine the core frame from the existing sites where possible.
        for _ in 0..3 {
            let mut source = vec![];
            let mut target = vec![];
            for j in 0..6 {
                let local = central(j);
                let p = centre + rot * local;
                if let Some((a, _)) = self.nearest(p, core_element(j), 0.88) {
                    source.push(local);
                    target.push(a.pos);
                }
            }
            if source.len() < 3 {
                break;
            }
            let Ok((r, c, rms)) = geometry::best_fit(&source, &target, false) else {
                break;
            };
            if rms > 0.26
                || (t.centre - c).norm() > 1.1
                || r.column(2).dot(&t.rotation.column(2)) < 0.8
            {
                break;
            }
            centre = c;
            rot = r;
        }
        (centre, rot)
    }
    fn twist(&self, start: V, u: V, n: V) -> (Vec<Position>, f64) {
        let y = n.cross(&u).normalize();
        let z = u.cross(&y);
        let ring = |angle: f64| {
            let side = circular(y, z, angle.to_radians());
            [0, 1, 2, 3, 4, 5].map(|j| {
                let a = j as f64 * PI / 3.;
                let p = start + 1.37 * (u * (1. - a.cos()) + side * a.sin());
                (if j == 3 { "N" } else { "C" }, p)
            })
        };
        let score = |a: f64| {
            ring(a)
                .into_iter()
                .map(|(el, p)| self.score(p, el))
                .sum::<f64>()
                - 0.28 * (a / 75.).powi(2)
        };
        let mut best = (0., score(0.));
        for i in -30..30 {
            let x = i as f64 * 3.;
            let s = score(x);
            if s > best.1 {
                best = (x, s)
            }
        }
        let coarse = best.0;
        for i in -6..=6 {
            let x = coarse + i as f64 * 0.5;
            let s = score(x);
            if s > best.1 {
                best = (x, s)
            }
        }
        (
            ring(best.0)
                .into_iter()
                .map(|(el, p)| self.position(el, p))
                .collect(),
            best.0,
        )
    }
}
fn core_element(j: usize) -> &'static str {
    if j % 2 == 0 { "C" } else { "N" }
}
fn central(j: usize) -> V {
    1.34 * circular(V::x(), V::y(), j as f64 * PI / 3.)
}
impl Ligand {
    pub fn matched(&self) -> usize {
        self.atoms.iter().filter(|p| p.matched.is_some()).count()
    }
    pub fn missing(&self) -> usize {
        self.atoms.len() - self.matched()
    }
    pub fn conflicts(&self) -> usize {
        let mut used = BTreeSet::new();
        self.atoms
            .iter()
            .filter(|p| {
                p.clash.is_some() && p.matched.is_none()
                    || p.matched
                        .as_ref()
                        .is_some_and(|(a, _)| !used.insert(a.site))
            })
            .count()
    }
    pub fn rms(&self) -> Option<f64> {
        let n = self.matched();
        (n > 0).then(|| {
            (self
                .atoms
                .iter()
                .filter_map(|p| p.matched.as_ref().map(|q| q.1 * q.1))
                .sum::<f64>()
                / n as f64)
                .sqrt()
        })
    }
    pub fn fit(m: &Model, unit: &[Replica], t: &Triangle, grid: Option<&Grid>) -> Self {
        let frac = m.cell.inv * t.centre;
        let mut points = vec![];
        for a in unit {
            m.cell.within(a.frac - frac, 8.35, |shift, _, _| {
                let step = std::array::from_fn(|k| shift[k] + a.shift[k]);
                points.push(Replica::new(m, a.site, a.op, step))
            })
        }
        let env = Context { m, points, grid };
        let (centre, rot) = env.core(t);
        let mut atoms = (0..6)
            .map(|j| env.position(core_element(j), centre + rot * central(j)))
            .collect::<Vec<_>>();
        let mut twists = [0.; 3];
        for (k, twist) in twists.iter_mut().enumerate() {
            let anchor = t.anchors[k].pos;
            let base = centre + rot * ray(k) * 1.34;
            let target = anchor
                + ((centre - anchor).normalize() * 0.6 + t.directions[k] * 0.4).normalize() * ZN_N;
            let end = env
                .nearest(target, "N", 0.88)
                .filter(|(n, _)| ((n.pos - anchor).norm() - ZN_N).abs() < 0.48)
                .map_or(target, |(n, _)| n.pos);
            let u = (end - base).normalize();
            let start = base + u * 1.47;
            let (mut arm, v) = env.twist(start, u, rot * V::z());
            atoms.append(&mut arm);
            *twist = v;
        }
        let density = grid.and_then(|_| {
            let mut sum = 0.;
            let mut count = 0;
            for p in atoms.iter().filter(|p| p.matched.is_none()) {
                sum += env.signal(p.pos);
                count += 1
            }
            (count > 0).then(|| sum / count as f64)
        });
        Self {
            atoms,
            twists,
            density,
        }
    }
}
