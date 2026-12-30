//! A ZnX2 node offers two terminals. Their identifiers belong to the
//! asymmetric unit and their vectors are transported with the space group.
use super::*;
use std::f64::consts::PI;
pub const ZN_N: f64 = 2.055;
pub const ARM: f64 = 5.55;
pub const RADIUS: f64 = ARM + ZN_N;

#[derive(Clone)]
pub struct Node {
    pub site: usize,
    pub halides: [Replica; 2],
    pub axes: [V; 2],
    pub alternatives: Vec<usize>,
}
pub fn halide(a: &Atom) -> bool {
    matches!(a.el.as_str(), "Cl" | "Br" | "I")
}
pub fn metal(a: &Atom) -> bool {
    matches!(
        a.el.as_str(),
        "Zn" | "Co" | "Cd" | "Fe" | "Mn" | "Cu" | "Ni"
    )
}
fn axes(x: V, y: V) -> Option<[V; 2]> {
    let (a, b) = (x.normalize(), y.normalize());
    if !(-0.90..0.18).contains(&a.dot(&b)) {
        return None;
    }
    let inward = -(a + b).normalize();
    let normal = a.cross(&b).normalize();
    let (s, c) = 51f64.to_radians().sin_cos();
    Some([inward * c + normal * s, inward * c - normal * s])
}
pub fn nodes(m: &Model, unit: &[Replica]) -> Result<Vec<Node>> {
    let x = unit
        .iter()
        .filter(|r| halide(&m.atoms[r.site]))
        .cloned()
        .collect::<Vec<_>>();
    let mut ids = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| metal(a) && a.occ > 0.)
        .map(|(i, _)| i)
        .collect::<Vec<_>>();
    ids.sort_by(|&a, &b| m.atoms[b].occ.total_cmp(&m.atoms[a].occ).then(a.cmp(&b)));
    ensure!(
        ids.len() <= 1200 && x.len() <= 20000,
        "请使用更小的金属卤化物不对称单元"
    );
    let mut result: Vec<Node> = vec![];
    for i in ids {
        let a = &m.atoms[i];
        let p = m.cell.a * a.p;
        if let Some(prev) = result.iter_mut().find(|n| {
            m.ops
                .iter()
                .any(|g| m.cell.closest(g.apply(m.atoms[n.site].p) - a.p).2 < 0.95)
        }) {
            prev.alternatives.push(i);
            continue;
        }
        let mut dists = vec![];
        geometry::neighbors(m, &x, a.p, 3.05, |b, d| {
            let other = &m.atoms[b.site];
            if other.occ <= 0. || d < 1.75 || d > a.cov() + other.cov() + 0.44 {
                return;
            }
            // Prefer the matching disorder component. Consider an unlabelled
            // or alternate halide only when a complete pair is unavailable.
            let cost = (d - (a.cov() + other.cov())).abs()
                + if a.exclusive(other) { 2. } else { 0. }
                + (1. - other.occ.clamp(0., 1.)) * 0.25;
            dists.push((cost, b))
        });
        dists.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut best = None;
        for (j, (c1, one)) in dists.iter().take(16).enumerate() {
            for (c2, two) in &dists[..j] {
                let Some(axes) = axes(one.pos - p, two.pos - p) else {
                    continue;
                };
                let cost = c1 + c2;
                if best.as_ref().is_none_or(|(v, _)| cost < *v) {
                    best = Some((
                        cost,
                        Node {
                            site: i,
                            halides: [one.clone(), two.clone()],
                            axes,
                            alternatives: vec![],
                        },
                    ));
                }
            }
        }
        if let Some((_, n)) = best {
            result.push(n)
        }
    }
    result.sort_by_key(|x| x.site);
    Ok(result)
}
#[derive(Clone)]
pub struct Triangle {
    pub anchors: [Replica; 3],
    pub slots: [usize; 3],
    pub directions: [V; 3],
    pub centre: V,
    pub rotation: M,
    pub deviation: f64,
    pub cost: f64,
    pub max_angle: f64,
}
pub fn ray(i: usize) -> V {
    let (s, c) = (i as f64 * 2. * PI / 3.).sin_cos();
    V::new(c, s, 0.)
}
fn angular(a: V, b: V) -> f64 {
    a.dot(&b).clamp(-1., 1.).acos().to_degrees()
}
fn fit(
    m: &Model,
    nodes: &[Node],
    idx: &BTreeMap<usize, usize>,
    anchors: [Replica; 3],
    tolerance: f64,
) -> Option<Triangle> {
    let p = anchors.each_ref().map(|a| a.pos);
    let src = [0, 1, 2].map(|k| ray(k) * RADIUS);
    let (rotation, base, deviation) = geometry::best_fit(&src, &p, false).ok()?;
    if deviation > 0.79 * tolerance {
        return None;
    }
    let mut slots = [0; 3];
    let mut directions = [V::zeros(); 3];
    for (k, a) in anchors.iter().enumerate() {
        let id = idx[&a.site];
        let rot = m.cell.a * m.ops[a.op].r * m.cell.inv;
        let axes = nodes[id].axes.map(|v| (rot * v).normalize());
        let dir = (base - p[k]).normalize();
        let which = usize::from(axes[1].dot(&dir) > axes[0].dot(&dir));
        directions[k] = axes[which];
        slots[k] = id * 2 + which;
        if slots[..k].contains(&slots[k]) {
            return None;
        }
    }
    // The center is close to the circumsphere. A weak prior from the
    // halide directions fixes the poorly determined normal component.
    let guide = base
        + (0..3)
            .map(|k| p[k] + directions[k] * RADIUS - base)
            .sum::<V>()
            / 5.;
    let mut centre = base;
    for _ in 0..8 {
        let mut lhs = M::identity() * 0.11;
        let mut rhs = (guide - centre) * 0.11;
        for a in p {
            let e = (centre - a).normalize();
            lhs += e * e.transpose();
            rhs += e * (RADIUS - (centre - a).norm());
        }
        let d = lhs.try_inverse()? * rhs;
        centre += d;
        if d.norm() < 1e-6 {
            break;
        }
    }
    let mut max_angle = 0f64;
    let mut cost = (deviation / 0.38).powi(2);
    for k in 0..3 {
        let angle = angular((centre - p[k]).normalize(), directions[k]);
        max_angle = max_angle.max(angle);
        let delta = (centre - p[k]).norm() - RADIUS;
        cost += ((angle / 10.).powi(2) + (delta / 0.12).powi(2)) / 3.;
    }
    if max_angle > 29. * tolerance || cost > 9. * tolerance * tolerance {
        return None;
    }
    Some(Triangle {
        anchors,
        slots,
        directions,
        centre,
        rotation,
        deviation,
        cost,
        max_angle,
    })
}
fn same(m: &Model, a: V, b: V) -> bool {
    let (x, y) = (m.cell.inv * a, m.cell.inv * b);
    m.ops.iter().any(|o| m.cell.closest(o.apply(x) - y).2 < 0.8)
}
pub fn triangles(m: &Model, nodes: &[Node], unit: &[Replica], tol: f64) -> Result<Vec<Triangle>> {
    let index = nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.site, i))
        .collect::<BTreeMap<_, _>>();
    let metal = unit
        .iter()
        .filter(|a| index.contains_key(&a.site))
        .cloned()
        .collect::<Vec<_>>();
    let radius = 3f64.sqrt() * RADIUS;
    let cutoff = 1.85 * tol;
    let mut candidates: Vec<Triangle> = vec![];
    for node in nodes {
        let a = Replica::new(m, node.site, geometry::identity(m), [0; 3]);
        let mut others = vec![];
        geometry::neighbors(m, &metal, a.frac, radius + cutoff, |r, d| {
            if r.site >= a.site && (d - radius).abs() < cutoff {
                others.push(r)
            }
        });
        ensure!(others.len() < 450, "金属连接候选过多，请减小距离容差");
        for (j, b) in others.iter().enumerate() {
            for c in &others[..j] {
                if ((c.pos - b.pos).norm() - radius).abs() > cutoff {
                    continue;
                }
                let Some(next) = fit(m, nodes, &index, [a.clone(), b.clone(), c.clone()], tol)
                else {
                    continue;
                };
                if let Some(prev) = candidates
                    .iter_mut()
                    .find(|r| same(m, next.centre, r.centre))
                {
                    if next.cost + 1e-6 < prev.cost {
                        *prev = next
                    }
                } else {
                    candidates.push(next)
                }
                ensure!(candidates.len() < 2000, "候选配体超过 2000 个，请减小容差")
            }
        }
    }
    candidates.sort_by(|a, b| a.cost.total_cmp(&b.cost));
    Ok(candidates)
}
/// Each donor slot is occupied at most once. Search small connected
/// conflict sets exactly, prioritizing complete coverage before geometry.
pub fn choose(candidates: &[Triangle], n: usize) -> Vec<usize> {
    let mut by = vec![vec![]; 2 * n];
    for (i, t) in candidates.iter().enumerate() {
        for k in t.slots {
            by[k].push(i)
        }
    }
    let mut pending = (0..candidates.len()).collect::<BTreeSet<_>>();
    let mut selected = vec![];
    while let Some(start) = pending.pop_first() {
        let mut block = vec![start];
        let mut k = 0;
        while k < block.len() {
            for slot in candidates[block[k]].slots {
                for &q in &by[slot] {
                    if pending.remove(&q) {
                        block.push(q)
                    }
                }
            }
            k += 1;
        }
        block.sort_unstable();
        let mut state = Search {
            rows: candidates,
            used: vec![false; 2 * n],
            best: vec![],
            score: f64::INFINITY,
            remaining: 150000,
        };
        state.walk(&block, 0., &mut vec![]);
        selected.extend(state.best);
    }
    selected.sort_unstable();
    selected
}
struct Search<'a> {
    rows: &'a [Triangle],
    used: Vec<bool>,
    best: Vec<usize>,
    score: f64,
    remaining: usize,
}
impl Search<'_> {
    fn walk(&mut self, block: &[usize], cost: f64, chosen: &mut Vec<usize>) {
        if self.remaining == 0 || chosen.len() + block.len() < self.best.len() {
            return;
        }
        self.remaining -= 1;
        if chosen.len() > self.best.len() || chosen.len() == self.best.len() && cost < self.score {
            self.best.clone_from(chosen);
            self.score = cost;
        }
        for (j, &i) in block.iter().enumerate() {
            if self.remaining == 0 || chosen.len() + block.len() - j < self.best.len() {
                break;
            }
            let t = &self.rows[i];
            if t.slots.iter().any(|&x| self.used[x]) {
                continue;
            }
            for x in t.slots {
                self.used[x] = true
            }
            chosen.push(i);
            self.walk(&block[j + 1..], cost + t.cost, chosen);
            chosen.pop();
            for x in t.slots {
                self.used[x] = false
            }
        }
    }
}
