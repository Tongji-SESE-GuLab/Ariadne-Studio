//! Exact element-coloured connectivity matching, followed by least-squares
//! superposition. Permutations of equivalent sites are scored in Cartesian
//! space. Pairwise distance discrepancies give a rotation-independent bound.
use crate::{crystal::*, geometry};
use anyhow::{Context, Result, bail, ensure};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone)]
pub struct Alignment {
    pub target: Vec<usize>,
    pub source: Vec<usize>,
    pub rotation: M,
    pub offset: V,
    pub rmsd: f64,
    pub distances: Vec<f64>,
    pub visited: usize,
    pub truncated: bool,
}
#[derive(Clone, Copy, Default)]
pub struct Options {
    pub mass: bool,
    pub mirror: bool,
    pub skip_h: bool,
    pub ignore_element: bool,
}
impl Options {
    pub fn new(args: &[&str]) -> Self {
        Self {
            mass: args.contains(&"-w"),
            mirror: args.contains(&"-i"),
            skip_h: args.contains(&"-h"),
            ignore_element: args.contains(&"-any"),
        }
    }
}

pub fn fit(a: &Model, b: &Model, ia: &[usize], ib: &[usize], o: Options) -> Result<Alignment> {
    ensure!(
        ia.len() == ib.len() && ia.len() >= 3,
        "叠合需要两组各至少三个对应点"
    );
    let p = ia
        .iter()
        .map(|&i| a.cell.a * a.atoms[i].p)
        .collect::<Vec<_>>();
    let q = ib
        .iter()
        .map(|&i| b.cell.a * b.atoms[i].p)
        .collect::<Vec<_>>();
    let w = ia
        .iter()
        .map(|&i| {
            if o.mass {
                a.atoms[i].elem().map_or(1., |x| x.mass)
            } else {
                1.
            }
        })
        .collect::<Vec<_>>();
    let total = w.iter().sum::<f64>();
    let mean = |x: &[V]| x.iter().zip(&w).map(|(v, &w)| v * w).sum::<V>() / total;
    let (cp, cq) = (mean(&p), mean(&q));
    let c = q
        .iter()
        .zip(&p)
        .zip(&w)
        .map(|((y, x), w)| (y - cq) * (x - cp).transpose() * *w)
        .sum::<M>();
    let svd = c.svd(true, true);
    ensure!(svd.singular_values[1] > 1e-11, "叠合的对应点共线");
    let u = svd.u.unwrap();
    let v = svd.v_t.unwrap().transpose();
    let mut s = M::identity();
    if !o.mirror && (v * u.transpose()).determinant() < 0. {
        s[(2, 2)] = -1.
    }
    let rotation = v * s * u.transpose();
    let offset = cp - rotation * cq;
    let distances = p
        .iter()
        .zip(&q)
        .map(|(x, y)| (rotation * y + offset - x).norm())
        .collect::<Vec<_>>();
    let rmsd = (distances.iter().zip(w).map(|(d, w)| d * d * w).sum::<f64>() / total).sqrt();
    Ok(Alignment {
        target: ia.to_vec(),
        source: ib.to_vec(),
        rotation,
        offset,
        rmsd,
        distances,
        visited: 1,
        truncated: false,
    })
}

pub fn fragments(m: &Model, opt: Options) -> Vec<Vec<usize>> {
    let bonds = geometry::edges(m, &geometry::base(m));
    let labels = geometry::components(m.atoms.len(), &bonds);
    let mut by = BTreeMap::<usize, Vec<usize>>::new();
    for (i, a) in m.atoms.iter().enumerate() {
        if !a.is_q() && !(opt.skip_h && a.is_h()) {
            by.entry(labels[i]).or_default().push(i)
        }
    }
    let mut groups = by.into_values().collect::<Vec<_>>();
    groups.sort_by_key(|x| std::cmp::Reverse(x.len()));
    groups
}

struct Graph<'a> {
    model: &'a Model,
    ids: Vec<usize>,
    points: Vec<V>,
    edges: Vec<BTreeSet<usize>>,
    colour: Vec<usize>,
    signature: Vec<Vec<f64>>,
}
impl<'a> Graph<'a> {
    fn new(m: &'a Model, ids: &[usize], o: Options) -> Self {
        let mut edges = vec![BTreeSet::new(); ids.len()];
        let local = ids
            .iter()
            .enumerate()
            .map(|(i, &id)| (id, i))
            .collect::<BTreeMap<_, _>>();
        for (x, y) in geometry::direct_bonds(m) {
            if let (Some(&i), Some(&j)) = (local.get(&x), local.get(&y)) {
                edges[i].insert(j);
                edges[j].insert(i);
            }
        }
        let points = ids
            .iter()
            .map(|&i| m.cell.a * m.atoms[i].p)
            .collect::<Vec<V>>();
        let colour = ids
            .iter()
            .map(|&i| {
                if o.ignore_element {
                    0
                } else {
                    m.atoms[i].z() as usize
                }
            })
            .collect();
        let signature = points
            .iter()
            .map(|p| {
                let mut d = points.iter().map(|q| (p - q).norm()).collect::<Vec<_>>();
                d.sort_by(f64::total_cmp);
                d
            })
            .collect();
        Self {
            model: m,
            ids: ids.to_vec(),
            edges,
            points,
            colour,
            signature,
        }
    }
    fn refine(&mut self, keys: &mut BTreeMap<(usize, Vec<usize>), usize>) {
        self.colour = self
            .edges
            .iter()
            .enumerate()
            .map(|(k, adj)| {
                let mut v = adj.iter().map(|&j| self.colour[j]).collect::<Vec<_>>();
                v.sort_unstable();
                let n = keys.len();
                *keys.entry((self.colour[k], v)).or_insert(n)
            })
            .collect()
    }
}
struct Search<'a> {
    a: Graph<'a>,
    b: Graph<'a>,
    options: Options,
    order: Vec<usize>,
    candidates: Vec<Vec<usize>>,
    map: Vec<Option<usize>>,
    used: Vec<bool>,
    best: Option<Alignment>,
    visited: usize,
    limit: usize,
}
impl Search<'_> {
    fn visit(&mut self, k: usize, error: f64) {
        if self.visited >= self.limit || self.best.as_ref().is_some_and(|v| v.rmsd < 1e-10) {
            return;
        }
        self.visited += 1;
        if k == self.order.len() {
            let matched = self
                .map
                .iter()
                .map(|i| self.b.ids[i.unwrap()])
                .collect::<Vec<_>>();
            if let Ok(fit) = fit(
                self.a.model,
                self.b.model,
                &self.a.ids,
                &matched,
                self.options,
            ) && self.best.as_ref().is_none_or(|v| fit.rmsd < v.rmsd)
            {
                self.best = Some(fit)
            }
            return;
        }
        let i = self.order[k];
        for index in 0..self.candidates[i].len() {
            let j = self.candidates[i][index];
            if self.used[j] {
                continue;
            }
            let mut cost = error;
            let mut valid = true;
            for &ii in &self.order[..k] {
                let jj = self.map[ii].unwrap();
                if self.a.edges[i].contains(&ii) != self.b.edges[j].contains(&jj) {
                    valid = false;
                    break;
                }
                let da = (self.a.points[i] - self.a.points[ii]).norm();
                let db = (self.b.points[j] - self.b.points[jj]).norm();
                cost += (da - db).powi(2);
            }
            if !valid {
                continue;
            }
            // Sum of squared pair differences ≤ n times the residual sum of squares.
            if !self.options.mass
                && self
                    .best
                    .as_ref()
                    .is_some_and(|v| cost > (v.rmsd * self.map.len() as f64).powi(2))
            {
                continue;
            }
            self.used[j] = true;
            self.map[i] = Some(j);
            self.visit(k + 1, cost);
            self.used[j] = false;
            self.map[i] = None;
            if self.visited >= self.limit {
                break;
            }
        }
    }
}

pub fn equivalent(
    a: &Model,
    b: &Model,
    ia: &[usize],
    ib: &[usize],
    opt: Options,
) -> Result<Alignment> {
    let n = ia.len();
    ensure!(
        n == ib.len() && (3..=768).contains(&n),
        "匹配需要两个大小相同的片段，每组 3 至 768 个原子"
    );
    let mut a = Graph::new(a, ia, opt);
    let mut b = Graph::new(b, ib, opt);
    let mut number = 0;
    for _ in 0..n {
        let mut keys = BTreeMap::new();
        a.refine(&mut keys);
        b.refine(&mut keys);
        if keys.len() == number {
            break;
        }
        number = keys.len();
    }
    let mut candidates = vec![];
    for i in 0..n {
        let mut possible = (0..n)
            .filter(|&j| a.colour[i] == b.colour[j])
            .collect::<Vec<_>>();
        ensure!(!possible.is_empty(), "片段的元素或连接关系不同");
        let cost = |j: usize| {
            a.signature[i]
                .iter()
                .zip(&b.signature[j])
                .map(|(x, y)| (x - y).powi(2))
                .sum::<f64>()
        };
        possible.sort_by(|&j, &k| cost(j).total_cmp(&cost(k)));
        candidates.push(possible);
    }
    let mut order = (0..n).collect::<Vec<_>>();
    order.sort_by_key(|&i| (candidates[i].len(), std::cmp::Reverse(a.edges[i].len())));
    let mut search = Search {
        a,
        b,
        options: opt,
        order,
        candidates,
        map: vec![None; n],
        used: vec![false; n],
        best: None,
        visited: 0,
        limit: (8_000_000 / n).clamp(10000, 200000),
    };
    search.visit(0, 0.);
    let mut best = search.best.context("没有找到保持连接关系的原子映射")?;
    best.visited = search.visited;
    best.truncated = search.visited >= search.limit;
    Ok(best)
}

pub fn pair(m: &Model, ids: &[usize], opt: Options) -> Result<Alignment> {
    let groups = fragments(m, opt);
    if let [i, j] = ids {
        let group = |id: &usize| {
            groups
                .iter()
                .find(|v| v.contains(id))
                .context("找不到选定的分子片段")
        };
        let (a, b) = (group(i)?, group(j)?);
        ensure!(a != b, "请从两个不同的片段中各选一个位点");
        return equivalent(m, m, a, b, opt);
    }
    if ids.len() >= 6 && ids.len() % 2 == 0 {
        let n = ids.len() / 2;
        return fit(m, m, &ids[..n], &ids[n..], opt);
    }
    ensure!(
        ids.is_empty(),
        "请从两个片段各选一个原子，或按序选择完整的两组对应位点"
    );
    for (k, a) in groups.iter().enumerate().filter(|(_, v)| v.len() >= 3) {
        for b in &groups[k + 1..] {
            if b.len() != a.len() {
                break;
            }
            if let Ok(v) = equivalent(m, m, a, b, opt) {
                return Ok(v);
            }
        }
    }
    bail!("找不到可以叠合的两个独立片段")
}

/// At the rigid optimum the derivative with respect to the minimized pose
/// vanishes. Only the Cartesian residuals enter the envelope derivative.
impl Alignment {
    pub fn rmsd_su(&self, a: &Model, b: &Model, mass: bool) -> Option<f64> {
        if self.rmsd < 1e-11 {
            return None;
        }
        let w = self
            .target
            .iter()
            .map(|&i| {
                if mass {
                    a.atoms[i].elem().map_or(1., |x| x.mass)
                } else {
                    1.
                }
            })
            .collect::<Vec<_>>();
        let norm = self.rmsd * w.iter().sum::<f64>();
        let mut aa = BTreeMap::<usize, V>::new();
        let mut bb = BTreeMap::<usize, V>::new();
        for ((&i, &j), wt) in self.target.iter().zip(&self.source).zip(w) {
            let grad =
                (a.cell.a * a.atoms[i].p - self.rotation * b.cell.a * b.atoms[j].p - self.offset)
                    * (wt / norm);
            *aa.entry(i).or_default() += a.cell.a.transpose() * grad;
            *bb.entry(j).or_default() -= b.cell.a.transpose() * self.rotation.transpose() * grad
        }
        let variance = |m: &Model, rows: &BTreeMap<usize, V>| -> Option<f64> {
            let mut s = 0.;
            if let Some(c) = &m.xyz_cov {
                for (&i, x) in rows {
                    for (&j, y) in rows {
                        for k in 0..3 {
                            for l in 0..3 {
                                let (a, b) =
                                    ((3 * i + k).max(3 * j + l), (3 * i + k).min(3 * j + l));
                                s += x[k] * y[l] * c.get(a * (a + 1) / 2 + b)?;
                            }
                        }
                    }
                }
            } else {
                for (&i, x) in rows {
                    s += m.atoms[i].sigma?.component_mul(x).norm_squared()
                }
            }
            Some(s)
        };
        let var = if std::ptr::eq(a, b) {
            for (k, v) in bb {
                *aa.entry(k).or_default() += v
            }
            variance(a, &aa)?
        } else {
            variance(a, &aa)? + variance(b, &bb)?
        };
        if var > 0. { Some(var.sqrt()) } else { None }
    }
}
