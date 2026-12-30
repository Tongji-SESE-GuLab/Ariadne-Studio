//! Crystallographic connectivity obtained from a quotient graph of a unit
//! cell. An edge carries the translation of the target cell. Non-zero sums
//! along cycles measure the dimensionality of each periodic component.
use crate::{
    crystal::*,
    geometry::{self, Replica},
};
use anyhow::{Result, ensure};
use serde::Serialize;
use std::collections::{BTreeMap, BTreeSet, VecDeque};

#[derive(Serialize, Clone)]
pub struct Component {
    pub index: usize,
    pub dimension: usize,
    pub formula: String,
    pub sites: Vec<usize>,
    pub labels: Vec<String>,
    pub translations: Vec<H>,
    pub cell_atoms: usize,
}
pub struct Net {
    pub replicas: Vec<Replica>,
    pub edges: Vec<Vec<(usize, H)>>,
    pub components: Vec<Component>,
}
fn gcd(a: i32, b: i32) -> i32 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}
fn independent(basis: &mut Vec<H>, delta: H) {
    if delta == [0; 3] || basis.len() >= 3 {
        return;
    }
    let g = gcd(gcd(delta[0], delta[1]), delta[2]);
    let sign = if delta.iter().find(|&&x| x != 0).copied().unwrap_or(1) < 0 {
        -1
    } else {
        1
    };
    let x = delta.map(|t| sign * t / g);
    let keep = match basis.as_slice() {
        [] => true,
        [a] => v(*a).cross(&v(x)).norm_squared() > 0.5,
        [a, b] => v(*a).cross(&v(*b)).dot(&v(x)).abs() > 0.5,
        _ => false,
    };
    if keep {
        basis.push(x)
    }
}
pub fn analyse(m: &Model) -> Result<Net> {
    let unit = geometry::unit_sites(m);
    ensure!(unit.len() <= 6000, "分析周期键连时请先选择较小的晶胞");
    let index = unit
        .iter()
        .enumerate()
        .map(|(i, x)| ((x.site, x.op), i))
        .collect::<BTreeMap<_, _>>();
    let mut edges = vec![vec![]; unit.len()];
    for (i, a) in unit.iter().enumerate() {
        geometry::neighbors(m, &unit, a.frac, 4.8, |b, d| {
            if !geometry::bonded(m, a, &b, d) {
                return;
            }
            let j = index[&(b.site, b.op)];
            let step = std::array::from_fn(|k| b.shift[k] - unit[j].shift[k]);
            edges[i].push((j, step));
        })
    }
    let mut components = vec![];
    let mut seen = vec![None; unit.len()];
    for (i, _) in unit.iter().enumerate() {
        if seen[i].is_some() {
            continue;
        }
        let mut queue = VecDeque::from([i]);
        seen[i] = Some([0; 3]);
        let mut sites = BTreeSet::new();
        let mut basis = vec![];
        let mut formula = BTreeMap::<String, f64>::new();
        let mut n = 0;
        while let Some(j) = queue.pop_front() {
            let site = unit[j].site;
            let pos = seen[j].unwrap();
            sites.insert(site);
            n += 1;
            let a = &m.atoms[site];
            *formula.entry(a.el.clone()).or_default() += a.occ;
            for &(k, step) in &edges[j] {
                let end: H = std::array::from_fn(|l| pos[l] + step[l]);
                if let Some(prev) = seen[k] {
                    independent(&mut basis, std::array::from_fn(|l| end[l] - prev[l]))
                } else {
                    seen[k] = Some(end);
                    queue.push_back(k)
                }
            }
        }
        let sites = sites.into_iter().collect::<Vec<_>>();
        let labels = sites.iter().map(|&i| m.atoms[i].key()).collect();
        let mut formula = formula.into_iter().collect::<Vec<_>>();
        if formula.iter().any(|(e, _)| e == "C") {
            formula.sort_by_key(|(el, _)| match el.as_str() {
                "C" => 0,
                "H" => 1,
                _ => 2,
            })
        }
        let formula = formula
            .into_iter()
            .map(|(e, x)| {
                if (x - 1.).abs() < 1e-5 {
                    e
                } else {
                    format!(
                        "{e}{}",
                        format!("{x:.4}")
                            .trim_end_matches('0')
                            .trim_end_matches('.')
                    )
                }
            })
            .collect::<Vec<_>>()
            .join(" ");
        components.push(Component {
            index: components.len(),
            dimension: basis.len(),
            labels,
            sites,
            translations: basis,
            formula,
            cell_atoms: n,
        });
    }
    Ok(Net {
        replicas: unit,
        edges,
        components,
    })
}
pub fn unique_components(m: &Model) -> Result<Vec<Component>> {
    let mut seen = BTreeSet::new();
    let mut c = vec![];
    for mut a in analyse(m)?.components {
        if seen.insert(a.sites.clone()) {
            a.index = c.len();
            c.push(a)
        }
    }
    Ok(c)
}

/// Vertex of the infinite crystal graph. The second field is the cell of
/// this image relative to the reduced unit-cell representative, *not* the
/// space group translation of the asymmetric-unit atom.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Node(pub usize, pub H);

impl Net {
    pub fn primary(&self, m: &Model) -> impl Iterator<Item = Node> + '_ {
        let op = geometry::identity(m);
        self.replicas
            .iter()
            .enumerate()
            .filter_map(move |(i, r)| (r.op == op).then(|| Node(i, r.shift.map(|k| -k))))
    }
    pub fn site(&self, p: Node) -> usize {
        self.replicas[p.0].site
    }
    pub fn coord(&self, p: Node) -> V {
        self.replicas[p.0].frac + v(p.1)
    }
    pub fn image(&self, m: &Model, p: Node) -> Replica {
        let r = &self.replicas[p.0];
        Replica::new(
            m,
            r.site,
            r.op,
            std::array::from_fn(|k| r.shift[k] + p.1[k]),
        )
    }
    pub fn adjacent(&self, p: Node) -> impl Iterator<Item = Node> + '_ {
        self.edges[p.0]
            .iter()
            .map(move |(b, d)| Node(*b, std::array::from_fn(|k| p.1[k] + d[k])))
    }
}
