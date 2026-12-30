//! Geometry and thermal restraints are evaluated in Cartesian space. The
//! Jacobian is differentiated separately from the analytic diffraction terms.
use super::params::{Point, Vars, atom_tokens, lookup};
use crate::{crystal::*, geometry, io::shelx};
use anyhow::{Context, Result, ensure};
use nalgebra::{DMatrix, DVector};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug)]
enum Target {
    Distance(usize, usize, f64),
    Angle(Vec<usize>, f64),
    Adp(Vec<usize>, Option<f64>, bool),
    Equal(Vec<(usize, usize)>),
    Flat(Vec<usize>, V),
    Chirality(usize, [usize; 3], f64),
    Thermal(String, usize, usize),
    Sum(Vec<(usize, f64)>, f64),
}
struct Term {
    target: Target,
    sigma: f64,
}
impl Target {
    fn count(&self) -> usize {
        match self {
            Self::Equal(a) => a.len() * (a.len() - 1) / 2,
            Self::Flat(a, _) => a.len(),
            Self::Adp(a, x, _) => a.len() - usize::from(x.is_none()),
            Self::Thermal(k, _, _) => match k.as_str() {
                "RIGU" => 3,
                "DELU" => 1,
                _ => 6,
            },
            _ => 1,
        }
    }
}
struct Instruction {
    line: String,
    rows: usize,
    terms: std::ops::Range<usize>,
}
#[derive(Debug)]
struct Image {
    source: usize,
    op: Op,
    rotation: M,
}
pub struct Restraints {
    terms: Vec<Term>,
    a: M,
    cart_to_cif: M,
    images: Vec<Image>,
    sources: Vec<Instruction>,
}
pub fn supported(key: &str) -> bool {
    matches!(
        key,
        "DFIX"
            | "DANG"
            | "SADI"
            | "FLAT"
            | "SIMU"
            | "RIGU"
            | "DELU"
            | "ISOR"
            | "CHIV"
            | "SUMP"
            | "SAME"
            | "BUMP"
            | "AANGLE"
            | "ATORSION"
            | "AUEQ"
            | "AVOL"
    )
}
fn image_ids(m: &Model, images: &mut Vec<Image>) -> Result<BTreeMap<String, usize>> {
    let mut map = lookup(m);
    let mut ops = BTreeMap::new();
    for line in m.cards.iter().filter(|l| shelx::key(l) == "EQIV") {
        let mut it = line.split_whitespace().skip(1);
        let id = it.next().context("EQIV 缺少对称码")?.to_ascii_uppercase();
        let op = Op::parse(&it.collect::<Vec<_>>().join(""))?;
        ensure!(
            m.ops.iter().any(|q| q.eq_mod(&op)),
            "EQIV {id} 与空间群不一致"
        );
        ensure!(ops.insert(id.clone(), op).is_none(), "重复对称码 {id}");
    }
    for line in &m.cards {
        if matches!(shelx::key(line).as_str(), "REM" | "EQIV") {
            continue;
        }
        for s in line.split_whitespace().skip(1) {
            let token = s.to_ascii_uppercase();
            if map.contains_key(&token) {
                continue;
            }
            if let Some((site, id)) = token.rsplit_once("_$") {
                let op = ops
                    .get(&format!("${id}"))
                    .with_context(|| format!("未定义的对称码 ${id}"))?;
                let source = *map.get(site).with_context(|| format!("找不到 {site}"))?;
                ensure!(source < m.atoms.len(), "对称引用不允许嵌套");
                map.insert(token, m.atoms.len() + images.len());
                images.push(Image {
                    source,
                    op: op.clone(),
                    rotation: m.cell.a * op.r * m.cell.inv,
                })
            }
        }
    }
    Ok(map)
}
fn normal(x: &[V]) -> V {
    let mean = x.iter().sum::<V>() / (x.len() as f64);
    let t = x
        .iter()
        .map(|x| (x - mean) * (x - mean).transpose())
        .sum::<M>()
        .symmetric_eigen();
    t.eigenvectors.column(t.eigenvalues.imin()).into_owned()
}
/// SADI and SAME entries sharing a distance and the same esd form a
/// single equivalence class. Each unordered pair contributes once.
fn merge_equal(terms: &mut Vec<Term>, sources: &mut Vec<Instruction>) -> Result<()> {
    if !terms.iter().any(|t| matches!(t.target, Target::Equal(_))) {
        return Ok(());
    }
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i]
        }
        i
    }
    let mut parent = (0..terms.len()).collect::<Vec<_>>();
    let mut seen = BTreeMap::new();
    for (i, t) in terms.iter().enumerate() {
        if let Target::Equal(pairs) = &t.target {
            for &(a, b) in pairs {
                if let Some(j) = seen.insert((t.sigma.to_bits(), pair(a, b)), i) {
                    let left = root(&mut parent, j);
                    let right = root(&mut parent, i);
                    parent[left.max(right)] = left.min(right);
                }
            }
        }
    }
    let mut groups = BTreeMap::<usize, BTreeSet<(usize, usize)>>::new();
    for ((_, p), i) in seen {
        groups.entry(root(&mut parent, i)).or_default().insert(p);
    }
    let mut old = std::mem::take(terms).into_iter().enumerate();
    let mut owner = BTreeMap::new();
    let mut links = BTreeSet::new();
    let mut total = 0usize;
    for (k, src) in sources.iter_mut().enumerate() {
        let start = terms.len();
        for (i, mut t) in old.by_ref().take(src.terms.len()) {
            if let Target::Equal(ref mut pairs) = t.target {
                if let Some(v) = groups.remove(&i) {
                    if v.len() < 2 {
                        continue;
                    }
                    *pairs = v.into_iter().collect();
                    owner.insert(i, k);
                } else {
                    if let Some(&first) = owner.get(&root(&mut parent, i))
                        && first != k
                    {
                        links.insert((first, k));
                    }
                    continue;
                }
            }
            total = total.saturating_add(t.target.count());
            ensure!(total <= 2_000_000, "等距限制展开过多，请按片段分组");
            terms.push(t);
        }
        src.terms = start..terms.len();
        src.rows = terms[src.terms.clone()]
            .iter()
            .map(|t| t.target.count())
            .sum();
    }
    for (first, k) in links {
        let next = sources[k].line.clone();
        sources[first].line.push_str(" · ");
        sources[first].line.push_str(&next);
    }
    sources.retain(|s| s.rows > 0 || !matches!(shelx::key(&s.line).as_str(), "SADI" | "SAME"));
    Ok(())
}
fn terms_all(
    m: &Model,
    images: &mut Vec<Image>,
    sources: &mut Vec<Instruction>,
    notes: &mut Vec<String>,
) -> Result<Vec<Term>> {
    let mut out = vec![];
    let map = image_ids(m, images)?;
    let n = m.atoms.len();
    let mut adj = vec![vec![]; n + images.len()];
    let mut pos = m.atoms.iter().map(|a| m.cell.a * a.p).collect::<Vec<_>>();
    pos.extend(
        images
            .iter()
            .map(|i| m.cell.a * i.op.apply(m.atoms[i.source].p)),
    );
    let defs = m
        .cards
        .iter()
        .find(|l| shelx::key(l) == "DEFS")
        .map(|l| {
            l.split_whitespace()
                .skip(1)
                .map_while(|v| number(v).ok())
                .collect::<Vec<_>>()
        })
        .unwrap_or_default();
    let def = |i: usize, f: f64| defs.get(i).copied().unwrap_or(f);
    let s12 = def(0, 0.02);
    let s13 = def(1, 0.04);
    for (i, j) in geometry::direct_bonds(m) {
        adj[i].push(j);
        adj[j].push(i)
    }
    if !images.is_empty() {
        let source = |i: usize| if i < n { i } else { images[i - n].source };
        for j in n..pos.len() {
            for i in 0..j {
                if geometry::can_bond(m, source(i), source(j), (pos[i] - pos[j]).norm(), true) {
                    adj[i].push(j);
                    adj[j].push(i)
                }
            }
        }
    }
    let source = |i: usize| if i < n { i } else { images[i - n].source };
    let terminal = |i: usize| {
        adj[i]
            .iter()
            .filter(|&&k| !m.atoms[source(k)].is_h())
            .take(2)
            .count()
            < 2
    };
    let mut same = 0;
    for l in &m.cards {
        let key = shelx::key(l);
        if !supported(&key) {
            continue;
        }
        let start = out.len();
        let t = l.split_whitespace().skip(1).collect::<Vec<_>>();
        let nums = t.iter().map_while(|s| number(s).ok()).collect::<Vec<_>>();
        let mut ids = atom_tokens(m, &map, &t[nums.len()..])
            .with_context(|| format!("需要显式列出不对称单元的原子名 {l}"))?;
        let x = |i: usize, def: f64| nums.get(i).copied().unwrap_or(def);
        let mut add = |target: Target, sigma: f64| -> Result<()> {
            ensure!(sigma > 0., "限制标准差须为正 {l}");
            out.push(Term { target, sigma });
            Ok(())
        };
        match key.as_str() {
            "AANGLE" | "ATORSION" => {
                let size = if key == "AANGLE" { 3 } else { 4 };
                ensure!(
                    ids.len() == size && !nums.is_empty(),
                    "角度指令需要目标值和 {size} 个位点"
                );
                add(Target::Angle(ids, nums[0]), x(1, 1.))?
            }
            "AUEQ" | "AVOL" => {
                let target = nums.first().copied().filter(|x| *x > 0.);
                ensure!(
                    ids.len() >= if target.is_some() { 1 } else { 2 },
                    "需指定目标值或选取至少两个原子"
                );
                add(
                    Target::Adp(ids, target, key == "AVOL"),
                    x(1, if key == "AVOL" { 0.001 } else { 0.005 }),
                )?
            }
            "DFIX" | "DANG" => {
                ensure!(
                    !ids.is_empty() && ids.len() % 2 == 0 && !nums.is_empty(),
                    "需要成对的原子和目标距离 {l}"
                );
                for pair in ids.chunks(2) {
                    add(
                        Target::Distance(pair[0], pair[1], nums[0]),
                        x(1, if key == "DANG" { s13 } else { s12 }),
                    )?
                }
            }
            "SADI" => {
                ensure!(
                    ids.len() >= 4 && ids.len() % 2 == 0,
                    "SADI 需要至少两对原子"
                );
                add(
                    Target::Equal(ids.chunks(2).map(|q| (q[0], q[1])).collect()),
                    x(0, s12),
                )?
            }
            "FLAT" => {
                ensure!(ids.len() >= 4, "FLAT 需要四个或更多位点");
                let coord = ids.iter().map(|i| pos[*i]).collect::<Vec<_>>();
                add(Target::Flat(ids, normal(&coord)), x(0, def(3, 0.1)))?
            }
            "CHIV" => {
                if ids.is_empty() {
                    ids = (0..m.atoms.len()).collect()
                }
                for i in ids {
                    let mut a = adj[i]
                        .iter()
                        .copied()
                        .filter(|&j| !m.atoms[source(j)].is_h())
                        .collect::<Vec<_>>();
                    a.sort_by_cached_key(|&j| m.atoms[source(j)].key().to_ascii_uppercase());
                    if a.len() == 3 {
                        add(
                            Target::Chirality(i, a.try_into().unwrap(), x(0, 0.)),
                            x(1, def(2, 0.1)),
                        )?
                    }
                }
            }
            "SUMP" => {
                ensure!(
                    nums.len() >= 4 && nums.len() % 2 == 0 && ids.is_empty(),
                    "需要 SUMP 目标 标准差 [系数 自由变量] …"
                );
                let mut coeff = vec![];
                for pair in nums[2..].chunks(2) {
                    ensure!(
                        pair[1].fract() == 0. && pair[1] >= 2. && pair[1] <= m.fvar.len() as f64,
                        "SUMP 引用无效 FVAR"
                    );
                    coeff.push((pair[1] as usize - 1, pair[0]));
                }
                add(Target::Sum(coeff, nums[0]), nums[1])?
            }
            "SAME" => {
                ids.retain(|&i| !m.atoms[source(i)].is_h() && !m.atoms[source(i)].is_q());
                let reference = crate::io::same::reference(m, same, ids.len(), &map)?;
                same += 1;
                for (i, j, level) in crate::io::same::paths(&reference, &adj) {
                    let sigma = if level == 0 {
                        x(0, s12)
                    } else {
                        x(1, 2. * x(0, s12))
                    };
                    add(
                        Target::Equal(vec![(reference[i], reference[j]), (ids[i], ids[j])]),
                        sigma,
                    )?
                }
            }
            "BUMP" => {
                let all = geometry::base(m);
                let sigma = x(0, 0.02);
                let mut close = vec![];
                geometry::pairs(&all, 4.0, |i, j, d| {
                    let a = &m.atoms[i];
                    let b = &m.atoms[j];
                    if a.is_h()
                        || b.is_h()
                        || a.exclusive(b)
                        || adj[i].contains(&j)
                        || adj[i].iter().any(|k| adj[*k].contains(&j))
                    {
                        return;
                    }
                    let target = 0.85 * (a.vdw() + b.vdw());
                    if d < target + 0.25 {
                        close.push(Target::Distance(i, j, -target))
                    }
                });
                for term in close {
                    add(term, sigma)?
                }
            }
            _ => {
                if ids.is_empty() {
                    ids = m
                        .atoms
                        .iter()
                        .enumerate()
                        .filter_map(|(i, a)| (!a.is_h() && a.aniso.is_some()).then_some(i))
                        .collect()
                }
                let set = ids.iter().copied().collect::<BTreeSet<_>>();
                let sigma = match key.as_str() {
                    "ISOR" => 0.1,
                    "RIGU" => 0.004,
                    "DELU" => 0.01,
                    _ => 0.04,
                };
                let mut seen = BTreeSet::new();
                for &i in &ids {
                    if key == "ISOR" {
                        let sd = if terminal(i) {
                            x(1, 2. * x(0, sigma))
                        } else {
                            x(0, sigma)
                        };
                        add(Target::Thermal(key.clone(), i, i), sd)?;
                        continue;
                    }
                    let mut others = BTreeMap::new();
                    if key == "SIMU" {
                        for &j in &ids {
                            if j != i && (pos[i] - pos[j]).norm() <= x(2, 2.0) {
                                others.insert(j, 0);
                            }
                        }
                    } else {
                        for &k in &adj[i] {
                            others.insert(k, 0);
                            for &j in &adj[k] {
                                if i != j {
                                    others.entry(j).or_insert(1);
                                }
                            }
                        }
                    }
                    for (j, k) in others {
                        if !set.contains(&j) || !seen.insert((i.min(j), i.max(j))) {
                            continue;
                        }
                        let sd = match key.as_str() {
                            "SIMU" if terminal(i) || terminal(j) => x(1, 2. * x(0, sigma)),
                            "RIGU" => x(k, sigma),
                            _ => x(k, x(0, sigma)),
                        };
                        if sd > 0. {
                            add(Target::Thermal(key.clone(), i, j), sd)?
                        }
                    }
                }
            }
        }
        let rows = out[start..].iter().map(|t| t.target.count()).sum();
        if rows == 0 {
            notes.push(format!("当前模型中没有匹配的限制项，{l}"))
        }
        sources.push(Instruction {
            line: l.clone(),
            rows,
            terms: start..out.len(),
        });
    }
    merge_equal(&mut out, sources)?;
    Ok(out)
}
impl Restraints {
    pub fn new(m: &Model, enabled: bool, notes: &mut Vec<String>) -> Result<Self> {
        let mut images = vec![];
        let mut sources = vec![];
        let t = if enabled {
            terms_all(m, &mut images, &mut sources, notes)?
        } else {
            vec![]
        };
        if enabled {
            for l in &m.cards {
                if matches!(
                    shelx::key(l).as_str(),
                    "SAME"
                        | "BUMP"
                        | "SWAT"
                        | "HFIX"
                        | "HOPE"
                        | "TWST"
                        | "SADI"
                        | "ANIS"
                        | "MORE"
                        | "BEDE"
                        | "LONE"
                        | "DEFS"
                        | "DFIX"
                        | "RIGU"
                        | "SIMU"
                        | "DELU"
                        | "ISOR"
                        | "NCSY"
                ) {
                    match shelx::key(l).as_str() {
                        "BUMP" => notes.push("BUMP 按不对称单元内的非成键重原子接触处理".into()),
                        "HFIX" | "HOPE" | "TWST" | "ANIS" | "BEDE" | "LONE" | "NCSY" => {
                            notes.push(format!("精修沿用当前模型，保留未执行的指令 {l}"))
                        }
                        _ => (),
                    }
                }
            }
        }
        Ok(Self {
            terms: t,
            a: m.cell.a,
            cart_to_cif: m
                .cell
                .adp_matrix()
                .try_inverse()
                .context("位移参数基底不可逆")?,
            images,
            sources,
        })
    }
    pub fn eval(&self, p: &Point) -> Vec<f64> {
        let n = p.positions.len();
        let r = |i: usize| {
            if i < n {
                self.a * p.positions[i]
            } else {
                let a = &self.images[i - n];
                self.a * a.op.apply(p.positions[a.source])
            }
        };
        let u = |i: usize| {
            if i < n {
                p.thermal[i]
            } else {
                let a = &self.images[i - n];
                a.rotation * p.thermal[a.source] * a.rotation.transpose()
            }
        };
        let mut out = vec![];
        for term in &self.terms {
            let s = term.sigma;
            match &term.target {
                Target::Angle(ids, x) => {
                    let pts = ids.iter().copied().map(r).collect::<Vec<_>>();
                    let y = geometry::measure(&pts).map_or(1e5, |q| q.0);
                    let e = if ids.len() == 4 {
                        (y - x + 180.).rem_euclid(360.) - 180.
                    } else {
                        y - x
                    };
                    out.push(e / s)
                }
                Target::Adp(ids, x, vol) => {
                    let values = ids
                        .iter()
                        .map(|&i| {
                            if *vol {
                                u(i).determinant().max(0.).sqrt() * std::f64::consts::PI * 4. / 3.
                            } else {
                                u(i).trace() / 3.
                            }
                        })
                        .collect::<Vec<_>>();
                    if let Some(v) = x {
                        out.extend(values.into_iter().map(|d| (d - v) / s))
                    } else {
                        let mut sum = values[0];
                        for (k, &v) in values.iter().enumerate().skip(1) {
                            let n = k as f64;
                            out.push((v - sum / n) * (n / (n + 1.)).sqrt() / s);
                            sum += v
                        }
                    }
                }
                Target::Distance(i, j, x) => {
                    let a = (r(*i) - r(*j)).norm() - x.abs();
                    out.push(if *x < 0. { a.min(0.) / s } else { a / s })
                }
                Target::Equal(pairs) => {
                    let lengths = pairs
                        .iter()
                        .map(|&(i, j)| (r(i) - r(j)).norm())
                        .collect::<Vec<_>>();
                    for (i, &x) in lengths.iter().enumerate().skip(1) {
                        for &y in &lengths[..i] {
                            out.push((x - y) / s)
                        }
                    }
                }
                Target::Flat(set, n0) => {
                    let pts = set.iter().copied().map(r).collect::<Vec<_>>();
                    let mean = pts.iter().sum::<V>() / (pts.len() as f64);
                    let mut n = normal(&pts);
                    if n0.dot(&n) < 0. {
                        n = -n
                    }
                    for x in pts {
                        out.push((x - mean).dot(&n) / s)
                    }
                }
                Target::Chirality(i, v, x) => {
                    let [a, b, c] = v.map(|k| r(k) - r(*i));
                    out.push((a.cross(&b).dot(&c) - x) / s)
                }
                Target::Sum(c, x) => {
                    out.push((c.iter().map(|(j, k)| p.fvar[*j] * k).sum::<f64>() - x) / s)
                }
                Target::Thermal(kind, i, j) => {
                    let first = u(*i);
                    let diff = if i == j {
                        first - M::identity() * (first.trace() / 3.)
                    } else {
                        first - u(*j)
                    };
                    if kind == "SIMU" || kind == "ISOR" {
                        let d = self.cart_to_cif * diff * self.cart_to_cif.transpose();
                        let values = six(d);
                        for k in [0, 1, 2, 5, 4, 3] {
                            out.push(if kind == "ISOR" {
                                -values[k] / s
                            } else {
                                values[k] / s
                            })
                        }
                    } else {
                        let v = (r(*i) - r(*j)).try_normalize(1e-9).unwrap_or_else(V::z);
                        if kind == "RIGU" {
                            out.extend((diff * v / s).iter().copied())
                        } else {
                            out.push(v.dot(&(diff * v)) / s)
                        }
                    }
                }
            }
        }
        out
    }
    pub fn jacobian(&self, p: &Point, vars: &Vars) -> (DVector<f64>, DMatrix<f64>) {
        let r = DVector::from(self.eval(p));
        let mut j = DMatrix::zeros(r.len(), vars.names.len());
        if !r.is_empty() {
            let mut step = DVector::zeros(vars.names.len());
            let eps = 1e-6;
            for i in 1..step.len() {
                step[i] = eps;
                let plus = self.eval(&p.step(vars, &step, 1.));
                let minus = self.eval(&p.step(vars, &step, -1.));
                for k in 0..r.len() {
                    j[(k, i)] = (plus[k] - minus[k]) / (eps * 2.)
                }
                step[i] = 0.;
            }
        }
        (r, j)
    }
}

/// Compact lists of the physical coordinates used by restraints. In a Pro
/// refinement only these entries cross the job's private stdin/stdout pipes.
#[derive(Debug, Default, serde::Serialize)]
pub(crate) struct Layout {
    pub xyz: Vec<usize>,
    pub adp: Vec<usize>,
    pub fvar: Vec<usize>,
    pub rows: usize,
}
impl Restraints {
    pub(crate) fn layout(&self, n: usize) -> Layout {
        let mut xyz = BTreeSet::new();
        let mut adp = BTreeSet::new();
        let mut fvar = BTreeSet::new();
        let source = |i: usize| if i < n { i } else { self.images[i - n].source };
        for t in &self.terms {
            match &t.target {
                Target::Distance(i, j, _) => xyz.extend([source(*i), source(*j)]),
                Target::Equal(pairs) => {
                    for &(i, j) in pairs {
                        xyz.extend([source(i), source(j)])
                    }
                }
                Target::Angle(a, _) | Target::Flat(a, _) => {
                    xyz.extend(a.iter().copied().map(source))
                }
                Target::Chirality(i, a, _) => {
                    xyz.insert(source(*i));
                    xyz.extend(a.iter().copied().map(source))
                }
                Target::Adp(a, ..) => adp.extend(a.iter().copied().map(source)),
                Target::Thermal(k, i, j) => {
                    let indices = [source(*i), source(*j)];
                    adp.extend(indices);
                    if matches!(k.as_str(), "RIGU" | "DELU") {
                        xyz.extend(indices)
                    }
                }
                Target::Sum(a, _) => fvar.extend(a.iter().map(|q| q.0)),
            }
        }
        Layout {
            xyz: xyz.into_iter().collect(),
            adp: adp.into_iter().collect(),
            fvar: fvar.into_iter().collect(),
            rows: self.sources.iter().map(|s| s.rows).sum(),
        }
    }
    pub(crate) fn report(
        &self,
        initial: &[f64],
        final_values: &[f64],
    ) -> Result<serde_json::Value> {
        use serde_json::json;
        let count = self.sources.iter().map(|s| s.rows).sum::<usize>();
        ensure!(
            count == initial.len() && count == final_values.len(),
            "限制残差向量长度不匹配"
        );
        ensure!(
            initial.iter().chain(final_values).all(|v| v.is_finite()),
            "限制残差中出现了非有限数值"
        );
        let sum = |a: &[f64]| a.iter().map(|v| v * v).sum::<f64>();
        let peak = |a: &[f64]| a.iter().map(|v| v.abs()).fold(0., f64::max);
        let mut offset = 0;
        let groups = self
            .sources
            .iter()
            .map(|s| {
                let x = &initial[offset..offset + s.rows];
                let y = &final_values[offset..offset + s.rows];
                offset += s.rows;
                json!({"instruction":s.line,"rows":s.rows,"initial":sum(x),"final":sum(y),
                "initial_max":peak(x),"final_max":peak(y)})
            })
            .collect::<Vec<_>>();
        Ok(
            json!({"rows":count,"initial":sum(initial),"final":sum(final_values),"max":peak(final_values),"groups":groups}),
        )
    }
}

/// Evaluate the current structure with the same source expansion, tensor
/// orientation and covalent graph as the optimizer. No reflections required.
pub fn inspect(m: &Model) -> Result<serde_json::Value> {
    use serde_json::json;
    let mut work = super::ls::clean(m);
    work.cards = crate::io::scoped::cards(&work)?;
    let mut notes = vec![];
    let kernel = Restraints::new(&work, true, &mut notes)?;
    let p = Point::new(&work, vec![1.]);
    let r = kernel.eval(&p);
    let mut report = kernel.report(&r, &r)?;
    report["kind"] = json!("restraint-check");
    report["notes"] = json!(notes);
    let mut offset = 0;
    let base: Vec<usize> = m
        .atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (!a.is_q()).then_some(i))
        .collect();
    let object = |id: usize| {
        let (k, image) = if id < base.len() {
            (id, Op::identity())
        } else {
            let v = &kernel.images[id - base.len()];
            (v.source, v.op.clone())
        };
        let op = m.ops.iter().position(|q| q.eq_mod(&image))?;
        let shift = (image.t - m.ops[op].t).map(|x| x.round() as i32);
        Some(json!({"site":base[k],"op":op,"shift":shift,"label":m.atoms[base[k]].key()}))
    };
    for (group, source) in report["groups"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .zip(&kernel.sources)
    {
        let n = group["rows"].as_u64().unwrap() as usize;
        if n == 0 {
            continue;
        }
        let mut worst = 0.;
        let mut first = 0;
        let mut chosen = None;
        for term in &kernel.terms[source.terms.clone()] {
            let rows = term.target.count();
            let score = r[offset..offset + rows]
                .iter()
                .map(|z| z.abs())
                .fold(0., f64::max);
            if chosen.is_none() || score > worst {
                worst = score;
                chosen = Some(term);
                first = offset
            }
            offset += rows;
        }
        let term = chosen.context("缺少限制项")?;
        group["sigma"] = json!(term.sigma);
        let ids = match &term.target {
            Target::Distance(i, j, x) => {
                let cart = |k: usize| {
                    if k < base.len() {
                        work.cell.a * p.positions[k]
                    } else {
                        let v = &kernel.images[k - base.len()];
                        work.cell.a * v.op.apply(p.positions[v.source])
                    }
                };
                group["quantity"] = json!("distance");
                group["target"] = json!(x.abs());
                group["minimum"] = json!(*x < 0.);
                group["current"] = json!((cart(*i) - cart(*j)).norm());
                group["unit"] = json!("Å");
                vec![*i, *j]
            }
            Target::Thermal(_, i, j) => vec![*i, *j],
            Target::Sum(c, x) => {
                group["target"] = json!(x);
                group["current"] = json!(x + r[first] * term.sigma);
                work.atoms
                    .iter()
                    .enumerate()
                    .filter_map(|(i, a)| {
                        let no = (a.sof?.abs() / 10.) as usize;
                        c.iter().any(|q| q.0 + 1 == no).then_some(i)
                    })
                    .collect()
            }
            Target::Chirality(i, a, x) => {
                group["target"] = json!(x);
                group["current"] = json!(x + r[first] * term.sigma);
                group["unit"] = json!("Å³");
                vec![*i, a[0], a[1], a[2]]
            }
            Target::Equal(pairs) => {
                let cart = |k: usize| {
                    if k < base.len() {
                        work.cell.a * p.positions[k]
                    } else {
                        let v = &kernel.images[k - base.len()];
                        work.cell.a * v.op.apply(p.positions[v.source])
                    }
                };
                let d = |(a, b): (usize, usize)| (cart(a) - cart(b)).norm();
                let mut a = pairs[0];
                let mut b = a;
                for &pair in pairs {
                    if d(pair) < d(a) {
                        a = pair
                    }
                    if d(pair) > d(b) {
                        b = pair
                    }
                }
                if a == b {
                    b = pairs[1]
                }
                group["quantity"] = json!("equal-distance");
                group["current"] = json!(d(b));
                group["target"] = json!(d(a));
                group["unit"] = json!("Å");
                vec![b.0, b.1, a.0, a.1]
            }
            Target::Angle(a, x) => {
                group["target"] = json!(x);
                let angle = x + r[first] * term.sigma;
                group["current"] = json!(if a.len() == 4 {
                    (angle + 180.).rem_euclid(360.) - 180.
                } else {
                    angle
                });
                group["unit"] = json!("°");
                a.clone()
            }
            Target::Adp(a, x, volume) => {
                if let Some(x) = x {
                    let k = (first..first + a.len())
                        .max_by(|&a, &b| r[a].abs().total_cmp(&r[b].abs()))
                        .unwrap();
                    group["target"] = json!(x);
                    group["current"] = json!(x + r[k] * term.sigma);
                    group["unit"] = json!(if *volume { "Å³" } else { "Å²" })
                }
                a.clone()
            }
            Target::Flat(a, _) => a.clone(),
        };
        let mut seen = BTreeSet::new();
        group["sites"] = json!(
            ids.into_iter()
                .filter(|i| seen.insert(*i))
                .filter_map(object)
                .collect::<Vec<_>>()
        );
        group["residuals"] = json!(&r[first..first + term.target.count()]);
    }
    Ok(report)
}
