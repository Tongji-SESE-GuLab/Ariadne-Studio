//! The display keeps symmetry copies separate from editable ASU atom identities.
use crate::crystal::*;
use anyhow::{Context, Result, bail, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::collections::{BTreeSet, HashMap, HashSet, VecDeque};

#[derive(Clone, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Packing {
    pub mode: String,
    pub bounds: [f64; 6],
    pub radius: f64,
    pub layers: usize,
    pub chosen: Vec<usize>,
    pub extra: Vec<String>,
    pub complete: bool,
}
impl Default for Packing {
    fn default() -> Self {
        Self {
            mode: "asu".into(),
            bounds: [0., 1., 0., 1., 0., 1.],
            radius: 3.5,
            layers: 1,
            chosen: vec![],
            extra: vec![],
            complete: false,
        }
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Replica {
    pub site: usize,
    pub op: usize,
    pub shift: H,
    pub frac: V,
    pub pos: V,
    pub u: [f64; 6],
    pub primary: bool,
}
impl Replica {
    pub fn new(m: &Model, site: usize, op: usize, shift: H) -> Self {
        let s = &m.ops[op];
        let atom = &m.atoms[site];
        let frac = s.apply(atom.p) + v(shift);
        let rot = m.cell.a * s.r * m.cell.inv;
        let u = rot * atom.u_cart(&m.cell) * rot.transpose();
        Self {
            site,
            op,
            shift,
            frac,
            pos: m.cell.a * frac,
            u: six(u),
            primary: (atom.p - frac).norm() < 1e-5,
        }
    }
    pub fn desc(&self, m: &Model) -> Value {
        json!({"label":m.atoms[self.site].key(),"site":self.site,"operation":m.ops[self.op].xyz(),"translation":self.shift,"code":format!("{}_{}{}{}",self.op+1,5+self.shift[0],5+self.shift[1],5+self.shift[2]),"fractional":self.frac,"cartesian":self.pos})
    }
}
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Edge {
    pub a: usize,
    pub b: usize,
    pub length: f64,
}
#[derive(Clone, Debug, Serialize)]
pub struct Scene {
    pub atoms: Vec<Replica>,
    pub bonds: Vec<Edge>,
    pub cell: Vec<V>,
    pub components: Vec<usize>,
    pub temporary: usize,
    pub focused: bool,
}
pub fn identity(m: &Model) -> usize {
    m.ops
        .iter()
        .position(|o| o.eq_mod(&Op::identity()))
        .unwrap_or_default()
}
pub fn base(m: &Model) -> Vec<Replica> {
    let k = identity(m);
    (0..m.atoms.len())
        .map(|i| Replica::new(m, i, k, [0; 3]))
        .collect()
}
pub fn can_bond(m: &Model, i: usize, j: usize, d: f64, other: bool) -> bool {
    let (a, b) = (&m.atoms[i], &m.atoms[j]);
    if d < 0.1 || a.is_q() || b.is_q() || !other && m.exclude.contains(&pair(i, j)) {
        return false;
    }
    if m.bonds.contains(&pair(i, j)) && !other {
        return true;
    }
    if a.exclusive(b)
        && !m.metadata.contains_key(&format!(
            "bindpart.{}.{}",
            a.part.min(b.part),
            a.part.max(b.part)
        ))
    {
        return false;
    }
    if a.is_h() && b.is_h() || other && (a.part < 0 || b.part < 0) {
        return false;
    }
    let metal = a.elem().is_some_and(|e| e.metal) || b.elem().is_some_and(|e| e.metal);
    let radius = |a: &Atom| {
        m.metadata
            .get(&format!("conn.{}", a.key()))
            .and_then(|x| x.parse::<f64>().ok())
            .unwrap_or_else(|| a.cov())
    };
    let tolerance = m
        .metadata
        .get("geometry.delta")
        .and_then(|x| x.parse::<f64>().ok())
        .unwrap_or(if a.is_h() || b.is_h() {
            0.24
        } else if metal {
            0.48
        } else {
            0.40
        });
    let max = radius(a) + radius(b) + tolerance;
    d >= 0.38 && d <= max
}
/// A specified image bond is carried to every symmetry copy of the same pair.
/// Checking positions also handles reduced site multiplicity at special positions.
fn overrides(m: &Model, i: usize, pi: V, ri: M, j: usize, pj: V, rj: M) -> Option<bool> {
    if m.image_bonds.is_empty() {
        return None;
    }
    for edge in m.image_bonds.iter().rev() {
        let matches = |a: usize, p: V, r: M, b: usize, q: V| {
            if edge.a != a || edge.b != b {
                return false;
            }
            let origin = m.atoms[a].p;
            let offset = edge.image.apply(m.atoms[b].p) - origin;
            let close = |u: V| (m.cell.a * (p + u - q)).norm() < 0.002;
            close(r * offset)
                || m.ops.iter().any(|op| {
                    let d = op.apply(origin) - origin;
                    (m.cell.a * d.map(|x| x - x.round())).norm() < 0.002 && close(r * op.r * offset)
                })
        };
        if matches(i, pi, ri, j, pj) || matches(j, pj, rj, i, pi) {
            return Some(edge.enabled);
        }
    }
    None
}
pub fn bonded(m: &Model, p: &Replica, q: &Replica, d: f64) -> bool {
    overrides(
        m,
        p.site,
        p.frac,
        m.ops[p.op].r,
        q.site,
        q.frac,
        m.ops[q.op].r,
    )
    .unwrap_or_else(|| can_bond(m, p.site, q.site, d, p.op != q.op || p.shift != q.shift))
}
pub fn bonded_to(m: &Model, i: usize, q: &Replica, d: f64) -> bool {
    overrides(
        m,
        i,
        m.atoms[i].p,
        M::identity(),
        q.site,
        q.frac,
        m.ops[q.op].r,
    )
    .unwrap_or_else(|| can_bond(m, i, q.site, d, !q.primary))
}
fn bucket(p: V, step: f64) -> H {
    p.map(|x| (x / step).floor() as i32).into()
}
pub fn pairs(atoms: &[Replica], cutoff: f64, mut visit: impl FnMut(usize, usize, f64)) {
    let mut bins = HashMap::<H, Vec<usize>>::new();
    for (i, a) in atoms.iter().enumerate() {
        let [x, y, z] = bucket(a.pos, cutoff);
        for dx in x - 1..=x + 1 {
            for dy in y - 1..=y + 1 {
                for dz in z - 1..=z + 1 {
                    if let Some(b) = bins.get(&[dx, dy, dz]) {
                        for &j in b {
                            let d = (a.pos - atoms[j].pos).norm_squared();
                            if d <= cutoff * cutoff {
                                visit(j, i, d.sqrt())
                            }
                        }
                    }
                }
            }
        }
        bins.entry([x, y, z]).or_default().push(i)
    }
}
pub fn edges(m: &Model, sites: &[Replica]) -> Vec<Edge> {
    let cut = m
        .metadata
        .iter()
        .filter(|(k, _)| k.starts_with("conn."))
        .filter_map(|(_, v)| v.parse::<f64>().ok())
        .map(|v| 2. * v + 0.48)
        .fold(5.5, f64::max);
    let mut links = vec![];
    let mut visited = HashSet::new();
    pairs(sites, cut, |a, b, d| {
        let (p, q) = (&sites[a], &sites[b]);
        if bonded(m, p, q, d) {
            links.push(Edge { a, b, length: d });
            visited.insert((a, b));
        }
    });
    if !m.bonds.is_empty() {
        let primary: HashMap<_, _> = sites
            .iter()
            .enumerate()
            .filter(|(_, a)| a.primary)
            .map(|(i, a)| (a.site, i))
            .collect();
        for &(i, j) in &m.bonds {
            if let (Some(&a), Some(&b)) = (primary.get(&i), primary.get(&j))
                && !visited.contains(&pair(a, b))
            {
                links.push(Edge {
                    a,
                    b,
                    length: (sites[a].pos - sites[b].pos).norm(),
                })
            }
        }
    }
    if m.metadata.keys().any(|k| k.starts_with("maxbond.")) {
        let limits = sites
            .iter()
            .map(|x| {
                m.metadata
                    .get(&format!("maxbond.{}", m.atoms[x.site].key()))
                    .and_then(|x| x.parse::<usize>().ok())
                    .unwrap_or(usize::MAX)
            })
            .collect::<Vec<_>>();
        let mut used = vec![0usize; sites.len()];
        links.sort_by(|a, b| a.length.total_cmp(&b.length));
        links.retain(|e| {
            if used[e.a] >= limits[e.a] || used[e.b] >= limits[e.b] {
                return false;
            }
            used[e.a] += 1;
            used[e.b] += 1;
            true
        });
        links.sort_by_key(|e| (e.a, e.b));
    }
    links
}
pub fn direct_bonds(m: &Model) -> Vec<(usize, usize)> {
    edges(m, &base(m)).iter().map(|e| (e.a, e.b)).collect()
}
pub fn components(n: usize, bonds: &[Edge]) -> Vec<usize> {
    let mut adj = vec![vec![]; n];
    for b in bonds {
        adj[b.a].push(b.b);
        adj[b.b].push(b.a);
    }
    let mut ids = vec![0; n];
    let mut k = 0;
    for i in 0..n {
        if ids[i] > 0 {
            continue;
        }
        k += 1;
        let mut q = vec![i];
        ids[i] = k;
        while let Some(j) = q.pop() {
            for &a in &adj[j] {
                if ids[a] == 0 {
                    ids[a] = k;
                    q.push(a)
                }
            }
        }
    }
    ids
}
pub fn cell_lines(m: &Model) -> Vec<V> {
    let mut out = vec![];
    for k in 0..8 {
        for axis in 0..3 {
            if (k >> axis) & 1 != 0 {
                continue;
            }
            let p = V::new((k & 1) as f64, ((k >> 1) & 1) as f64, ((k >> 2) & 1) as f64);
            let mut q = p;
            q[axis] = 1.;
            out.push(m.cell.a * p);
            out.push(m.cell.a * q);
        }
    }
    out
}
pub fn unit_sites(m: &Model) -> Vec<Replica> {
    let mut out = vec![];
    let id = identity(m);
    for (i, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
        let start = out.len();
        for op in std::iter::once(id).chain((0..m.ops.len()).filter(|&j| j != id)) {
            let p = m.ops[op].apply(a.p);
            let f = wrap(p);
            if out[start..].iter().any(|q: &Replica| {
                let d = q.frac - f;
                (m.cell.a * d.map(|x| x - x.round())).norm() < 0.002
            }) {
                continue;
            }
            out.push(Replica::new(
                m,
                i,
                op,
                (f - p).map(|x| x.round() as i32).into(),
            ));
        }
    }
    out
}
pub fn neighbors(m: &Model, cell: &[Replica], p: V, r: f64, mut cb: impl FnMut(Replica, f64)) {
    for a in cell {
        m.cell.within(a.frac - p, r, |shift, _, d| {
            let shift = std::array::from_fn(|k| shift[k] + a.shift[k]);
            if d > 0.002 {
                cb(Replica::new(m, a.site, a.op, shift), d)
            }
        })
    }
}
fn rid(a: &Replica) -> (usize, [i64; 3]) {
    (a.site, a.frac.map(|x| (x * 1e5).round() as i64).into())
}
const MAX_SCENE: usize = 120_000;
fn packed(m: &Model, p: &Packing, cell: &[Replica]) -> Result<Vec<Replica>> {
    let mut out = vec![];
    for i in 0..3 {
        let (a, b) = (p.bounds[2 * i], p.bounds[2 * i + 1]);
        ensure!(a >= -20. && b <= 20. && a < b, "无效的堆积范围")
    }
    for a in cell {
        let [x, y, z] = [0, 1, 2].map(|k| {
            let lo = (p.bounds[2 * k] - a.frac[k] - 1e-7).ceil() as i32;
            let hi = (p.bounds[2 * k + 1] - a.frac[k] - 1e-7).ceil() as i32;
            lo..hi
        });
        for i in x {
            for j in y.clone() {
                for k in z.clone() {
                    ensure!(
                        out.len() < MAX_SCENE,
                        "堆积超过 {MAX_SCENE} 个原子，请缩小范围"
                    );
                    out.push(Replica::new(
                        m,
                        a.site,
                        a.op,
                        [a.shift[0] + i, a.shift[1] + j, a.shift[2] + k],
                    ))
                }
            }
        }
    }
    Ok(out)
}
/// Breadth-first growth follows actual transformed bonds. In molecule mode
/// every orbit image is visited at most once per starting component.
fn grow(m: &Model, p: &Packing, cell: &[Replica], out: &mut Vec<Replica>) -> Result<()> {
    let mut seen = out.iter().map(rid).collect::<HashSet<_>>();
    let mut queue = VecDeque::new();
    for a in out.iter() {
        if !m.atoms[a.site].is_q() && (p.chosen.is_empty() || p.chosen.contains(&a.site)) {
            queue.push_back((a.clone(), 0))
        }
    }
    let mut steps = 0usize;
    while let Some((a, depth)) = queue.pop_front() {
        if depth >= p.layers {
            continue;
        }
        steps = steps.saturating_add(cell.len());
        ensure!(steps < 80_000_000, "扩展区域过大，请缩小选择");
        let shell = p.mode == "shell";
        neighbors(
            m,
            cell,
            a.frac,
            if shell { p.radius } else { 5.5 },
            |b, d| {
                if (shell || bonded(m, &a, &b, d)) && seen.insert(rid(&b)) {
                    if !shell {
                        queue.push_back((b.clone(), depth + 1))
                    }
                    out.push(b)
                }
            },
        );
        ensure!(out.len() <= MAX_SCENE, "请减小扩展层数");
    }
    Ok(())
}
pub fn scene(m: &Model, p: &Packing) -> Result<Scene> {
    scene_focused(m, p, &[])
}
/// A measurement or inspection can refer to an image outside the active
/// packing. Include precisely those images for display, leaving the model,
/// connectivity and saved packing parameters untouched.
pub fn scene_focused(m: &Model, p: &Packing, focus: &[Replica]) -> Result<Scene> {
    ensure!(
        p.layers > 0 && p.layers <= 20 && p.radius > 0. && p.radius <= 25.,
        "扩展范围不合法"
    );
    let cell = if p.mode == "asu" {
        vec![]
    } else {
        unit_sites(m)
    };
    let mut sites = match p.mode.as_str() {
        "asu" | "shell" | "grow" => base(m),
        "cell" => cell.clone(),
        "pack" => packed(m, p, &cell)?,
        _ => bail!("未知的扩展方式 {}", p.mode),
    };
    if p.mode == "grow" || p.mode == "shell" || p.complete && p.mode != "asu" {
        grow(m, p, &cell, &mut sites)?
    }
    for xyz in &p.extra {
        let o = Op::parse(xyz)?;
        let op = m
            .ops
            .iter()
            .position(|x| o.eq_mod(x))
            .context("该操作不属于当前空间群")?;
        let shift = (o.t - m.ops[op].t).map(|v| v.round() as i32).into();
        let mut known = sites.iter().map(rid).collect::<HashSet<_>>();
        for (i, a) in m.atoms.iter().enumerate() {
            if !a.is_q() && (p.chosen.is_empty() || p.chosen.contains(&i)) {
                let r = Replica::new(m, i, op, shift);
                if known.insert(rid(&r)) {
                    sites.push(r)
                }
            }
        }
    }
    let normal = sites.len();
    let mut focused = false;
    if !focus.is_empty() {
        let mut known = sites
            .iter()
            .enumerate()
            .map(|(i, r)| (rid(r), i))
            .collect::<HashMap<_, _>>();
        for value in focus {
            if value.site >= m.atoms.len()
                || value.op >= m.ops.len()
                || value.shift.iter().any(|x| x.unsigned_abs() >= 1_000_000)
            {
                continue;
            }
            let q = Replica::new(m, value.site, value.op, value.shift);
            if let Some(&index) = known.get(&rid(&q)) {
                if q.op != sites[index].op || q.shift != sites[index].shift {
                    focused = true;
                    sites[index] = q;
                }
            } else if sites.len() < MAX_SCENE {
                focused = true;
                known.insert(rid(&q), sites.len());
                sites.push(q);
            }
        }
    }
    let temporary = sites.len() - normal;
    ensure!(sites.len() <= MAX_SCENE, "显示原子数超过 {MAX_SCENE}");
    let bonds = edges(m, &sites);
    let groups = components(sites.len(), &bonds);
    Ok(Scene {
        atoms: sites,
        bonds,
        cell: cell_lines(m),
        components: groups,
        temporary,
        focused,
    })
}
pub fn angle(a: V, b: V, c: V) -> Result<f64> {
    ensure!(
        (a - b).norm() > 1e-9 && (c - b).norm() > 1e-9,
        "重合原子无法确定夹角"
    );
    Ok((a - b).angle(&(c - b)).to_degrees())
}
pub fn torsion(a: V, b: V, c: V, d: V) -> Result<f64> {
    let e = (c - b).try_normalize(1e-9).context("中间两点重合")?;
    let u = (a - b) - e * e.dot(&(a - b));
    let w = (d - c) - e * e.dot(&(d - c));
    ensure!(u.norm() > 1e-9 && w.norm() > 1e-9, "共线原子无法确定扭转角");
    Ok(e.cross(&u).dot(&w).atan2(u.dot(&w)).to_degrees())
}
pub fn measure(r: &[V]) -> Result<(f64, &'static str)> {
    match r {
        [a, b] => Ok(((a - b).norm(), "Å")),
        [a, b, c] => Ok((angle(*a, *b, *c)?, "°")),
        [a, b, c, d] => Ok((torsion(*a, *b, *c, *d)?, "°")),
        _ => bail!("请依次选择 2、3 或 4 个原子"),
    }
}
pub fn centre(r: &[V]) -> Result<V> {
    ensure!(!r.is_empty(), "请先选择原子");
    Ok(r.iter().copied().sum::<V>() / r.len() as f64)
}
pub fn axes(r: &[V], plane: bool) -> Result<(V, V, f64)> {
    ensure!(r.len() >= if plane { 3 } else { 2 }, "选取的原子数量不足");
    let c = centre(r)?;
    let cov = r.iter().map(|p| (p - c) * (p - c).transpose()).sum::<M>();
    let eig = cov.symmetric_eigen();
    let mut idx = [0, 1, 2];
    idx.sort_by(|&a, &b| eig.eigenvalues[a].total_cmp(&eig.eigenvalues[b]));
    ensure!(
        eig.eigenvalues[idx[if plane { 1 } else { 2 }]] > 1e-12,
        "无法拟合，原子共线或重合"
    );
    let axis = eig
        .eigenvectors
        .column(idx[if plane { 0 } else { 2 }])
        .into_owned();
    let rms = (r
        .iter()
        .map(|p| {
            if plane {
                (p - c).dot(&axis).powi(2)
            } else {
                (p - c).cross(&axis).norm_squared()
            }
        })
        .sum::<f64>()
        / r.len() as f64)
        .sqrt();
    Ok((c, axis, rms))
}
pub fn best_fit(a: &[V], b: &[V], mirror: bool) -> Result<(M, V, f64)> {
    ensure!(
        a.len() == b.len() && a.len() >= 3,
        "叠合需要两组各至少三个对应原子"
    );
    let (ca, cb) = (centre(a)?, centre(b)?);
    let h = a
        .iter()
        .zip(b)
        .map(|(x, y)| (x - ca) * (y - cb).transpose())
        .sum::<M>();
    let svd = h.svd(true, true);
    ensure!(svd.singular_values[1] > 1e-12, "叠合选点共线");
    let u = svd.u.unwrap();
    let v = svd.v_t.unwrap().transpose();
    let mut correction = M::identity();
    if !mirror && (v * u.transpose()).determinant() < 0. {
        correction[(2, 2)] = -1.
    }
    let r = v * correction * u.transpose();
    let t = cb - r * ca;
    let rms = (a
        .iter()
        .zip(b)
        .map(|(x, y)| (r * x + t - y).norm_squared())
        .sum::<f64>()
        / a.len() as f64)
        .sqrt();
    Ok((r, t, rms))
}
pub fn contacts(m: &Model, sel: &[usize], dist: f64, bonds_only: bool) -> Result<Vec<Value>> {
    ensure!(dist > 0. && dist <= 15., "邻域半径应在 0 到 15 Å");
    let c = unit_sites(m);
    let mut rows = vec![];
    let src = if sel.is_empty() {
        (0..m.atoms.len()).collect::<Vec<_>>()
    } else {
        sel.to_vec()
    };
    ensure!(
        src.len().saturating_mul(c.len()) <= 60_000_000,
        "请选择较少的中心原子"
    );
    for &i in &src {
        let a = &m.atoms[i];
        if a.is_q() {
            continue;
        }
        neighbors(m, &c, a.p, dist, |b, d| {
            let aa = &m.atoms[b.site];
            let bonded = bonded_to(m, i, &b, d);
            if !bonded && a.exclusive(aa) {
                return;
            }
            if bonds_only && !bonded {
                return;
            }
            rows.push(json!({"from":a.key(),"to":aa.key(),"distance":d,"bonded":bonded,"op":m.ops[b.op].xyz(),"shift":b.shift,"source":i,"target":b.site,"frac":b.frac,"gap":d-a.vdw()-aa.vdw()}))
        });
        ensure!(rows.len() < 150000, "近邻条目太多，请缩小半径或选择位点");
    }
    rows.sort_by(|a, b| {
        a["source"]
            .as_u64()
            .cmp(&b["source"].as_u64())
            .then_with(|| {
                a["distance"]
                    .as_f64()
                    .partial_cmp(&b["distance"].as_f64())
                    .unwrap()
            })
    });
    Ok(rows)
}
pub fn h_bonds(m: &Model, max: f64, min_angle: f64) -> Vec<Value> {
    let mut rows = hydrogen_contacts(m, max, min_angle, &[], false);
    if let Some(delta) = m
        .metadata
        .get("geometry.deltai")
        .and_then(|v| v.parse::<f64>().ok())
    {
        let radii = m
            .atoms
            .iter()
            .map(|a| (a.key(), a.cov()))
            .collect::<HashMap<_, _>>();
        rows.retain(|r| {
            let Some(a) = r["A"].as_str().and_then(|a| radii.get(a)) else {
                return false;
            };
            let Some(h) = r["H"].as_str().and_then(|h| radii.get(h)) else {
                return false;
            };
            r["H_A"].as_f64().is_some_and(|d| d < a + h + delta)
        })
    }
    rows
}

pub fn hydrogen_contacts(
    m: &Model,
    max: f64,
    min_angle: f64,
    extra: &[String],
    relative: bool,
) -> Vec<Value> {
    let cell = unit_sites(m);
    let mut rows = vec![];
    let su = crate::uncertainty::GeometrySu::new(m);
    for (i, h) in m.atoms.iter().enumerate().filter(|(_, a)| a.is_h()) {
        let mut near = vec![];
        neighbors(
            m,
            &cell,
            h.p,
            if relative {
                (max + 4.).min(8.)
            } else {
                max + 1.5
            },
            |b, d| {
                let a = &m.atoms[b.site];
                if !a.is_h() && !a.is_q() && !h.exclusive(a) {
                    near.push((b, d))
                }
            },
        );
        near.sort_by(|a, b| a.1.total_cmp(&b.1));
        let Some((donor, dh)) = near.iter().find(|(r, d)| bonded_to(m, i, r, *d)) else {
            continue;
        };
        let d = &m.atoms[donor.site];
        let pivot = Replica::new(m, i, identity(m), [0; 3]);
        for (acc, ha) in &near {
            let a = &m.atoms[acc.site];
            if !matches!(a.el.as_str(), "N" | "O" | "F" | "Cl" | "Br" | "S")
                && !extra.contains(&a.el)
            {
                continue;
            }
            if d.exclusive(a) || *ha < 1.2 {
                continue;
            }
            let da = (donor.pos - acc.pos).norm();
            let limit = if relative {
                d.cov() + a.cov() + max
            } else {
                max
            };
            if da > limit || da < d.cov() + a.cov() + 0.40 {
                continue;
            }
            let ang = angle(donor.pos, pivot.pos, acc.pos).unwrap_or_default();
            if ang >= min_angle {
                let mut op_d = m.ops[donor.op].clone();
                op_d.t += v(donor.shift);
                let mut op_a = m.ops[acc.op].clone();
                op_a.t += v(acc.shift);
                let inv = op_d.inv();
                let rel = Op {
                    r: inv.r * op_a.r,
                    t: inv.apply(op_a.t),
                };
                rows.push(json!({"D":d.key(),"H":h.key(),"A":a.key(),"D_H":dh,"H_A":ha,"D_A":da,"angle":ang,
                    "D_H_su":su.measure(&[donor,&pivot]),"H_A_su":su.measure(&[&pivot,acc]),
                    "D_A_su":su.measure(&[donor,acc]),"angle_su":su.measure(&[donor,&pivot,acc]),
                    "acceptor":acc.desc(m),"donor":donor.desc(m),"acceptor_from_donor":rel.xyz(),"H_site":i}))
            }
        }
    }
    rows
}

pub fn rings(m: &Model, max: usize) -> Vec<Vec<usize>> {
    let mut adj = vec![vec![]; m.atoms.len()];
    for (i, j) in direct_bonds(m) {
        adj[i].push(j);
        adj[j].push(i)
    }
    let mut rings = BTreeSet::new();
    for (i, a) in m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| !a.is_h() && !a.is_q())
    {
        if a.elem().is_some_and(|x| x.metal) {
            continue;
        }
        let mut stack = vec![vec![i]];
        let mut n = 0;
        while let Some(path) = stack.pop() {
            n += 1;
            if n > 16000 {
                break;
            }
            for &j in &adj[*path.last().unwrap()] {
                if j == i && path.len() >= 3 && path[1] < *path.last().unwrap() {
                    rings.insert(path.clone());
                    continue;
                }
                if j <= i
                    || path.len() >= max
                    || path.contains(&j)
                    || m.atoms[j].elem().is_some_and(|x| x.metal)
                {
                    continue;
                }
                if path.len() > 2 && adj[i].contains(path.last().unwrap()) {
                    continue;
                }
                if path.len() > 2 && path[1..path.len() - 1].iter().any(|a| adj[*a].contains(&j)) {
                    continue;
                }
                let mut q = path.clone();
                q.push(j);
                stack.push(q);
            }
        }
    }
    rings.into_iter().collect()
}
