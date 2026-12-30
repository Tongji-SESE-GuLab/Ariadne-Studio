//! Ligand sterics evaluated in the Cartesian frame of the physical images.
use crate::{
    crystal::*,
    geometry::{self, Replica},
    network::{Net, analyse},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet, VecDeque};

fn is_metal(a: &Atom) -> bool {
    a.elem().is_some_and(|e| e.metal)
}
fn allow(a: &Atom, part: Option<i32>) -> bool {
    !a.is_q() && (a.part == 0 || part.is_none_or(|p| a.part == p))
}
fn opt(args: &[&str], key: &str, def: f64) -> Result<f64> {
    Ok(args
        .iter()
        .find_map(|v| v.strip_prefix(key))
        .map(number)
        .transpose()?
        .unwrap_or(def))
}
fn part(args: &[&str]) -> Result<Option<i32>> {
    args.iter()
        .find_map(|v| v.strip_prefix("-part="))
        .map(|v| Ok(v.parse()?))
        .transpose()
}
fn physical(m: &Model, net: &Net, node: usize, t: H) -> Replica {
    let a = &net.replicas[node];
    Replica::new(m, a.site, a.op, std::array::from_fn(|k| a.shift[k] + t[k]))
}
fn plus(a: H, b: H) -> H {
    std::array::from_fn(|k| a[k] + b[k])
}

/// Follow one independent substituent without collapsing translation-related copies.
/// A ring joining two P substituents would not define three separate half-angles.
fn branch(
    m: &Model,
    net: &Net,
    root: usize,
    first: (usize, H),
    part: Option<i32>,
) -> Result<Vec<(Replica, Option<V>)>> {
    let mut seen = BTreeMap::new();
    let mut q = VecDeque::from([first]);
    let mut result = vec![];
    while let Some((i, shift)) = q.pop_front() {
        if let Some(old) = seen.insert(i, shift) {
            ensure!(old == shift, "该支链跨晶胞无限延伸");
            continue;
        }
        let p = physical(m, net, i, shift);
        let a = &m.atoms[p.site];
        let mut nbr = vec![];
        for &(j, step) in &net.edges[i] {
            let site = &m.atoms[net.replicas[j].site];
            let to = plus(shift, step);
            if !allow(site, part) || is_metal(site) {
                continue;
            }
            nbr.push(physical(m, net, j, to).pos);
            if j == root {
                ensure!(
                    to == [0; 3] && (i, shift) == first,
                    "支链闭合到另一取代基或周期副本"
                );
            } else {
                q.push_back((j, to))
            }
        }
        let parent = if a.is_h() {
            ensure!(nbr.len() == 1, "{} 不具有唯一的母原子", a.key());
            Some(nbr[0])
        } else {
            None
        };
        result.push((p, parent));
    }
    Ok(result)
}
fn cone(m: &Model, net: &Net, i: usize, part: Option<i32>, mp: f64, ch: f64) -> Result<Value> {
    let root = net
        .replicas
        .iter()
        .position(|q| q.site == i)
        .context("未找到该位点")?;
    let p = &net.replicas[root];
    let (metal, groups): (Vec<_>, Vec<_>) = net.edges[root]
        .iter()
        .copied()
        .filter(|&(j, _)| allow(&m.atoms[net.replicas[j].site], part))
        .partition(|&(j, _)| is_metal(&m.atoms[net.replicas[j].site]));
    ensure!(
        groups.len() == 3 && metal.len() <= 1,
        "需要三个单独的取代基和至多一个金属邻居"
    );
    let cent = groups
        .iter()
        .map(|&(j, t)| physical(m, net, j, t).pos)
        .sum::<V>()
        / 3.;
    let metal = metal.first().map(|&(j, t)| physical(m, net, j, t));
    let towards = metal.as_ref().map_or(p.pos - cent, |a| a.pos - p.pos);
    let apex = p.pos + towards.try_normalize(1e-9).context("无法确定金属方向")? * mp;
    let mut groups_out = vec![];
    let mut total = 0.;
    for &(j, t) in &groups {
        let sites = branch(m, net, root, (j, t), part)?;
        let mut hits = vec![];
        for (site, parent) in &sites {
            let Some(o) = parent else { continue };
            let point = o + (site.pos - o).normalize() * ch;
            let r = (point - apex).norm();
            ensure!(r > 1., "氢球与锥顶重叠，请检查几何");
            let half = ((point - apex).angle(&(p.pos - apex)) + (1. / r).asin()).to_degrees();
            hits.push((half, site));
        }
        let (half, h) = hits
            .iter()
            .max_by(|a, b| a.0.total_cmp(&b.0))
            .context("取代基缺少氢原子，请先补氢")?;
        total += half;
        groups_out.push(json!({"start":sites[0].0.desc(m),"count":sites.len(),"hydrogens":hits.len(),"limiting_H":h.desc(m),"half_angle_deg":half}))
    }
    Ok(
        json!({"atom":m.atoms[i].key(),"site":i,"angle_deg":2.*total/3.,"groups":groups_out,
        "metal":metal.as_ref().map(|a|a.desc(m)),"M_P_A":mp,"C_H_A":ch,"H_radius_A":1.,"apex":apex,"P":p.pos}),
    )
}
pub fn tolman(m: &Model, sel: &[usize], args: &[&str]) -> Result<Value> {
    let mp = opt(args, "-mpd=", 2.28)?;
    let ch = opt(args, "-chd=", 0.96)?;
    ensure!(
        (0.5..=5.).contains(&mp) && (0.3..=2.).contains(&ch),
        "请检查 M–P、C–H 距离"
    );
    let part = part(args)?;
    let net = analyse(m)?;
    let mut rows = vec![];
    for (i, a) in m
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, a)| a.el == "P" && allow(a, part) && (sel.is_empty() || sel.contains(i)))
    {
        rows.push(
            cone(m, &net, i, part, mp, ch)
                .unwrap_or_else(|e| json!({"atom":a.key(),"site":i,"issue":e.to_string()})),
        )
    }
    ensure!(!rows.is_empty(), "模型中需要含有 P 的膦配体");
    Ok(json!(rows))
}

/// Integrate the union of sphere intersections analytically along each ray.
/// The equal-area angular grid uses z=cos(theta) and azimuth, per octant.
fn occupied(centers: &[(V, f64)], r: f64, n: usize) -> [f64; 8] {
    let mut out = [0.; 8];
    let mut spans: Vec<(f64, f64)> = Vec::new();
    let unit = 1. / n as f64;
    let (mut sin, mut cos) = (vec![], vec![]);
    for j in 0..n {
        let (s, c) = (std::f64::consts::FRAC_PI_2 * (j as f64 + 0.5) * unit).sin_cos();
        sin.push(s);
        cos.push(c)
    }
    for i in 0..n {
        let z = (i as f64 + 0.5) * unit;
        let t = (1. - z * z).sqrt();
        for j in 0..n {
            let d = V::new(t * cos[j], t * sin[j], z);
            for (k, total) in out.iter_mut().enumerate() {
                let mut d = d;
                for a in 0..3 {
                    if k & (1 << a) != 0 {
                        d[a] *= -1.
                    }
                }
                spans.clear();
                for &(p, b) in centers {
                    let proj = p.dot(&d);
                    let disc = proj * proj - b;
                    if disc <= 0. {
                        continue;
                    }
                    let dx = disc.sqrt();
                    let lo = (proj - dx).max(0.);
                    let hi = (proj + dx).min(r);
                    if lo < hi {
                        spans.push((lo, hi))
                    }
                }
                spans.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
                let mut right: f64 = 0.;
                for &(lo, hi) in &spans {
                    if hi > right {
                        *total += hi.powi(3) - lo.max(right).powi(3);
                        right = hi
                    }
                }
            }
        }
    }
    out.map(|a| 100. * a * unit * unit / r.powi(3))
}
pub fn buried(m: &Model, centers: &[(usize, M, V)], args: &[&str]) -> Result<Value> {
    ensure!(
        (1..=3).contains(&centers.len()),
        "vbur 中心 [z轴原子] [xz平面原子]"
    );
    let r = opt(args, "-r=", 3.5)?;
    let scale = opt(args, "-scale=", 1.17)?;
    ensure!(
        (0.5..=12.).contains(&r) && (0.2..=3.).contains(&scale),
        "球半径为 0.5 至 12 Å，缩放系数为 0.2 至 3"
    );
    let part = part(args)?;
    let with_h = args.contains(&"-h");
    let origin = centers[0].2;
    let point = m.cell.a * origin;
    let z = if let Some(v) = centers.get(1) {
        (m.cell.a * (v.2 - origin))
            .try_normalize(1e-6)
            .context("z 轴方向未定义")?
    } else {
        V::z()
    };
    let axis = centers
        .get(2)
        .map(|t| m.cell.a * (t.2 - origin))
        .unwrap_or(if z.x.abs() < 0.95 { V::x() } else { V::y() });
    let y = z
        .cross(&axis)
        .try_normalize(1e-6)
        .context("请用三个不共线的原子指定坐标系")?;
    let x = y.cross(&z);
    let frame = M::from_columns(&[x, y, z]);
    let units = geometry::unit_sites(m);
    let mut spheres = vec![];
    let mut used = vec![];
    let radius = units
        .iter()
        .map(|q| m.atoms[q.site].vdw() * scale)
        .fold(0., f64::max);
    let center = &m.atoms[centers[0].0];
    let mut alts = BTreeMap::<String, BTreeSet<i32>>::new();
    geometry::neighbors(m, &units, origin, r + radius, |q, d| {
        let a = &m.atoms[q.site];
        let rad = a.vdw() * scale;
        if d >= r + rad
            || !allow(a, part)
            || a.is_h() && !with_h
            || is_metal(a) && !args.contains(&"-metals")
            || a.exclusive(center)
        {
            return;
        }
        if a.part != 0 {
            alts.entry(a.assembly.clone()).or_default().insert(a.part);
        }
        let p = frame.transpose() * (q.pos - point);
        spheres.push((p, p.norm_squared() - rad * rad));
        used.push(
            json!({"label":a.key(),"code":q.desc(m)["code"],"r_A":rad,"pos":p,"occupancy":a.occ}),
        );
    });
    ensure!(
        alts.values().all(|x| x.len() <= 1),
        "不同 PART 在球内重叠，请用 -part=1 等指定构象"
    );
    let n = args
        .iter()
        .find_map(|x| x.strip_prefix("-n="))
        .map(str::parse)
        .transpose()?
        .unwrap_or(80usize);
    ensure!(
        (8..=512).contains(&n) && spheres.len() * n * n <= 20_000_000,
        "请调节 -n 角度积分网格大小（8 至 512）"
    );
    let fine = occupied(&spheres, r, n);
    let coarse = occupied(&spheres, r, n / 2);
    let total = fine.iter().sum::<f64>() / 8.;
    let diff = (coarse.iter().sum::<f64>() / 8. - total).abs();
    let volume = 4. / 3. * std::f64::consts::PI * r.powi(3);
    Ok(
        json!({"center":center.key(),"position":point,"buried_pct":total,"free_pct":100.-total,"buried_A3":volume*total/100.,
        "probe_A":r,"vdw_scale":scale,"include_H":with_h,"basis":[x,y,z],"octants":["+++","-++","+-+","--+","++-","-+-","+--","---"],
        "octant_pct":fine,"sampling_delta_pct":diff,"directions":8*n*n,"spheres":used}),
    )
}
