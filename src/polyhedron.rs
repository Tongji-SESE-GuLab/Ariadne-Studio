//! Local environments retain the symmetry operator and translation of each
//! ligand. Conformers in an assembly contribute to separate polyhedra.
use crate::{crystal::*, geometry::*, uncertainty::GeometrySu};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::collections::{BTreeMap, BTreeSet};

pub fn shells(m: &Model, sites: &[Replica], i: usize) -> Result<Vec<Vec<Replica>>> {
    let pos = m.atoms[i].p;
    let mut adj = vec![];
    neighbors(m, sites, pos, 5.5, |r, d| {
        if bonded_to(m, i, &r, d) {
            adj.push(r)
        }
    });
    let mut options = BTreeMap::<String, BTreeSet<i32>>::new();
    for r in &adj {
        let a = &m.atoms[r.site];
        if a.part != 0 {
            options
                .entry(a.assembly.clone())
                .or_default()
                .insert(a.part);
        }
    }
    let mut sets = vec![adj];
    for (assembly, parts) in options {
        if parts.len() < 2 {
            continue;
        }
        ensure!(
            sets.len() * parts.len() <= 256,
            "无序组合过多，请先选择构型"
        );
        let mut expanded = vec![];
        for set in sets {
            for &part in &parts {
                expanded.push(
                    set.iter()
                        .filter(|r| {
                            let a = &m.atoms[r.site];
                            a.assembly != assembly || a.part == 0 || a.part == part
                        })
                        .cloned()
                        .collect(),
                )
            }
        }
        sets = expanded;
    }
    for set in &mut sets {
        set.sort_by(|a, b| {
            (a.pos - m.cell.a * pos)
                .norm_squared()
                .total_cmp(&(b.pos - m.cell.a * pos).norm_squared())
        });
        if let Some(n) = m
            .metadata
            .get(&format!("maxbond.{}", m.atoms[i].key()))
            .and_then(|n| n.parse().ok())
        {
            set.truncate(n)
        }
    }
    Ok(sets)
}

fn tetra(a: V, b: V, c: V, d: V) -> f64 {
    (a - d).dot(&(b - d).cross(&(c - d))).abs() / 6.
}
/// Triangulate each supporting plane once. Coplanar points are reduced to
/// their 2D monotone-chain hull before summing the pyramids to the centroid.
pub fn hull(p: &[V]) -> Vec<[usize; 3]> {
    let mut triangles = vec![];
    let mut seen = BTreeSet::new();
    for k in 2..p.len() {
        for j in 1..k {
            for i in 0..j {
                let Some(n) = (p[j] - p[i]).cross(&(p[k] - p[i])).try_normalize(1e-10) else {
                    continue;
                };
                let mut face = vec![];
                let mut sign = 0;
                for (t, q) in p.iter().enumerate() {
                    let d = n.dot(&(q - p[i]));
                    if d.abs() < 1e-8 {
                        face.push(t);
                        continue;
                    }
                    let s = if d < 0. { -1 } else { 1 };
                    if s * sign < 0 {
                        sign = 0;
                        break;
                    }
                    sign = s;
                }
                if sign == 0 || !seen.insert(face.clone()) {
                    continue;
                }
                let normal = -n * sign as f64;
                let x = (p[j] - p[i]).normalize();
                let y = normal.cross(&x);
                face.sort_by(|&a, &b| {
                    p[a].dot(&x)
                        .total_cmp(&p[b].dot(&x))
                        .then_with(|| p[a].dot(&y).total_cmp(&p[b].dot(&y)))
                });
                let mut poly = Vec::<usize>::new();
                for rev in [false, true] {
                    let k = poly.len();
                    for j in 0..face.len() {
                        let a = face[if rev { face.len() - 1 - j } else { j }];
                        while poly.len() >= k + 2 {
                            let (b, c) = (p[poly[poly.len() - 2]], p[*poly.last().unwrap()]);
                            if (c - b).cross(&(p[a] - b)).dot(&normal) > 1e-10 {
                                break;
                            }
                            poly.pop();
                        }
                        poly.push(a);
                    }
                    poly.pop();
                }
                for t in 2..poly.len() {
                    triangles.push([poly[0], poly[t - 1], poly[t]])
                }
            }
        }
    }
    triangles
}
fn reduced(p: &[V], normalized: bool) -> Vec<V> {
    p[1..]
        .iter()
        .map(|q| {
            if normalized {
                (q - p[0]).normalize()
            } else {
                q - p[0]
            }
        })
        .collect()
}
fn volume(p: &[V], faces: &[[usize; 3]]) -> f64 {
    match p {
        [a, b, c] => tetra(*a, *b, *c, V::zeros()),
        [a, b, c, d] => tetra(*a, *b, *c, *d),
        _ => {
            let center = p.iter().copied().sum::<V>() / p.len() as f64;
            faces
                .iter()
                .map(|&[a, b, c]| tetra(p[a], p[b], p[c], center))
                .sum()
        }
    }
}
pub fn volumes(m: &Model, sel: &[usize], normalized: bool) -> Result<Vec<Value>> {
    let sites = unit_sites(m);
    let mut rows = vec![];
    ensure!(
        sel.len().saturating_mul(sites.len()) <= 60_000_000,
        "请选择局部配位环境"
    );
    let su = GeometrySu::new(m);
    for &i in sel {
        let a = &m.atoms[i];
        if a.is_h() || a.is_q() {
            continue;
        }
        for shell in shells(m, &sites, i)? {
            let n = shell.len();
            if n < 3 {
                continue;
            }
            ensure!(n <= 48, "{} 具有 {n} 个近邻，请调整成键阈值", a.key());
            let points = std::iter::once((i, M::identity(), a.p))
                .chain(shell.iter().map(|b| (b.site, m.ops[b.op].r, b.frac)))
                .collect::<Vec<_>>();
            let xyz = points.iter().map(|a| m.cell.a * a.2).collect::<Vec<_>>();
            let p = reduced(&xyz, normalized);
            let faces = if n > 4 { hull(&p) } else { vec![] };
            let v = volume(&p, &faces);
            let esd = su.scalar(&points, false, |q| {
                Some(volume(&reduced(q, normalized), &faces))
            });
            let mut comp = v;
            if n > 4 {
                let mut all = Vec::new();
                for k in 2..n {
                    for j in 1..k {
                        for i in 0..j {
                            all.push(tetra(p[i], p[j], p[k], V::zeros()))
                        }
                    }
                }
                all.sort_by(|a, b| b.total_cmp(a));
                comp = all.iter().take((n - 2) * 2).sum();
            }
            let sum = (n == 3)
                .then(|| (p[0].angle(&p[1]) + p[0].angle(&p[2]) + p[1].angle(&p[2])).to_degrees());
            let distances = xyz[1..]
                .iter()
                .map(|q| (q - xyz[0]).norm())
                .collect::<Vec<_>>();
            let mean = distances.iter().sum::<f64>() / n as f64;
            let distortion = distances
                .iter()
                .map(|&d| (d / mean - 1.).abs())
                .sum::<f64>()
                / n as f64;
            let labels = shell
                .iter()
                .map(|r| {
                    if r.primary {
                        m.atoms[r.site].key()
                    } else {
                        format!(
                            "{}@{}",
                            m.atoms[r.site].key(),
                            r.desc(m)["code"].as_str().unwrap()
                        )
                    }
                })
                .collect::<Vec<_>>();
            rows.push(json!({"site":i,"atom":a.key(),"coordination":n,"volume":v,"su":esd,"olex_volume":comp,
                "unit":if normalized{"1"}else{"Å³"},"angle_sum":sum,"mean_bond":mean,"distortion":distortion,"ligands":labels,"uncertainty":crate::uncertainty::method(m)}));
        }
    }
    Ok(rows)
}

pub fn lowdin(cell: &Cell) -> Value {
    let eig = (cell.a.transpose() * cell.a).symmetric_eigen();
    let root = eig.eigenvectors
        * M::from_diagonal(&eig.eigenvalues.map(f64::sqrt))
        * eig.eigenvectors.transpose();
    json!({"lengths":root.diagonal(),"symmetric_basis":root,"rotation":root*cell.inv})
}
