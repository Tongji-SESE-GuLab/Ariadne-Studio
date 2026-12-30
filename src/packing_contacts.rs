//! Chordless cycles and contact geometry in the infinite periodic graph.
use crate::{
    crystal::*,
    edit::{Answer, State, select::ring_match},
    geometry::{self, Replica},
    network::{self, Net, Node},
};
use anyhow::{Result, ensure};
use serde_json::{Value, json};
use std::collections::BTreeSet;

/// Work in actual images, so a walk with nonzero winding is not a ring.
/// Anchor at a minimal ASU index and identify cycles equivalent by symmetry.
pub fn cycles(m: &Model, max: usize) -> Result<Vec<Vec<Replica>>> {
    ensure!((3..=24).contains(&max), "环大小需要在 3 到 24 之间");
    let net = network::analyse(m)?;
    let mut seen = BTreeSet::new();
    let mut hits = Vec::new();
    let allow = |p: Node| {
        let a = &m.atoms[net.site(p)];
        !a.is_h() && !a.is_q() && !a.elem().is_some_and(|e| e.metal)
    };
    let mut steps = 0;
    for start in net.primary(m).filter(|&p| allow(p)) {
        let mut stack = vec![vec![start]];
        while let Some(path) = stack.pop() {
            steps += 1;
            ensure!(steps < 2_000_000, "成环路径过多，请检查元素和连接");
            let tail = *path.last().unwrap();
            if path.len() >= 3 && net.adjacent(tail).any(|p| p == start) {
                if path[1] < tail && seen.insert(key(m, &net, &path)) {
                    hits.push(path.iter().map(|&p| net.image(m, p)).collect())
                }
                continue;
            }
            if path.len() >= max {
                continue;
            }
            for next in net.adjacent(tail) {
                if net.site(next) < net.site(start) || !allow(next) || path.contains(&next) {
                    continue;
                }
                if path
                    .iter()
                    .any(|&x| m.atoms[net.site(next)].exclusive(&m.atoms[net.site(x)]))
                {
                    continue;
                }
                if path.len() > 2
                    && net
                        .adjacent(next)
                        .any(|x| path[1..path.len() - 1].contains(&x))
                {
                    continue;
                }
                let mut forward = path.clone();
                forward.push(next);
                stack.push(forward)
            }
        }
    }
    Ok(hits)
}
fn key(m: &Model, net: &Net, path: &[Node]) -> Vec<(usize, H)> {
    // Absolute fractional positions referred to the same cell as the centre,
    // quantised only to compare space-group images, never for measurements.
    let c = path.iter().map(|&p| net.coord(p)).sum::<V>() / path.len() as f64;
    m.ops
        .iter()
        .map(|op| {
            let offset = op.apply(c).map(|x| (x + 1e-6).floor());
            let mut image = path
                .iter()
                .map(|&p| {
                    (
                        net.site(p),
                        (op.apply(net.coord(p)) - offset)
                            .map(|x| (x * 1e5).round() as i32)
                            .into(),
                    )
                })
                .collect::<Vec<_>>();
            image.sort_unstable();
            image
        })
        .min()
        .unwrap()
}
fn transform(m: &Model, r: &Replica, o: &Op) -> Replica {
    let op = m
        .ops
        .iter()
        .position(|p| p.eq_mod(&o.compose(&m.ops[r.op])))
        .unwrap_or(r.op);
    let shift = (o.apply(r.frac) - m.ops[op].apply(m.atoms[r.site].p))
        .map(|x| x.round() as i32)
        .into();
    Replica::new(m, r.site, op, shift)
}
pub fn label(m: &Model, a: &Replica) -> String {
    if a.primary {
        return m.atoms[a.site].key();
    }
    let [x, y, z] = a.shift.map(|v| v + 5);
    format!("{}@{}_{x}{y}{z}", m.atoms[a.site].key(), a.op + 1)
}
fn labels(m: &Model, a: &[Replica]) -> Vec<String> {
    a.iter().map(|p| label(m, p)).collect()
}
fn operation(m: &Model, a: &Replica) -> Op {
    let o = &m.ops[a.op];
    Op {
        r: o.r,
        t: o.t + v(a.shift),
    }
}
struct Ring {
    group: Vec<Replica>,
    center: V,
    normal: V,
    rms: f64,
}
fn rings(m: &Model, sigma: bool, pattern: &str, broader: bool) -> Result<Vec<Ring>> {
    let mut rings = Vec::new();
    for group in cycles(
        m,
        if pattern.is_empty() && !broader {
            6
        } else {
            12
        },
    )? {
        let sites = group.iter().map(|x| x.site).collect::<Vec<_>>();
        let custom = pattern
            .split(',')
            .filter(|s| !s.is_empty())
            .any(|f| ring_match(m, &sites, f));
        let normal = if sigma {
            (4..=6).contains(&sites.len())
        } else {
            ["C6", "NC5"].iter().any(|s| ring_match(m, &sites, s))
        };
        if !custom && !normal && !(broader && (4..=8).contains(&sites.len())) {
            continue;
        }
        let points = group.iter().map(|a| a.pos).collect::<Vec<_>>();
        let Ok((center, normal, rms)) = geometry::axes(&points, true) else {
            continue;
        };
        let radii = points
            .iter()
            .map(|p| (p - center).norm())
            .collect::<Vec<_>>();
        let mean = radii.iter().sum::<f64>() / radii.len() as f64;
        if mean < 0.1
            || radii
                .iter()
                .any(|&x| (x - mean).abs() > if sigma { 0.2 } else { 0.25 * mean })
        {
            continue;
        }
        // A reproducible face independent of the arbitrary eigenvector sign.
        let normal = if normal[normal.iamax()] < 0. {
            -normal
        } else {
            normal
        };
        if rms
            <= if sigma {
                0.25
            } else if broader {
                0.15
            } else {
                0.05
            }
        {
            rings.push(Ring {
                group,
                center,
                normal,
                rms,
            });
        }
    }
    Ok(rings)
}
pub fn run(s: &mut State, cmd: &str, args: &[&str]) -> Result<Answer> {
    let m = &s.model;
    let mut params = vec![];
    let mut grow = false;
    let mut side = 1;
    let mut all = false;
    let mut pattern = "";
    for &x in args {
        match x {
            "-g" => grow = true,
            "-all" => all = true,
            "-both" if cmd == "pisig" => side = 0,
            "-reverse" if cmd == "pisig" => side = -1,
            _ if x.starts_with("-r=") => pattern = &x[3..],
            _ => params.push(number(x)?),
        }
    }
    if cmd == "rings" {
        let max = params.first().copied().unwrap_or(12.);
        ensure!(
            max.fract() == 0. && params.len() <= 1,
            "rings [最大环大小] [-r=C6,NC5] [-g]"
        );
        let mut rows = vec![];
        let mut extra = BTreeSet::new();
        for cycle in cycles(m, max as usize)? {
            let sites = cycle.iter().map(|a| a.site).collect::<Vec<_>>();
            if !pattern.is_empty() && !pattern.split(',').any(|f| ring_match(m, &sites, f)) {
                continue;
            }
            if grow {
                collect(m, &cycle, &mut extra)
            }
            rows.push(labels(m, &cycle))
        }
        let ans = Answer::data(format!("{} 个独立环", rows.len()), rows);
        return expand(s, grow, extra, vec![], ans);
    }
    let sigma = cmd == "pisig";
    ensure!(params.len() <= 2, "请给出距离和偏移量或夹角");
    let limit = params.first().copied().unwrap_or(4.);
    let bound = params
        .get(1)
        .copied()
        .unwrap_or(if sigma { 25. } else { 3. });
    ensure!(
        (1.0..=15.).contains(&limit) && bound > 0. && bound <= if sigma { 90. } else { 15. },
        "环心距离或偏移范围无效"
    );
    let planes = rings(m, sigma, pattern, all)?;
    ensure!(
        planes
            .len()
            .saturating_mul(if sigma { m.atoms.len() } else { planes.len() })
            .saturating_mul(m.ops.len())
            < 100_000_000,
        "接触组合过多"
    );
    let mut rows = vec![];
    let mut extra = BTreeSet::new();
    let mut marks = vec![];
    let cell = if sigma {
        geometry::unit_sites(m)
    } else {
        vec![]
    };
    for (i, a) in planes.iter().enumerate() {
        let p = m.cell.inv * a.center;
        if sigma {
            geometry::neighbors(m, &cell, p, limit, |b, d| {
                if d < 2.
                    || a.group
                        .iter()
                        .any(|q| m.atoms[q.site].exclusive(&m.atoms[b.site]))
                {
                    return;
                }
                let proj = (b.pos - a.center).dot(&a.normal);
                if (side as f64) * proj < 0. {
                    return;
                }
                let h = proj.abs();
                let ang = (h / d).clamp(0., 1.).acos().to_degrees();
                if ang > bound {
                    return;
                }
                rows.push(json!({"ring1":i+1,"ring_atoms":labels(m,&a.group),"atom":label(m,&b),"site":b.site,
                    "face":if proj>=0.{"+"}else{"−"},"normal":a.normal,"angle":ang,"height":h,"distance":d,"slip":(d*d-h*h).max(0.).sqrt(),"symmetry":operation(m,&b).xyz(),"rms":a.rms}));
                if grow {
                    collect(m, &a.group, &mut extra);
                    collect(m, std::slice::from_ref(&b), &mut extra);
                    marks.push(mark(a.center, b.pos, d))
                }
            });
        } else {
            for (j, b) in planes.iter().enumerate().skip(i) {
                let mut seen = BTreeSet::new();
                for o in &m.ops {
                    let n = m.cell.a * o.r * m.cell.inv * b.normal;
                    let ang = n.dot(&a.normal).abs().clamp(0., 1.).acos().to_degrees();
                    m.cell.within(o.apply(m.cell.inv*b.center)-p,limit,|shift,delta,d|{
                        let h=delta.dot(&a.normal).abs();
                        let slip=(d*d-h*h).max(0.).sqrt();
                        if h<1.||slip>bound{return}
                        let op=Op{r:o.r,t:o.t+v(shift)};
                        let image=b.group.iter().map(|q|transform(m,q,&op)).collect::<Vec<_>>();
                        let mut key=image.iter().map(|q|(q.site,q.pos.map(|x|(1e4*x).round()as i64).as_slice().to_vec())).collect::<Vec<_>>();
                        key.sort_unstable();if !seen.insert(key){return}
                        if a.group.iter().any(|q|image.iter().any(|r|m.atoms[q.site].exclusive(&m.atoms[r.site]))){return}
                        rows.push(json!({"ring1":i+1,"ring2":j+1,"a":a.group.iter().map(|x|x.site).collect::<Vec<_>>(),"b":b.group.iter().map(|x|x.site).collect::<Vec<_>>(),
                            "symmetry":o.xyz(),"shift":shift,"operation":op.xyz(),"angle":ang,"distance":d,"height":h,"slip":slip,
                            "ring_atoms":labels(m,&a.group),"other_ring":labels(m,&image),"rms":[a.rms,b.rms]}));
                        if grow{collect(m,&a.group,&mut extra);collect(m,&image,&mut extra);marks.push(mark(a.center,a.center+delta,d))}
                    })
                }
            }
        }
    }
    rows.sort_by(|a, b| {
        a["distance"]
            .as_f64()
            .unwrap()
            .total_cmp(&b["distance"].as_f64().unwrap())
    });
    let label = if sigma { "环面近邻" } else { "环对" };
    let ans = Answer::data(
        format!("{} 个{label} · {} 个环面", rows.len(), planes.len()),
        rows,
    );
    expand(s, grow, extra, marks, ans)
}
fn mark(a: V, b: V, d: f64) -> Value {
    json!({"label":format!("{d:.3} Å"),"points":[a,b],"kind":"ring-contact"})
}
fn collect(m: &Model, group: &[Replica], extra: &mut BTreeSet<String>) {
    for r in group.iter().filter(|q| !q.primary) {
        extra.insert(operation(m, r).xyz());
    }
}
fn expand(
    s: &mut State,
    grow: bool,
    extra: BTreeSet<String>,
    lines: Vec<Value>,
    ans: Answer,
) -> Result<Answer> {
    if !grow {
        return Ok(ans);
    }
    ensure!(
        extra.len().saturating_mul(s.model.atoms.len()) <= 120000 && lines.len() <= 3000,
        "请缩小搜索范围再展开"
    );
    s.view.lines.retain(|q| q["kind"] != "ring-contact");
    s.view.lines.extend(lines);
    let packing = &mut s.view.packing;
    packing.chosen.clear();
    for op in extra {
        if !packing.extra.contains(&op) {
            packing.extra.push(op)
        }
    }
    Ok(ans.remember())
}
