//! Exact affine relationships for site diagnostics and symmetry editing.
use super::*;
use crate::{native::params, recognize};
use std::sync::LazyLock;

pub fn site(m: &Model, i: usize, p: V) -> Value {
    let a = &m.atoms[i];
    let mut ops = vec![];
    let mut rotations = vec![];
    for op in &m.ops {
        let delta = op.apply(p) - p;
        let shift = delta.map(f64::round);
        if (m.cell.a * (delta - shift)).norm() > 0.002 {
            continue;
        }
        ops.push(
            Op {
                r: op.r,
                t: op.t - shift,
            }
            .xyz(),
        );
        rotations.push(m.cell.a * op.r * m.cell.inv);
    }
    let xyz = params::xyz_basis(m, &rotations, &[false; 5], M::zeros());
    let adp = params::adp_basis(&rotations)
        .into_iter()
        .map(|b| m.cell.cif_u(b))
        .collect::<Vec<_>>();
    let norm = |row: &mut [f64]| {
        let peak = row.iter().copied().map(f64::abs).fold(0., f64::max);
        if peak > 0. {
            for x in row {
                *x /= peak;
                if x.abs() < 1e-8 {
                    *x = 0.
                }
            }
        }
    };
    let abc = xyz
        .iter()
        .map(|v| {
            let mut x: [f64; 3] = (*v).into();
            norm(&mut x);
            x
        })
        .collect::<Vec<_>>();
    let u = adp
        .iter()
        .copied()
        .map(|mut row| {
            norm(&mut row);
            row
        })
        .collect::<Vec<_>>();
    let mult = m.ops.len() / ops.len().max(1);
    json!({"site":i,"atom":a.key(),"frac":p,"degeneracy":ops.len(),"mult":mult,"sof_multiplier":mult as f64/m.ops.len() as f64,
        "site_operations":ops,"free_xyz":xyz.len(),"free_uij":adp.len(),"xyz_basis":abc,"uij_basis":u})
}
fn degen(s: &State, t: &[&str]) -> Result<Answer> {
    let labels = t
        .iter()
        .copied()
        .filter(|q| !q.starts_with('-'))
        .collect::<Vec<_>>();
    let m = &s.model;
    let each = labels.is_empty() && s.selection.is_empty();
    let points = if each {
        select::points(s, &["all"])?
    } else {
        select::points(s, &labels)?
    };
    let data = points
        .into_iter()
        .filter(|p| !m.atoms[p.0].is_q())
        .filter(|q| t.contains(&"-all") || m.mult(q.2) < m.ops.len())
        .map(|(i, _, pos)| site(m, i, pos))
        .collect::<Vec<_>>();
    Ok(Answer::data(
        format!("位点对称性 · {} 个位点", data.len()),
        data,
    ))
}
pub fn remove_inversion(m: &Model) -> Result<String> {
    if !m.centrosymmetric() {
        return Ok(match_group(&m.ops)
            .map(|g| g.short.clone())
            .unwrap_or(m.group.clone()));
    }
    let proper = m
        .ops
        .iter()
        .filter(|q| q.r.determinant() > 0.)
        .cloned()
        .collect::<Vec<_>>();
    let best = match_group(&proper)
        .or_else(|| {
            GROUPS
                .iter()
                .filter(|g| g.ops.len() == proper.len())
                .find(|g| {
                    let table = group_ops(g);
                    table
                        .iter()
                        .all(|p| p.r.determinant() > 0. && proper.iter().any(|q| q.r == p.r))
                        && recognize::origin(&m.cell, &proper, &table, 0.0001).is_some()
                })
        })
        .context("未找到匹配的正旋转子群")?;
    Ok(best.short.clone())
}
fn add_inversion(s: &mut State, t: &[&str]) -> Result<Answer> {
    ensure!(
        t.first()
            .is_some_and(|v| matches!(*v, "-1" | "~1" | "inv" | "inversion")),
        "addse -1 [-e=0.10]"
    );
    ensure!(!s.model.centrosymmetric(), "当前模型已有反演中心");
    let eps = t
        .iter()
        .find_map(|v| v.strip_prefix("-e="))
        .map(number)
        .transpose()?
        .unwrap_or(0.1);
    let count = s.model.ops.len();
    let old = s.model.ops.clone();
    if count != 1 {
        transform::run(s, "p1", &[])?;
    }
    let f = recognize::recognize(&s.model, eps, true)?;
    let (g, shift, rms) = f
        .candidates
        .iter()
        .find(|(g, _, _)| {
            if g.ops.len() != count * 2 {
                return false;
            }
            let ops = group_ops(g);
            ops.iter().any(|p| (p.r + M::identity()).norm() < 1e-6)
                && old.iter().all(|q| ops.iter().any(|p| p.r == q.r))
        })
        .context("在给定容差下没有找到与全部位点匹配的反演中心")?;
    let model = recognize::project(&s.model, g, *shift, eps)?;
    s.replace_model(model);
    s.clear_mask();
    let mut a = Answer::mutation(format!(
        "加入反演中心，空间群 {}，原点偏移 {:.5} {:.5} {:.5}",
        g.xhm, shift[0], shift[1], shift[2]
    ));
    a.payload = json!({"group":g.xhm,"origin_shift":shift,"rms_A":rms});
    Ok(a)
}
/// Match screw axes and glide planes from the translational component in
/// the invariant subspace. Retain the direction in the Hermann–Mauguin setting.
fn elements(ops: &[Op]) -> BTreeSet<String> {
    let mut out = BTreeSet::new();
    let half = |x: f64| (x - 0.5).abs() < 1e-5;
    let quarter = |x: f64| ((x - 0.5).abs() - 0.25).abs() < 1e-5;
    for op in ops {
        let r = op.r;
        let t = wrap(op.t);
        if r == M::identity() {
            continue;
        }
        if r == M::from_diagonal(&r.diagonal()) {
            let minus = (0..3).filter(|&i| r[(i, i)] < 0.).collect::<Vec<_>>();
            if minus.len() == 2 {
                let axis = (0..3).find(|i| !minus.contains(i)).unwrap();
                if half(t[axis]) {
                    out.insert(["21--", "-21-", "--21"][axis].into());
                }
            } else if minus.len() == 1 {
                let axis = minus[0];
                let j = (axis + 1) % 3;
                let k = (axis + 2) % 3;
                let code = if half(t[j]) && half(t[k]) {
                    'n'
                } else if quarter(t[j]) && quarter(t[k]) {
                    'd'
                } else if half(t[j]) {
                    ['a', 'b', 'c'][j]
                } else if half(t[k]) {
                    ['a', 'b', 'c'][k]
                } else {
                    continue;
                };
                let mut name = ['-'; 3];
                name[axis] = code;
                out.insert(name.iter().collect());
            }
        } else if r[(2, 2)] == 1.
            && r[(1, 0)] == 1.
            && r.determinant() > 0.
            && r[(0, 2)] == 0.
            && r[(1, 2)] == 0.
        {
            let n = match r.trace().round() as i32 {
                0 => 3,
                1 => 4,
                2 => 6,
                _ => continue,
            };
            let m = (t.z * n as f64).round() as i32;
            if m > 0 && m < n && (t.z - m as f64 / n as f64).abs() < 1e-6 {
                out.insert(format!("{n}{m}"));
            }
        }
    }
    for (higher, lower) in [
        ("41", "--21"),
        ("43", "--21"),
        ("61", "--21"),
        ("63", "--21"),
        ("65", "--21"),
        ("61", "31"),
        ("62", "32"),
        ("64", "31"),
        ("65", "32"),
    ] {
        if out.contains(higher) {
            out.remove(lower);
        }
    }
    out
}
fn sainfo(t: &[&str]) -> Result<Answer> {
    static SETS: LazyLock<Vec<BTreeSet<String>>> =
        LazyLock::new(|| GROUPS.iter().map(|g| elements(&group_ops(g))).collect());
    let query = t
        .iter()
        .map(|x| x.to_ascii_lowercase().replace('~', "-").replace('_', ""))
        .collect::<BTreeSet<_>>();
    for k in &query {
        ensure!(SETS.iter().any(|a| a.contains(k)), "未知螺旋轴或滑移面 {k}")
    }
    let mut matches = GROUPS
        .iter()
        .zip(SETS.iter())
        .filter_map(|(g, set)| {
            let n = query.intersection(set).count();
            if query.is_empty() && !set.is_empty() || !query.is_empty() && n == 0 {
                return None;
            }
            let exact = *set == query;
            Some((
                !exact,
                query.len() - n,
                g.no,
                json!({"group":g.xhm,"system":g.system,"number":g.no,"exact":exact,
             "matched":n,"symmetry_elements":set,"reference":g.reference}),
            ))
        })
        .collect::<Vec<_>>();
    matches.sort_by_key(|v| (v.0, v.1, v.2));
    Ok(Answer::data(
        "螺旋轴与滑移面匹配",
        matches.into_iter().map(|q| q.3).collect::<Vec<_>>(),
    ))
}

fn standardise(s: &mut State, distance: bool) -> Result<Answer> {
    let m = &mut s.model;
    let mut applied = vec![];
    for atom in &m.atoms {
        let mut op = Op::identity();
        op.t = -atom.p.map(f64::floor);
        let mut best = op.apply(atom.p);
        for q in &m.ops {
            let t = q.apply(atom.p);
            let f = wrap(t);
            let earlier = if distance {
                (m.cell.a * f).norm_squared() < (m.cell.a * best).norm_squared()
            } else {
                (0..3)
                    .find(|&i| (f[i] - best[i]).abs() > 1e-9)
                    .is_some_and(|i| f[i] < best[i])
            };
            if earlier {
                op = Op {
                    r: q.r,
                    t: q.t - t.map(f64::floor),
                };
                best = f
            }
        }
        applied.push(op)
    }
    // A riding site follows the parent's frame so that AFIX stays unbroken.
    let mut parent: Option<usize> = None;
    for (i, a) in m.atoms.iter().enumerate() {
        if a.is_h() && a.afix != 0 {
            if let Some(j) = parent {
                applied[i] = applied[j].clone()
            }
        } else if !a.is_h() && !a.is_q() {
            parent = Some(i)
        }
    }
    reframe(m, &applied)?;
    s.view.packing = Default::default();
    s.picked.clear();
    Ok(Answer::mutation("已更新等价位置、热张量和几何限制"))
}
fn exact(a: &Op, b: &Op) -> Op {
    Op {
        r: a.r * b.r,
        t: a.apply(b.t),
    }
}
pub(super) fn reframe(m: &mut Model, ops: &[Op]) -> Result<()> {
    ensure!(ops.len() == m.atoms.len(), "位点与对称操作数不一致");
    if ops
        .windows(2)
        .any(|q| (q[0].r - q[1].r).norm() + (q[0].t - q[1].t).norm() > 1e-8)
    {
        io::same::explicit(m)?;
    }
    let rows = io::scoped::cards(m)?;
    let mut replacements = vec![];
    for line in &rows {
        let key = io::shelx::key(line);
        if !matches!(
            key.as_str(),
            "FREE"
                | "BIND"
                | "DFIX"
                | "SADI"
                | "DANG"
                | "FLAT"
                | "CHIV"
                | "HTAB"
                | "RTAB"
                | "MPLA"
                | "CONF"
                | "AANGLE"
                | "ATORSION"
                | "DELU"
                | "SIMU"
                | "RIGU"
        ) {
            replacements.push(line.clone());
            continue;
        }
        let mut prefix = vec![];
        let mut names = vec![];
        for w in line.split_whitespace() {
            if prefix.is_empty() || key == "RTAB" && prefix.len() == 1 || number(w).is_ok() {
                prefix.push(w.to_owned());
                continue;
            }
            let Ok((i, op)) = io::scoped::site_op(m, w) else {
                names.clear();
                break;
            };
            names.push((i, exact(&op, &ops[i].inv())));
        }
        if names.is_empty() {
            replacements.push(line.clone());
            continue;
        }
        let pairs = matches!(key.as_str(), "FREE" | "BIND" | "DFIX" | "SADI" | "DANG");
        for (j, (i, op)) in names.iter().enumerate() {
            let anchor = if pairs { j / 2 * 2 } else { 0 };
            let rel = io::scoped::relative(&names[anchor].1, op);
            let suffix = hgroup::eqiv(m, &rel);
            prefix.push(format!("{}{suffix}", m.atoms[*i].key()));
        }
        replacements.push(prefix.join(" "))
    }
    let mut definitions = m
        .cards
        .iter()
        .filter(|x| io::shelx::key(x) == "EQIV")
        .cloned()
        .collect::<Vec<_>>();
    definitions.extend(
        replacements
            .into_iter()
            .filter(|l| io::shelx::key(l) != "EQIV"),
    );
    m.cards = definitions;
    for (a, op) in m.atoms.iter_mut().zip(ops) {
        let prev = a.p;
        a.p = op.apply(prev);
        if (a.p - prev).norm() > 1e-10 {
            a.coord_code = [None; 3];
            a.sigma = None
        }
        if a.aniso.is_some() && (op.r - M::identity()).norm() > 1e-8 {
            let rot = m.cell.a * op.r * m.cell.inv;
            a.aniso = Some(m.cell.cif_u(rot * a.u_cart(&m.cell) * rot.transpose()));
            a.u_code = [None; 6];
            a.aniso_su = None;
        }
    }
    io::scoped::rebuild_topology(m);
    Ok(())
}
pub(super) fn run(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    match cmd {
        "degen" => degen(s, t),
        "sainfo" => sainfo(t),
        "addse" => add_inversion(s, t),
        "standardise" | "standardize" => standardise(s, !t.is_empty()),
        "delta" | "deltai" => {
            let k = format!("geometry.{cmd}");
            let covalent = cmd == "delta";
            let current = s
                .model
                .metadata
                .get(&k)
                .and_then(|x| number(x).ok())
                .unwrap_or(if covalent { 0.4 } else { 1.2 });
            if t.is_empty() {
                if !s.model.metadata.contains_key(&k) && covalent {
                    return Ok(Answer::data(
                        "成键容差 · 自动（常规 0.40 Å，含金属 0.48 Å，含氢 0.24 Å）",
                        json!({"auto":true,"regular":0.4,"metal":0.48,"hydrogen":0.24}),
                    ));
                }
                return Ok(Answer::data(format!("{cmd} = {current} Å"), current));
            }
            if t == ["auto"] {
                s.model.metadata.remove(&k);
                return Ok(Answer::say(format!("{cmd} 已恢复自动判定")).remember());
            }
            ensure!(t.len() == 1, "{cmd} 需要一个距离值");
            let value = number(t[0])?;
            let value = if covalent {
                if (0.1..=0.9).contains(&value) {
                    value
                } else {
                    0.5
                }
            } else {
                value.clamp(0.9, 3.)
            };
            s.model.metadata.insert(k, value.to_string());
            Ok(Answer::say(format!("{cmd} = {value} Å")).remember())
        }
        _ => bail!("未知的晶体学操作"),
    }
}
