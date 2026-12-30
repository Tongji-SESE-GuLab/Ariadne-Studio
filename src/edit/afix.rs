//! Explicit group membership is reflected in the atom order required by SHELX.
//! An intervening riding-H group is followed by the corresponding m5 code.
use super::*;
use crate::{
    geometry::{best_fit, direct_bonds, rings},
    native::rigid,
};
fn complete(s: &mut State, code: i32, positions: &str, dist: f64) -> Result<Vec<usize>> {
    let template = rigid::template(code, dist);
    let indices = positions
        .split(',')
        .map(|n| n.parse::<usize>())
        .collect::<std::result::Result<Vec<_>, _>>()?;
    ensure!(
        indices.len() >= 3
            && indices.len() == s.selection.len()
            && indices.iter().all(|&x| x > 0 && x <= template.len())
            && indices.windows(2).all(|x| x[1] > x[0]),
        "请依次给出选中位点在环上的序号，例如 AFIX 66 1,2,3"
    );
    let m = &mut s.model;
    let existing = s
        .selection
        .iter()
        .map(|&i| m.cell.a * m.atoms[i].p)
        .collect::<Vec<_>>();
    let target = indices.iter().map(|&i| template[i - 1]).collect::<Vec<_>>();
    let (r, t, rmsd) = best_fit(&target, &existing, false)?;
    ensure!(rmsd < 0.60, "位置与环模板不相符，RMSD {rmsd:.3} Å");
    let parent = m.atoms[s.selection[0]].clone();
    let mut out = vec![];
    for (i, x) in template.into_iter().enumerate() {
        if let Some(k) = indices.iter().position(|&j| j == i + 1) {
            out.push(s.selection[k])
        } else {
            let q = m.cell.inv * (r * x + t);
            ensure!(
                !m.atoms.iter().any(|a| !a.is_q()
                    && !a.exclusive(&parent)
                    && (m.cell.a * (q - a.p)).norm() < 0.5),
                "第 {} 个环位点与现有原子重叠",
                i + 1
            );
            let mut a = Atom::new(&m.new_label("C"), "C", q);
            a.occ = parent.occ;
            a.sof = parent.sof;
            a.part = parent.part;
            a.assembly = parent.assembly.clone();
            a.resi = parent.resi.clone();
            a.u = parent.u;
            out.push(m.atoms.len());
            m.atoms.push(a);
        }
    }
    m.fix_unit();
    s.set_selection(out.clone());
    Ok(out)
}

fn auto(m: &Model, code: i32, sel: &[usize], accept_n: bool) -> Result<Vec<Vec<usize>>> {
    let allowed = |id: usize| m.atoms[id].el == "C" || accept_n && m.atoms[id].el == "N";
    let n = if matches!(code / 10, 5 | 10) { 5 } else { 6 };
    let rr = rings(m, 6)
        .into_iter()
        .filter(|r| r.len() == n && r.iter().all(|&i| allowed(i)))
        .collect::<Vec<_>>();
    let mut found = vec![];
    for ring in &rr {
        let mut ids = ring.clone();
        if code / 10 == 10 {
            let bonds = direct_bonds(m);
            for &i in ring {
                let peers = bonds
                    .iter()
                    .filter_map(|&(a, b)| {
                        if a == i {
                            Some(b)
                        } else if b == i {
                            Some(a)
                        } else {
                            None
                        }
                    })
                    .filter(|j| !ring.contains(j) && m.atoms[*j].el == "C")
                    .collect::<Vec<_>>();
                if let [c] = peers[..] {
                    ids.push(c)
                } else {
                    break;
                }
            }
            if ids.len() != 10 {
                continue;
            }
        } else if code / 10 == 11 {
            let Some(b) = rr
                .iter()
                .find(|q| q.iter().filter(|x| ring.contains(x)).count() == 2)
            else {
                continue;
            };
            let common = ring.iter().position(|i| b.contains(i)).unwrap();
            let start = if b.contains(&ring[(common + 1) % 6]) {
                (common + 2) % 6
            } else {
                (common + 1) % 6
            };
            ids.rotate_left(start);
            let j = b.iter().position(|i| *i == ids[5]).unwrap();
            let step = if b[(j + 1) % 6] == ids[4] { 5 } else { 1 };
            for k in 1..5 {
                ids.push(b[(j + k * step) % 6])
            }
        }
        if !sel.is_empty() && !sel.iter().any(|i| ids.contains(i)) {
            continue;
        }
        if found
            .iter()
            .any(|r: &Vec<usize>| r.iter().any(|x| ids.contains(x)))
        {
            continue;
        }
        found.push(ids)
    }
    ensure!(
        !found.is_empty(),
        "未找到完整的匹配环。可使用 -n 包含氮，或按顺序给出环原子"
    );
    Ok(found)
}
pub fn assign(
    s: &mut State,
    code: i32,
    names: &[&str],
    length: Option<f64>,
    allow_n: bool,
) -> Result<()> {
    ensure!((0..=9999).contains(&code), "AFIX 代码无效");
    let ring = matches!(code, 56 | 59 | 66 | 69 | 76 | 79 | 106 | 109 | 116 | 119);
    let dist = length.unwrap_or(if matches!(code / 10, 5 | 10) {
        1.42
    } else {
        1.39
    });
    let mut selected = if ring
        && names.len() == 1
        && names[0].contains(',')
        && names[0].chars().all(|q| q.is_ascii_digit() || q == ',')
    {
        complete(s, code, names[0], dist)?
    } else {
        select::ids(s, names)?
    };
    if !ring && selected.is_empty() && code <= 2 {
        selected = (0..s.model.atoms.len())
            .filter(|&i| !s.model.atoms[i].is_q())
            .collect()
    }
    let followers = hgroup::groups(&s.model);
    if ring
        || matches!(code, 6 | 9)
            && selected.len() >= 3
            && selected.iter().all(|&i| !s.model.atoms[i].is_h())
    {
        let groups = if selected.len() <= 1 {
            auto(&s.model, code, &selected, allow_n)?
        } else {
            vec![selected]
        };
        let mut assigned = BTreeSet::new();
        let mut order = vec![];
        for group in groups {
            ensure!(
                group
                    .iter()
                    .all(|&i| !s.model.atoms[i].is_h() && !s.model.atoms[i].is_q()),
                "刚体组请给出非氢原子"
            );
            if ring {
                rigid::ring(&s.model, &group, code, dist)?;
            }
            let mut continuation = false;
            for (k, &i) in group.iter().enumerate() {
                ensure!(assigned.insert(i), "重复分配刚体位点");
                s.model.atoms[i].afix = if continuation {
                    code / 10 * 10 + 5
                } else {
                    code
                };
                order.push(i);
                if k == 0
                    && let Some(d) = length
                {
                    s.model
                        .extra
                        .retain(|v| !v.starts_with(&format!("AFIX@{i} ")));
                    s.model.extra.push(format!("AFIX@{i} AFIX {code} {d}"))
                }
                if let Some(items) = followers.get(&i) {
                    for &j in items {
                        if s.model.atoms[j].afix != 0 && assigned.insert(j) {
                            order.push(j);
                            continuation = true
                        }
                    }
                }
            }
        }
        let mut arranged = vec![];
        let mut pending = Some(order);
        for i in 0..s.model.atoms.len() {
            if assigned.contains(&i) {
                if let Some(items) = pending.take() {
                    arranged.extend(items)
                }
            } else {
                arranged.push(i)
            }
        }
        edit_atoms::reorder(s, &arranged);
        return Ok(());
    }
    ensure!(!selected.is_empty(), "请选取 AFIX 的位点");
    if code == 0 {
        let specs = rigid::specifications(&s.model).unwrap_or_default();
        for (g, _, c) in specs {
            if c != 0 && selected.iter().any(|i| g.contains(i)) {
                selected.extend(g)
            }
        }
        for &i in &selected.clone() {
            if let Some(h) = followers.get(&i) {
                selected.extend(h)
            }
        }
    }
    if code > 2 && selected.len() > 1 && !s.model.atoms[selected[0]].is_h() {
        let pivot = selected.remove(0);
        let mut order = vec![];
        for i in 0..s.model.atoms.len() {
            if !selected.contains(&i) {
                order.push(i)
            }
            if i == pivot {
                order.extend(&selected)
            }
        }
        for &i in &selected {
            s.model.atoms[i].afix = code
        }
        edit_atoms::reorder(s, &order);
    } else {
        for &i in &selected {
            let a = &mut s.model.atoms[i];
            a.afix = code;
            if code == 1 {
                a.fixed = [true; 5]
            }
            if code == 2 {
                a.fixed = [false, false, false, true, true]
            }
            if code == 0 {
                s.model
                    .extra
                    .retain(|q| !q.starts_with(&format!("AFIX@{i} ")))
            }
        }
    }
    Ok(())
}
