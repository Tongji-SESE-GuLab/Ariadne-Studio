//! Keep the geometry, AFIX record, atom labels and referencing cards together.
use super::*;

pub fn groups(m: &Model) -> BTreeMap<usize, Vec<usize>> {
    let mut parents = BTreeMap::new();
    // AFIX uses the preceding pivot in the instruction stream. During
    // interactive fitting another molecule can transiently pass closer to H.
    let mut pivot = None;
    for (i, a) in m.atoms.iter().enumerate() {
        if !a.is_h() {
            if !a.is_q() {
                pivot = Some(i)
            }
        } else if a.afix != 0
            && let Some(k) = pivot
        {
            let p = &m.atoms[k];
            if !p.exclusive(a) && (m.cell.a * (p.p - a.p)).norm() < 2.1 {
                parents.insert(i, (k, 0.));
            }
        }
    }
    for (i, j) in geometry::direct_bonds(m) {
        if m.atoms[i].is_h() && m.atoms[j].is_h() {
            continue;
        }
        let (a, h) = if m.atoms[i].is_h() {
            (j, i)
        } else if m.atoms[j].is_h() {
            (i, j)
        } else {
            continue;
        };
        let d = (m.cell.a * (m.atoms[a].p - m.atoms[h].p)).norm();
        let entry = parents.entry(h).or_insert((a, d));
        if d < entry.1 {
            *entry = (a, d)
        }
    }
    let mut out = BTreeMap::<usize, Vec<usize>>::new();
    for (h, (a, _)) in parents {
        out.entry(a).or_default().push(h)
    }
    out
}

pub fn describe(m: &Model) -> Value {
    let groups=groups(m).into_iter().map(|(i,children)|{
        let first=&m.atoms[children[0]];let p=&m.atoms[i];
        let mode=match first.afix%10{3=>"riding",4=>"riding, variable length",6=>"rigid",7=>"rotating",8=>"rotating, variable length",_=>"independent"};
        json!({"pivot":p.key(),"atoms":children.iter().map(|&j|m.atoms[j].key()).collect::<Vec<_>>(),
            "label":format!("{}H{}",p.el,children.len()),"afix":first.afix,"constraint":mode,
            "u_multiplier":first.u_link.map(|x|-x),"distance":children.iter().map(|&j|(m.cell.a*(m.atoms[j].p-p.p)).norm()).collect::<Vec<_>>()})
    }).collect::<Vec<_>>();
    let mut counts = BTreeMap::<String, usize>::new();
    for l in &m.cards {
        let k = io::shelx::key(l);
        if "DFIX DANG FLAT SIMU RIGU DELU SADI CHIV ISOR SAME SUMP EXYZ EADP HFIX"
            .split_whitespace()
            .any(|x| x == k)
        {
            *counts.entry(k).or_default() += 1
        }
    }
    json!({"hydrogen_groups":groups,"restraints_and_constraints":counts,"independent_h":m.atoms.iter().filter(|a|a.is_h()&&a.afix==0).count(),
        "anisotropic":m.atoms.iter().filter(|a|a.aniso.is_some()).count(),"free_variables":m.fvar})
}

fn table(
    files: &BTreeMap<String, Arc<Vec<u8>>>,
    names: &[&str],
) -> Result<BTreeMap<(u8, i32), f64>> {
    let mut table = BTreeMap::new();
    for f in names {
        let t = if *f == "neutron" || *f == "neutron.dist" && !files.contains_key(*f) {
            include_str!("../../assets/neutron.dist")
        } else {
            std::str::from_utf8(
                files
                    .get(*f)
                    .with_context(|| format!("找不到距离表附件 {f}"))?,
            )?
        };
        for line in t.lines() {
            let q = line
                .split('#')
                .next()
                .unwrap()
                .split_whitespace()
                .collect::<Vec<_>>();
            if q.is_empty() {
                continue;
            }
            ensure!(q.len() >= 2, "距离表每行至少两列");
            let z = q[0].parse::<u8>()?;
            let len = number(q.last().unwrap())?;
            ensure!((0.3..3.).contains(&len), "距离表长度无效");
            if q.len() == 2 {
                table.insert((z, -1), len);
            }
            for x in &q[1..q.len() - 1] {
                table.insert((z, x.parse()?), len);
            }
        }
    }
    ensure!(!table.is_empty(), "updateafix neutron 或指定距离表附件名");
    Ok(table)
}

pub fn run(session: &mut Session, cmd: &str, args: &[&str]) -> Result<Answer> {
    let s = &mut session.state;
    if cmd == "describe" {
        return Ok(Answer::data("氢处理和精修限制", describe(&s.model)));
    }
    let mut names = args
        .iter()
        .copied()
        .filter(|x| !x.starts_with('-') || number(x).is_ok())
        .collect::<Vec<_>>();
    let mut value = None;
    let mut lookup = BTreeMap::new();
    if cmd == "himp" {
        ensure!(!names.is_empty(), "himp X–H 距离 [原子]");
        let x = names.remove(0);
        value = Some((number(x)?, x.starts_with(['+', '-', '−'])));
    } else if cmd == "updateafix" {
        lookup = table(&session.originals, &names)?;
        names.clear();
    }
    let selection = select::ids(s, &names)?;
    let m = &mut s.model;
    let t = m
        .cards
        .iter()
        .find(|c| io::shelx::key(c) == "TEMP")
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|x| number(x).ok())
        .unwrap_or(20.);
    let inc = if !args.contains(&"-t") {
        0.
    } else if t < -70. {
        0.02
    } else if t < -20. {
        0.01
    } else {
        0.
    };
    let mut groups = groups(m);
    if !selection.is_empty() {
        groups.retain(|i, q| selection.contains(i) || q.iter().any(|j| selection.contains(j)))
    }
    let hset = groups.values().flatten().copied().collect::<BTreeSet<_>>();
    let mut used = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, _)| !hset.contains(i))
        .map(|(_, a)| a.key().to_ascii_uppercase())
        .collect::<BTreeSet<_>>();
    let mut labels = BTreeMap::new();
    let mut changes = vec![];
    for (i, children) in groups {
        let p = m.atoms[i].clone();
        let mut lengths = vec![];
        let initial = children[0];
        let group_code = m.atoms[initial].afix;
        let mut next_code = group_code;
        let mut label_id = 0;
        for &h in &children {
            let a = &mut m.atoms[h];
            let id = a.key();
            let d = m.cell.a * (a.p - p.p);
            let dist = d.norm();
            if cmd == "fixhl" {
                let root = format!(
                    "{}{}",
                    a.el,
                    p.label
                        .trim_start_matches(|c: char| c.is_ascii_alphabetic())
                );
                loop {
                    let tail = if children.len() == 1 && label_id == 0 {
                        String::new()
                    } else if label_id < 26 {
                        ((b'a' + label_id) as char).to_string()
                    } else {
                        label_id.to_string()
                    };
                    a.label = format!("{root}{tail}");
                    label_id = label_id.checked_add(1).context("氢标签过多")?;
                    if used.insert(a.key().to_ascii_uppercase()) {
                        break;
                    }
                }
                labels.insert(id.to_ascii_uppercase(), a.key());
                changes.push(json!({"atom":id,"name":a.key()}));
            } else if cmd == "refinehdist" {
                let code = a.afix;
                if matches!(code % 10, 3 | 7) && matches!(code/10,1..=4|8|9|12..=16) {
                    a.afix += 1;
                    if h == initial {
                        next_code = a.afix
                    }
                    changes.push(json!({"atom":id,"afix":a.afix}));
                }
            } else {
                let goal = if let Some((target, relative)) = value {
                    if !selection.is_empty() && !selection.contains(&i) && !selection.contains(&h) {
                        continue;
                    }
                    if relative { dist + target } else { target }
                } else {
                    if !matches!(a.afix % 10, 3 | 7) {
                        continue;
                    }
                    let Some(&target) = lookup
                        .get(&(p.z(), a.afix / 10))
                        .or_else(|| lookup.get(&(p.z(), -1)))
                    else {
                        continue;
                    };
                    target + inc
                };
                ensure!(
                    (0.32..=p.cov() + a.cov() + 0.24).contains(&goal) && dist > 0.1,
                    "{} 的 X–H 距离不符合成键范围",
                    a.key()
                );
                a.p = p.p + m.cell.inv * d * (goal / dist);
                a.coord_code = [None; 3];
                a.sigma = None;
                lengths.push(goal);
                changes.push(json!({"atom":id,"pivot":p.key(),"previous":dist,"distance":goal}));
            }
        }
        if group_code != 0 {
            let key = format!("AFIX@{initial} AFIX ");
            if let Some(l) = m.extra.iter_mut().find(|l| l.starts_with(&key)) {
                *l = format!(
                    "{key}{next_code} {}",
                    l.split_whitespace().skip(3).collect::<Vec<_>>().join(" ")
                );
            }
            if lengths.len() == children.len()
                && lengths.iter().all(|x| (*x - lengths[0]).abs() < 1e-4)
            {
                let index = format!("AFIX@{initial} ");
                let after = m
                    .extra
                    .iter()
                    .find(|l| l.starts_with(&index))
                    .map(|l| l.split_whitespace().skip(4).collect::<Vec<_>>().join(" "))
                    .unwrap_or_default();
                m.extra.retain(|l| !l.starts_with(&index));
                m.extra.push(
                    format!("{key}{next_code} {:.6} {after}", lengths[0])
                        .trim()
                        .to_string(),
                );
            }
        }
    }
    if !labels.is_empty() {
        edit_atoms::rewrite(m, &labels)
    }
    let changed = !changes.is_empty();
    let mut ans = Answer::data(format!("已处理 {} 个氢原子", changes.len()), changes);
    ans.edit = changed;
    ans.keep_metrics = cmd == "fixhl";
    ans.keep_map = cmd == "fixhl";
    Ok(ans)
}

/// Relative symmetry matters. A translated identity operator still needs EQIV.
pub(super) fn eqiv(m: &mut Model, op: &Op) -> String {
    if (op.r - M::identity()).norm() < 1e-7 && op.t.norm() < 1e-7 {
        return String::new();
    }
    let mut used = BTreeSet::new();
    for l in m.cards.iter().filter(|x| io::shelx::key(x) == "EQIV") {
        let mut it = l.split_whitespace().skip(1);
        if let Some(id) = it.next() {
            used.insert(id.to_owned());
            if let Ok(g) = Op::parse(&it.collect::<Vec<_>>().join(""))
                && (g.r - op.r).norm() < 1e-7
                && (g.t - op.t).norm() < 1e-7
            {
                return format!("_{id}");
            }
        }
    }
    let mut n = 1;
    while used.contains(&format!("${n}")) {
        n += 1
    }
    m.cards
        .push(format!("EQIV ${n} {}", op.xyz().to_uppercase()));
    format!("_${n}")
}
pub fn htab(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let use_delta = t.contains(&"-d");
    let mut distance = if use_delta {
        1.75
    } else if cmd == "htab" {
        2.9
    } else {
        3.5
    };
    let mut angle = 120.;
    let mut types = vec![];
    for x in t {
        if let Some(list) = x.strip_prefix("-t=") {
            for v in list.split(',') {
                types.push(strict_symbol(v)?)
            }
        } else if !x.starts_with('-') {
            let d = number(x)?;
            if d > 10. { angle = d } else { distance = d }
        }
    }
    ensure!(
        (0.1..=8.).contains(&distance) && (10.0..=180.).contains(&angle),
        "htab 角度 [供受体距离]"
    );
    let m = &mut s.model;
    let rows = geometry::hydrogen_contacts(m, distance, angle, &types, use_delta);
    s.view.h_bonds = true;
    let before = m.cards.len();
    let add = (cmd == "htab" && !t.contains(&"-preview")) || t.contains(&"-a");
    for r in &rows {
        let op = Op::parse(r["acceptor_from_donor"].as_str().unwrap())?;
        if t.contains(&"-g") && !s.view.packing.extra.contains(&op.xyz()) {
            s.view.packing.extra.push(op.xyz())
        }
        if add {
            let d = r["D"].as_str().unwrap();
            let a = format!("{}{}", r["A"].as_str().unwrap(), eqiv(m, &op));
            let donor = &m.atoms[r["donor"]["site"].as_u64().unwrap() as usize];
            let acceptor = &m.atoms[r["acceptor"]["site"].as_u64().unwrap() as usize];
            let cards = if t.contains(&"-c") && donor.el == "C" {
                let k = format!("C{}", acceptor.el);
                vec![
                    format!("RTAB {k} {d} {a}"),
                    format!("RTAB {k} {d} {} {a}", r["H"].as_str().unwrap()),
                ]
            } else {
                vec![format!("HTAB {d} {a}")]
            };
            for card in cards {
                if !m.cards.iter().any(|l| {
                    l.split_whitespace()
                        .collect::<Vec<_>>()
                        .join(" ")
                        .eq_ignore_ascii_case(&card)
                }) {
                    m.cards.push(card)
                }
            }
        }
    }
    let count = m.cards.len() - before;
    let a = Answer::data(
        format!("{} 条氢键接触，新增 {count} 条指令", rows.len()),
        rows,
    );
    Ok(if count > 0 { a.remember() } else { a })
}
