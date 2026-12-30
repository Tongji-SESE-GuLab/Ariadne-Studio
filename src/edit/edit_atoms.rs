use super::{
    select::{ids, required},
    *,
};
use crate::io::shelx;
use std::collections::{BTreeMap, BTreeSet};

pub(super) fn rewrite(m: &mut Model, labels: &BTreeMap<String, String>) {
    crate::measure::rename(m, labels);
    for k in m.same_refs.iter_mut().flatten() {
        if let Some(new) = labels.get(&k.to_ascii_uppercase()) {
            *k = new.clone()
        }
    }
    for line in &mut m.cards {
        if matches!(
            shelx::key(line).as_str(),
            "REM" | "TITL" | "SFAC" | "DISP" | "EQIV"
        ) {
            continue;
        }
        let mut t = line.split_whitespace();
        if let Some(k) = t.next() {
            let mut l = k.to_string();
            if shelx::key(k) == "RTAB"
                && let Some(code) = t.next()
            {
                l.push(' ');
                l.push_str(code)
            }
            for term in t {
                l.push(' ');
                let stem = term.split_once("_$").map_or(term, |x| x.0);
                if let Some(new) = labels.get(&stem.to_ascii_uppercase()) {
                    l.push_str(new);
                    l.push_str(&term[stem.len()..])
                } else {
                    l.push_str(term)
                }
            }
            *line = l;
        }
    }
    for prefix in ["conn.", "maxbond.", "dispersion.atom.", "atype.lock."] {
        let items: Vec<_> = m
            .metadata
            .keys()
            .filter(|k| k.starts_with(prefix))
            .cloned()
            .collect();
        let mut changes = BTreeMap::new();
        for k in items {
            if let Some(next) = labels.get(&k[prefix.len()..].to_ascii_uppercase())
                && let Some(val) = m.metadata.remove(&k)
            {
                changes.insert(format!("{prefix}{next}"), val);
            }
        }
        m.metadata.extend(changes);
    }
}
pub fn reorder(s: &mut State, sequence: &[usize]) {
    let m = &mut s.model;
    let order = sequence
        .iter()
        .enumerate()
        .map(|(k, &i)| (i, k))
        .collect::<BTreeMap<_, _>>();
    let removed = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, _)| !order.contains_key(i))
        .map(|(_, a)| a.key().to_ascii_uppercase())
        .collect::<BTreeSet<_>>();
    if !removed.is_empty() {
        crate::measure::retain(m, &removed);
        m.metadata.retain(|k, _| {
            !["conn.", "maxbond.", "dispersion.atom.", "atype.lock."]
                .iter()
                .any(|p| {
                    k.strip_prefix(p)
                        .is_some_and(|v| removed.contains(&v.to_ascii_uppercase()))
                })
        });
        let mut lost = vec![];
        let mut anchors = std::mem::take(&mut m.same_refs).into_iter();
        m.cards.retain(|l| {
            if matches!(shelx::key(l).as_str(), "REM" | "EQIV" | "DISP") {
                return true;
            }
            let invalid = l
                .split_whitespace()
                .skip(if shelx::key(l) == "RTAB" { 2 } else { 1 })
                .any(|a| removed.contains(&a.split("_$").next().unwrap().to_ascii_uppercase()));
            let mut invalid = invalid;
            if shelx::key(l) == "SAME"
                && let Some(group) = anchors.next()
            {
                invalid |= group
                    .iter()
                    .any(|k| removed.contains(&k.to_ascii_uppercase()));
                if !invalid {
                    m.same_refs.push(group)
                }
            }
            if invalid {
                lost.push(l.clone())
            }
            !invalid
        });
        if !lost.is_empty() {
            m.notes
                .push(format!("移除涉及已删除位点的指令 {}", lost.join(" | ")))
        }
    }
    m.atoms = sequence.iter().map(|&i| m.atoms[i].clone()).collect();
    m.image_bonds.retain_mut(|e| {
        if let (Some(&i), Some(&j)) = (order.get(&e.a), order.get(&e.b)) {
            e.a = i;
            e.b = j;
            true
        } else {
            false
        }
    });
    m.bond_orders = m
        .bond_orders
        .iter()
        .filter_map(|(i, j, n)| {
            let (a, b) = pair(*order.get(i)?, *order.get(j)?);
            Some((a, b, *n))
        })
        .collect();
    for links in [&mut m.bonds, &mut m.exclude, &mut m.imported_bonds] {
        *links = links
            .iter()
            .filter_map(|(a, b)| Some(pair(*order.get(a)?, *order.get(b)?)))
            .collect()
    }
    let remap = |v: &[usize]| {
        v.iter()
            .filter_map(|i| order.get(i).copied())
            .collect::<Vec<_>>()
    };
    s.selection = remap(&s.selection);
    s.picked.clear();
    s.view.packing.chosen = remap(&s.view.packing.chosen);
    for hs in [&mut s.view.hidden, &mut s.view.named] {
        *hs = hs.iter().filter_map(|i| order.get(i).copied()).collect()
    }
    s.view.site_scale = s
        .view
        .site_scale
        .iter()
        .filter_map(|(i, k)| Some((*order.get(i)?, *k)))
        .collect();
    s.view.site_style = s
        .view
        .site_style
        .iter()
        .filter_map(|(i, k)| Some((*order.get(i)?, k.clone())))
        .collect();
    m.extra = m
        .extra
        .iter()
        .filter_map(|e| {
            if let Some(body) = e.strip_prefix("AFIX@") {
                let (idx, l) = body.split_once(' ')?;
                let i = idx.parse::<usize>().ok()?;
                Some(format!("AFIX@{} {l}", order.get(&i)?))
            } else {
                Some(e.clone())
            }
        })
        .collect();
}
pub fn remove(s: &mut State, del: &[usize]) {
    let gone = del.iter().copied().collect::<BTreeSet<_>>();
    let order = (0..s.model.atoms.len())
        .filter(|i| !gone.contains(i))
        .collect::<Vec<_>>();
    reorder(s, &order)
}
fn rename(
    s: &mut State,
    sel: &[usize],
    target: &str,
    force_type: bool,
    strict: bool,
    suffix: Option<&str>,
) -> Result<()> {
    let seq = target.parse::<usize>().ok();
    let element = strict_symbol(target).ok();
    if force_type {
        ensure!(element.is_some(), "需要元素符号")
    }
    let m = &mut s.model;
    let mut used = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(i, _)| !sel.contains(i))
        .map(|(_, a)| a.key().to_ascii_uppercase())
        .collect::<BTreeSet<_>>();
    let mut change = BTreeMap::new();
    for (k, &i) in sel.iter().enumerate() {
        let a = &mut m.atoms[i];
        let from = a.key();
        if let Some(n) = seq {
            a.label = format!("{}{}", a.el, n + k)
        } else if let Some(el) = &element {
            let digits = a
                .label
                .chars()
                .skip_while(|c| c.is_ascii_alphabetic())
                .collect::<String>();
            a.label = format!("{el}{digits}");
            a.el = el.clone();
            if !a.is_q() {
                a.peak = None
            } else {
                a.peak.get_or_insert(0.);
                a.aniso = None
            }
        } else if !target.is_empty() {
            ensure!(sel.len() == 1, "多个位点请用 name 1 或 name $Q C 批量命名");
            a.label = target.to_owned();
            if let Ok(el) = symbol(target)
                && el != "Q"
                && target.chars().any(|x| x.is_ascii_digit())
            {
                a.el = el;
                a.peak = None;
            }
        }
        if let Some(sfx) = suffix {
            a.label = format!(
                "{}{}",
                a.label.trim_end_matches(|x: char| x.is_ascii_alphabetic()),
                sfx
            )
        }
        if used.contains(&a.key().to_ascii_uppercase()) {
            ensure!(!strict && sel.len() > 1, "已存在原子 {}", a.key());
            a.label = (1..)
                .map(|k| format!("{}{k}", a.el))
                .find(|n| !used.contains(&n.to_ascii_uppercase()))
                .unwrap()
        }
        used.insert(a.key().to_ascii_uppercase());
        change.insert(from.to_ascii_uppercase(), a.key());
    }
    rewrite(m, &change);
    Ok(())
}
pub fn patch(s: &mut State, i: usize, x: &Value) -> Result<Answer> {
    ensure!(i < s.model.atoms.len(), "无效的位点");
    let before = s.model.atoms[i].key();
    if x["aniso"].is_array() || x["u"].is_number() {
        crate::native::shared::ensure_independent(&s.model, i)?;
    }
    if let Some(l) = x["label"].as_str()
        && l != s.model.atoms[i].label
    {
        rename(s, &[i], l, false, true, None)?
    }
    let a = &mut s.model.atoms[i];
    let old_key = a.key();
    if let Some(el) = x["el"].as_str() {
        a.el = strict_symbol(el)?;
        if !a.is_q() {
            a.peak = None
        }
    }
    if !x["p"].is_null() {
        let p: V = serde_json::from_value(x["p"].clone())?;
        if p != a.p {
            a.p = p;
            a.coord_code = [None; 3];
            a.sigma = None;
        }
    }
    if let Some(occ) = x["occ"].as_f64()
        && (occ - a.occ).abs() > 1e-8
    {
        ensure!((0.0..=1.).contains(&occ), "占位应在 0 到 1 之间");
        a.occ = occ;
        a.sof = None;
        a.fixed[3] = true;
        a.occ_su = None
    }
    if let Some(u) = x["u"].as_f64()
        && (u - a.u).abs() > 1e-8
    {
        ensure!(u >= 0., "U 应不小于零");
        if let Some(t) = a.aniso {
            ensure!(a.u > 0., "该位点的 U 非正定");
            a.aniso = Some(t.map(|x| x * u / a.u))
        }
        a.u = u;
        a.u_link = None;
        a.u_code = [None; 6];
        a.aniso_su = None;
        a.u_su = None;
    }
    if x["aniso"].is_array() {
        let t: [f64; 6] = serde_json::from_value(x["aniso"].clone())?;
        for k in 0..6 {
            if a.aniso.is_none_or(|old| (old[k] - t[k]).abs() > 1e-8) {
                a.u_code[k] = None
            }
        }
        a.aniso = Some(t);
        a.u = s.model.cell.cart_u(t).trace() / 3.;
        a.u_link = None;
        a.aniso_su = None;
        a.u_su = None
    }
    if let Some(part) = x["part"].as_i64() {
        a.part = part.try_into()?
    }
    if let Some(resi) = x["resi"].as_str() {
        ensure!(!resi.contains(['\n', '\r']), "无效残基名");
        a.resi = resi.into()
    }
    if let Some(afix) = x["afix"].as_i64() {
        a.afix = afix.try_into()?
    }
    if x["fixed"].is_array() {
        let f: [bool; 5] = serde_json::from_value(x["fixed"].clone())?;
        for (j, flag) in f.iter().take(3).enumerate() {
            if *flag != a.fixed[j] {
                a.coord_code[j] = None
            }
        }
        if f[3] != a.fixed[3] {
            a.sof = None
        }
        if f[4] != a.fixed[4] {
            a.u_link = None;
            a.u_code = [None; 6]
        }
        a.fixed = f
    }
    let new_key = a.key();
    if old_key != new_key {
        rewrite(
            &mut s.model,
            &[(old_key.to_ascii_uppercase(), new_key)]
                .into_iter()
                .collect(),
        )
    }
    Ok(Answer::mutation(format!("已更新 {before}")))
}
pub fn link(m: &mut Model, ids: &[usize], value: f64) -> Result<()> {
    ensure!(
        ids.len() >= 2 && (0.0..=1.).contains(&value),
        "占位关联需要至少两个位点，初始值在 0 到 1 之间"
    );
    if ids.len() == 2 {
        m.fvar.push(value);
        let n = m.fvar.len();
        for (j, &i) in ids.iter().enumerate() {
            let k = m.mult(m.atoms[i].p) as f64 / m.ops.len() as f64;
            let a = &mut m.atoms[i];
            a.occ = if j == 0 { value } else { 1. - value };
            a.fixed[3] = true;
            a.sof = Some((10. * n as f64 + k) * if j == 0 { 1. } else { -1. });
        }
    } else {
        let mut line = String::from("SUMP 1 0.01");
        for &i in ids {
            let k = m.mult(m.atoms[i].p) as f64 / m.ops.len() as f64;
            m.fvar.push(1. / ids.len() as f64);
            let a = &mut m.atoms[i];
            a.occ = 1. / ids.len() as f64;
            a.fixed[3] = true;
            a.sof = Some(10. * m.fvar.len() as f64 + k);
            line += &format!(" 1 {}", m.fvar.len());
        }
        m.cards.push(line)
    }
    Ok(())
}
fn split(s: &mut State, sel: &[usize], amount: f64, r: &str) -> Result<()> {
    ensure!(amount > 0. && amount < 5., "拆分间距需在 0 到 5 Å 之间");
    let m = &mut s.model;
    let mut created = vec![];
    for &i in sel {
        let mut a = m.atoms[i].clone();
        ensure!(!a.is_q() && !a.is_h(), "请选择非氢原子");
        let eig = a.u_cart(&m.cell).symmetric_eigen();
        let k = eig.eigenvalues.imax();
        let dp = m.cell.inv * eig.eigenvectors.column(k) * (amount / 2.);
        let old = a.key();
        let name = a.label.clone();
        a.p -= dp;
        a.part = 1;
        a.label = format!("{name}A");
        a.coord_code = [None; 3];
        a.sigma = None;
        m.atoms[i] = a.clone();
        let mut b = a;
        b.label = format!("{name}B");
        b.part = 2;
        b.p += dp * 2.;
        let j = m.atoms.len();
        m.atoms.push(b);
        let names = [m.atoms[i].key(), m.atoms[j].key()];
        rewrite(
            m,
            &[(old.to_ascii_uppercase(), names[0].clone())]
                .into_iter()
                .collect(),
        );
        link(m, &[i, j], 0.5)?;
        match r {
            "eadp" | "simu" | "isor" => {
                m.cards
                    .push(format!("{} {}", r.to_ascii_uppercase(), names.join(" ")))
            }
            "" | "none" => (),
            _ => bail!("拆分选项应为 eadp、isor 或 simu"),
        }
        created.extend([i, j]);
    }
    s.set_selection(created);
    Ok(())
}
pub fn run(s: &mut State, cmd: &str, args: &[&str]) -> Result<Answer> {
    let opts = |key: &str| args.iter().find_map(|x| x.strip_prefix(key));
    let tokens = args
        .iter()
        .copied()
        .filter(|x| !x.starts_with('-') || number(x).is_ok())
        .collect::<Vec<_>>();
    let t = tokens.as_slice();
    let arg = *t.first().unwrap_or(&"");
    let mut count = 1;
    match cmd {
        "bondorder" => {
            if t.is_empty() {
                return Ok(Answer::data("已指定键级",s.model.bond_orders.iter().map(|&(a,b,n)|json!({"a":s.model.atoms[a].key(),"b":s.model.atoms[b].key(),"order":n})).collect::<Vec<_>>()));
            }
            let n = match arg.to_lowercase().as_str() {
                "1" | "single" => 1,
                "2" | "double" => 2,
                "3" | "triple" => 3,
                "4" | "ar" | "aromatic" => 4,
                "auto" | "clear" => 0,
                _ => bail!("键级为 1、2、3、ar 或 auto"),
            };
            let ids = required(s, &t[1..])?;
            ensure!(ids.len() == 2, "请选择两个原子");
            let (a, b) = pair(ids[0], ids[1]);
            ensure!(
                n == 0 || geometry::direct_bonds(&s.model).contains(&(a, b)),
                "位点间尚未成键，请先执行 BIND"
            );
            s.model.bond_order(a, b, n);
            return Ok(Answer::say(format!(
                "已更新 {}–{} 键级",
                s.model.atoms[a].key(),
                s.model.atoms[b].key()
            ))
            .remember());
        }
        "editatom" if t.len() < 2 => {
            if !t.is_empty() {
                s.set_selection(required(s, t)?)
            }
            return Ok(Answer::event("panel", "atom"));
        }
        "name" | "rename" | "element" | "type" | "editatom" => {
            let (new, targets) = if opts("-s=").is_some() {
                ("", t)
            } else {
                let (n, t) = t.split_last().context("name C1 C5 或 name 1")?;
                (*n, t)
            };
            let sel = required(s, targets)?;
            count = sel.len();
            rename(
                s,
                &sel,
                new,
                cmd == "element" || cmd == "type",
                args.contains(&"-c"),
                opts("-s="),
            )?;
        }
        "new" | "addatom" | "atom" => {
            ensure!((4..=7).contains(&t.len()), "addatom C1 x y z [占位 Uiso]");
            let el = symbol(arg)?;
            let label = if arg.eq_ignore_ascii_case(&el) {
                s.model.new_label(&el)
            } else {
                arg.to_owned()
            };
            let mut p = vector(&t[1..4])?;
            if args.contains(&"-cart") {
                p = s.model.cell.inv * p
            }
            let mut a = Atom::new(&label, &el, p);
            if let Some(q) = t.get(4) {
                a.occ = number(q)?
            }
            if let Some(q) = t.get(5) {
                a.u = number(q)?
            }
            if el == "Q" {
                a.peak = Some(0.)
            }
            s.model.atoms.push(a);
            s.set_selection(vec![s.model.atoms.len() - 1]);
        }
        "move" | "shift" | "xyz" | "translate" => {
            ensure!(t.len() >= 3, "move x y z [原子名]，-cart 使用 Å");
            let (nums, names) = if number(t[0]).is_ok() {
                (&t[..3], &t[3..])
            } else {
                (&t[t.len() - 3..], &t[..t.len() - 3])
            };
            let sel = required(s, names)?;
            count = sel.len();
            let mut d = vector(nums)?;
            if args.contains(&"-cart") {
                d = s.model.cell.inv * d
            }
            for i in sel {
                let a = &mut s.model.atoms[i];
                a.p = if cmd == "xyz" { d } else { a.p + d };
                a.sigma = None;
                a.coord_code = [None; 3];
            }
        }
        "anis" | "aniso" | "isot" | "iso" => {
            let all = t.is_empty() && s.selection.is_empty();
            let sel = if all {
                (0..s.model.atoms.len()).collect()
            } else {
                required(s, t)?
            };
            let m = &mut s.model;
            count = 0;
            for i in sel {
                let a = &mut m.atoms[i];
                if a.is_q() || all && a.is_h() {
                    continue;
                }
                if cmd.starts_with("ani") {
                    if a.aniso.is_none() {
                        a.aniso = Some(m.cell.cif_u(M::identity() * a.u.max(0.001)));
                        a.u_link = None;
                        a.u_code = [None; 6]
                    }
                } else if a.aniso.take().is_some() {
                    a.u_code = [None; 6]
                }
                count += 1;
            }
            if all {
                m.cards.retain(|l| shelx::key(l) != "ANIS")
            }
        }
        "fix" | "free" | "occu" | "occupancy" | "uiso" | "setcharge" => {
            let mut rem = t;
            let field = if cmd == "free" || cmd == "fix" {
                if !t.is_empty() {
                    rem = &t[1..];
                    arg.trim_start_matches('-').to_ascii_lowercase()
                } else {
                    "xyz".into()
                }
            } else {
                cmd.to_owned()
            };
            let numeric = rem.first().and_then(|v| number(v).ok());
            if numeric.is_some() {
                rem = &rem[1..]
            }
            let sel = required(s, rem)?;
            count = sel.len();
            for i in sel {
                let a = &mut s.model.atoms[i];
                let fix = cmd != "free";
                match field.as_str() {
                    "xyz" | "x" | "y" | "z" => {
                        for (j, f) in ['x', 'y', 'z'].iter().enumerate() {
                            if field.contains(*f) {
                                a.fixed[j] = fix;
                                a.coord_code[j] = None
                            }
                        }
                    }
                    "u" | "uiso" | "adp" => {
                        a.fixed[4] = fix;
                        a.u_link = None;
                        a.u_code = [None; 6];
                        if let Some(x) = numeric {
                            ensure!(x >= 0., "U 应不小于零");
                            a.u = x;
                            a.aniso = None
                        }
                    }
                    "occ" | "occu" | "occupancy" | "sof" => {
                        a.fixed[3] = fix;
                        a.sof = None;
                        if let Some(x) = numeric {
                            ensure!((0.0..=1.).contains(&x), "占位应在 0 到 1 之间");
                            a.occ = x
                        }
                    }
                    "setcharge" => a.charge = numeric.context("需要电荷数")? as i32,
                    _ => bail!("fix/free 支持 xyz、x、y、z、occu、Uiso"),
                }
            }
        }
        "kill" | "delete" | "del" | "delatom" | "clean" => {
            if arg == "labels" {
                s.view.labels = "off".into();
                s.view.named.clear();
                return Ok(Answer::say("已隐藏标签"));
            }
            let sel = if cmd == "clean" && t.is_empty() {
                ids(s, &["$Q"])?
            } else {
                required(s, t)?
            };
            count = sel.len();
            remove(s, &sel);
        }
        "addbond" | "delbond" | "bond+" | "bond-" => {
            let kind = if matches!(cmd, "addbond" | "bond+") {
                "bind"
            } else {
                "free"
            };
            if t.iter().any(|q| q.contains('@') || q.contains("_$"))
                || t.is_empty() && s.picked.iter().any(|r| !r.primary)
            {
                return super::restraints::connection(s, kind, t);
            }
            let sel = required(s, t)?;
            ensure!(sel.len() >= 2, "至少选两个原子");
            count = sel.len() - 1;
            for &j in &sel[1..] {
                let p = pair(sel[0], j);
                if matches!(cmd, "addbond" | "bond+") {
                    s.model.bonds.insert(p);
                    s.model.exclude.remove(&p);
                } else {
                    s.model.exclude.insert(p);
                    s.model.bonds.remove(&p);
                }
                let a = s.model.atoms[p.0].key();
                let b = s.model.atoms[p.1].key();
                s.model.cards.retain(|l| {
                    !l.eq_ignore_ascii_case(&format!("BIND {a} {b}"))
                        && !l.eq_ignore_ascii_case(&format!("FREE {a} {b}"))
                });
                s.model.cards.push(format!(
                    "{} {a} {b}",
                    if s.model.exclude.contains(&p) {
                        "FREE"
                    } else {
                        "BIND"
                    }
                ))
            }
        }
        "conn" => {
            let n = t.iter().take_while(|a| number(a).is_ok()).count();
            ensure!((1..=2).contains(&n), "conn [最大键数] [半径] 原子");
            let sel = required(s, &t[n..])?;
            count = sel.len();
            for i in sel {
                let a = &s.model.atoms[i];
                if !t[0].contains('.') {
                    let k = t[0].parse::<usize>()?;
                    s.model
                        .metadata
                        .insert(format!("maxbond.{}", a.key()), k.to_string());
                }
                if n == 2 || t[0].contains('.') {
                    let r = number(t[n - 1])?;
                    ensure!((0.0..=6.).contains(&r), "半径超限");
                    s.model
                        .metadata
                        .insert(format!("conn.{}", a.key()), r.to_string());
                }
            }
            s.model.cards.push(format!("CONN {}", t.join(" ")));
        }
        "split" => {
            let d = arg.parse::<f64>().ok();
            let sel = required(s, &t[d.is_some() as usize..])?;
            count = sel.len();
            split(s, &sel, d.unwrap_or(0.4), opts("-r=").unwrap_or(""))?;
        }
        "part" | "resi" => {
            let code = arg.parse::<i32>().context("请提供编号")?;
            let mut offset = 1;
            let occ = t.get(1).and_then(|v| number(v).ok());
            if occ.is_some() {
                offset += 1
            }
            let sel = required(s, &t[offset..])?;
            count = sel.len();
            let n = opts("-p=").unwrap_or("1").parse::<usize>()?;
            ensure!(
                n > 0 && n <= sel.len() && sel.len() % n == 0 && n <= 100,
                "选区需能等分为指定数量的组"
            );
            let len = sel.len() / n;
            let mut changes = BTreeMap::new();
            for (k, &j) in sel.iter().enumerate() {
                let a = &mut s.model.atoms[j];
                if cmd == "resi" {
                    let old = a.key();
                    a.resi = if code == 0 {
                        String::new()
                    } else {
                        code.to_string()
                    };
                    changes.insert(old.to_ascii_uppercase(), a.key());
                } else {
                    a.part = code
                        .checked_add((k / len) as i32)
                        .context("PART 数值过大")?;
                    if let Some(occ) = occ {
                        a.occ = occ;
                        a.sof = None
                    }
                }
            }
            if !changes.is_empty() {
                rewrite(&mut s.model, &changes)
            }
            if n > 1 && args.contains(&"-lo") {
                let mut cols = vec![];
                for j in 0..n {
                    cols.push(sel[j * len])
                }
                link(&mut s.model, &cols, occ.unwrap_or(1. / n as f64))?;
                for i in 0..n {
                    let root = s.model.atoms[sel[i * len]].clone();
                    for j in 1..len {
                        let a = &mut s.model.atoms[sel[i * len + j]];
                        a.occ = root.occ;
                        a.sof = root.sof;
                        a.fixed[3] = true
                    }
                }
            }
        }
        "fvar" => {
            ensure!(t.len() == args.len(), "FVAR 不识别该选项");
            if t.is_empty() && s.selection.is_empty() {
                return Ok(Answer::data("自由变量", &s.model.fvar));
            }
            if arg.eq_ignore_ascii_case("set") {
                ensure!(t.len() == 3, "fvar set 序号 数值");
                let idx = t[1].parse::<usize>()?;
                let x = number(t[2])?;
                let m = &mut s.model;
                ensure!(idx > 0 && idx <= m.fvar.len(), "FVAR 编号越界");
                let mut vars = m.fvar.clone();
                vars[idx - 1] = x;
                shelx::replace_fvars(m, vars)?;
            } else if !t.is_empty()
                && (t.len() > 1 || s.selection.is_empty())
                && t.iter().all(|x| number(x).is_ok())
            {
                count = t.len();
                shelx::replace_fvars(&mut s.model, values(t)?)?;
            } else {
                let n = number(arg).ok();
                let sel = required(s, &t[n.is_some() as usize..])?;
                count = sel.len();
                if n == Some(0.) || count == 1 {
                    for i in sel {
                        let a = &mut s.model.atoms[i];
                        if let Some(x) = n
                            && x > 0.
                        {
                            a.occ = x
                        }
                        a.sof = None;
                        a.fixed[3] = false;
                    }
                } else {
                    link(&mut s.model, &sel, n.unwrap_or(0.5))?
                }
            }
        }
        "sort" => {
            let m = &s.model;
            let mut blocks = vec![];
            for (i, a) in m.atoms.iter().enumerate() {
                if a.afix != 0 && a.is_h() && !blocks.is_empty() {
                    let last: &mut Vec<usize> = blocks.last_mut().unwrap();
                    last.push(i)
                } else {
                    blocks.push(vec![i])
                }
            }
            let mut sorted = Vec::new();
            if !matches!(
                arg,
                "" | "name"
                    | "z"
                    | "u"
                    | "part"
                    | "mass"
                    | "type"
                    | "element"
                    | "label"
                    | "res"
                    | "resi"
                    | "peak"
                    | "occ"
            ) {
                let v = required(s, t)?;
                for i in v {
                    if let Some(k) = blocks.iter().position(|g| g.contains(&i)) {
                        sorted.extend(blocks.remove(k))
                    }
                }
            } else {
                blocks.sort_by(|a, b| {
                    let a = &m.atoms[a[0]];
                    let b = &m.atoms[b[0]];
                    let key = |a: &Atom| {
                        let n = a
                            .label
                            .trim_start_matches(|c: char| c.is_ascii_alphabetic())
                            .chars()
                            .take_while(|x| x.is_ascii_digit())
                            .collect::<String>()
                            .parse::<usize>()
                            .unwrap_or(0);
                        (a.el.clone(), n, a.label.clone())
                    };
                    a.is_q().cmp(&b.is_q()).then_with(|| match arg {
                        "u" => b.u.total_cmp(&a.u),
                        "z" | "mass" => b.z().cmp(&a.z()),
                        "part" => a.part.cmp(&b.part),
                        "resi" | "res" => a.resi.cmp(&b.resi),
                        "peak" => b.peak.partial_cmp(&a.peak).unwrap(),
                        "occ" => b.occ.total_cmp(&a.occ),
                        _ => key(a).cmp(&key(b)),
                    })
                });
            }
            if args.contains(&"-r") {
                blocks.reverse()
            }
            sorted.extend(blocks.into_iter().flatten());
            count = sorted.len();
            reorder(s, &sorted);
        }
        "fixunit" => {
            s.model.fix_unit();
            count = s.model.unit.len()
        }
        "unit" | "sfac" => {
            if t.is_empty() {
                return Ok(Answer::data(
                    "晶胞成分",
                    json!({"SFAC":s.model.sfac,"UNIT":s.model.unit}),
                ));
            }
            if cmd == "unit" {
                let unit = values(t)?;
                ensure!(
                    unit.len() == s.model.sfac.len() && unit.iter().all(|v| *v >= 0.),
                    "UNIT 和 SFAC 数量不匹配"
                );
                s.model.unit = unit
            } else {
                s.model.sfac = t
                    .iter()
                    .map(|x| strict_symbol(x))
                    .collect::<Result<Vec<_>>>()?;
                s.model.unit.clear();
                s.model.fix_unit()
            }
        }
        _ => bail!("未知模型操作 {cmd}"),
    }
    Ok(Answer::mutation(format!(
        "{} 已应用到 {count} 项",
        cmd.to_ascii_uppercase()
    )))
}
