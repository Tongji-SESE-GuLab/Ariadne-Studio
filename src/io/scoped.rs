//! SHELXL residue selectors. Keep the original instruction for writing files.
//! Expand labels to unique ASU keys only in the calculation copy.
use super::shelx::key;
use crate::crystal::*;
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};

fn numeric_id(s: &str) -> bool {
    s.rsplit(':')
        .next()
        .is_some_and(|n| n.parse::<i32>().is_ok())
}
pub fn residue_id(resi: &str) -> &str {
    resi.split_whitespace()
        .find(|x| numeric_id(x))
        .or_else(|| resi.split_whitespace().last())
        .unwrap_or_default()
}
fn class(resi: &str) -> &str {
    resi.split_whitespace()
        .find(|x| !numeric_id(x))
        .unwrap_or_default()
}
pub fn scoped(line: &str) -> bool {
    let Some(word) = line.split_whitespace().next() else {
        return false;
    };
    word.contains('_')
        && matches!(
            key(line).as_str(),
            "DFIX"
                | "DANG"
                | "SADI"
                | "CHIV"
                | "FLAT"
                | "SIMU"
                | "DELU"
                | "RIGU"
                | "ISOR"
                | "BIND"
                | "FREE"
                | "EXYZ"
                | "EADP"
                | "HFIX"
                | "HTAB"
                | "MPLA"
                | "CONF"
                | "SAME"
                | "RTAB"
                | "ANIS"
                | "CONN"
                | "BOND"
                | "NCSY"
        )
}
pub fn expand(m: &Model, line: &str) -> Result<Vec<String>> {
    if !scoped(line) {
        return Ok(vec![line.into()]);
    }
    let mut tokens = line.split_whitespace();
    let token = tokens.next().unwrap();
    let (command, selector) = token.split_once('_').unwrap();
    let selector = selector.to_ascii_uppercase();
    let mut groups = BTreeMap::<String, Vec<usize>>::new();
    let mut order = vec![];
    for (i, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
        let id = residue_id(&a.resi).to_ascii_uppercase();
        if !groups.contains_key(&id) {
            order.push(id.clone())
        }
        groups.entry(id).or_default().push(i);
    }
    let mut rows = vec![];
    let words = tokens.collect::<Vec<_>>();
    let prefix = if key(line) == "RTAB" {
        ensure!(words.len() >= 3, "RTAB 缺少表项名称或位点");
        1
    } else {
        words.iter().take_while(|x| number(x).is_ok()).count()
    };
    let selected = |id: &str, group: &[usize]| match selector.as_str() {
        "*" | "" => !id.is_empty(),
        "0" => id.is_empty(),
        _ => id == selector || class(&m.atoms[group[0]].resi).eq_ignore_ascii_case(&selector),
    };
    let keymap = m
        .atoms
        .iter()
        .map(|a| (a.key().to_ascii_uppercase(), a.key()))
        .collect::<BTreeMap<_, _>>();
    for (j, id) in order.iter().enumerate() {
        let group = &groups[id];
        if !selected(id, group) {
            continue;
        }
        let mut fields = vec![command.to_ascii_uppercase()];
        fields.extend(words[..prefix].iter().map(|x| x.to_string()));
        let mut missing = false;
        for &w in &words[prefix..] {
            if matches!(w, ">" | "<") {
                fields.push(w.into());
                continue;
            }
            let (name, equiv) = w
                .split_once("_$")
                .map_or((w, ""), |(a, _)| (a, &w[a.len()..]));
            if let Some(el) = name.strip_prefix('$') {
                let mut found = false;
                for &i in group {
                    let a = &m.atoms[i];
                    if a.el.eq_ignore_ascii_case(el) || el == "*" {
                        fields.push(format!("{}{equiv}", a.key()));
                        found = true
                    }
                }
                if !found {
                    missing = true;
                    break;
                }
                continue;
            }
            let (label, res) = if let Some((site, suffix)) = name.rsplit_once('_') {
                match suffix {
                    "+" => {
                        let Some(t) = order.get(j + 1) else {
                            missing = true;
                            break;
                        };
                        (site, t.as_str())
                    }
                    "-" => {
                        let Some(t) = j.checked_sub(1).and_then(|i| order.get(i)) else {
                            missing = true;
                            break;
                        };
                        (site, t.as_str())
                    }
                    "0" => (site, ""),
                    _ if numeric_id(suffix) => (site, suffix),
                    _ => (name, id.as_str()),
                }
            } else {
                (name, id.as_str())
            };
            let lookup = if res.is_empty() {
                label.to_string()
            } else {
                format!("{label}_{res}")
            };
            let Some(site) = keymap.get(&lookup.to_ascii_uppercase()) else {
                missing = true;
                break;
            };
            fields.push(format!("{site}{equiv}"))
        }
        if missing {
            continue;
        }
        if prefix == words.len()
            && matches!(
                key(line).as_str(),
                "ISOR" | "SIMU" | "DELU" | "RIGU" | "ANIS" | "CHIV" | "CONN" | "FLAT"
            )
        {
            fields.extend(
                group
                    .iter()
                    .filter(|&&i| !m.atoms[i].is_h())
                    .map(|&i| m.atoms[i].key()),
            );
        }
        rows.push(fields.join(" "));
        ensure!(rows.len() <= 200_000, "残基展开量过大");
    }
    ensure!(
        !rows.is_empty(),
        "残基选择 {token} 未找到包含完整目标位点的残基"
    );
    Ok(rows)
}
pub fn cards(m: &Model) -> Result<Vec<String>> {
    let mut out = vec![];
    for line in &m.cards {
        out.extend(expand(m, line)?);
        ensure!(out.len() <= 500_000, "展开后的指令过多")
    }
    Ok(out)
}
fn pair_ids(m: &Model, word: &str) -> Result<Vec<usize>> {
    if let Some(el) = word.strip_prefix('$') {
        let v = m
            .atoms
            .iter()
            .enumerate()
            .filter(|(_, a)| a.el.eq_ignore_ascii_case(el))
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        ensure!(!v.is_empty(), "没有匹配 {word} 的位点");
        return Ok(v);
    }
    Ok(vec![crate::edit::select::atom_id(m, word)?])
}
pub fn site_op(m: &Model, label: &str) -> Result<(usize, Op)> {
    let (name, op) = if let Some((site, code)) = label.split_once('@') {
        (site, crate::edit::select::image_op(m, code)?)
    } else if let Some((site, code)) = label.split_once("_$") {
        let id = format!("${code}");
        let expr = m
            .cards
            .iter()
            .find(|s| key(s) == "EQIV" && s.split_whitespace().nth(1) == Some(id.as_str()))
            .with_context(|| format!("缺少 EQIV {id}"))?;
        (
            site,
            Op::parse(&expr.split_whitespace().skip(2).collect::<String>())?,
        )
    } else {
        (label, Op::identity())
    };
    ensure!(
        m.ops.iter().any(|q| q.eq_mod(&op)),
        "{} 的对称操作与空间群不一致",
        label
    );
    Ok((crate::edit::select::atom_id(m, name)?, op))
}
pub fn relative(a: &Op, b: &Op) -> Op {
    let inv = a.inv();
    Op {
        r: inv.r * b.r,
        t: inv.apply(b.t),
    }
}
pub fn topology(m: &mut Model, card: &str) -> Result<()> {
    let mut it = card.split_whitespace();
    let kind = it.next().context("请输入连接指令")?.to_ascii_uppercase();
    let args = it.collect::<Vec<_>>();
    if kind == "CONN" {
        let n = args.iter().take_while(|t| number(t).is_ok()).count();
        ensure!((1..=2).contains(&n), "CONN 需要最大键数或连接半径");
        let limit = args[0].parse::<usize>().ok();
        let r = if n == 2 || limit.is_none() {
            Some(number(args[n - 1])?)
        } else {
            None
        };
        if let Some(r) = r {
            ensure!((0.0..=6.).contains(&r), "CONN 半径超出范围")
        }
        let ids = if n == args.len() {
            (0..m.atoms.len()).collect::<Vec<_>>()
        } else {
            args[n..]
                .iter()
                .map(|v| pair_ids(m, v))
                .collect::<Result<Vec<_>>>()?
                .concat()
        };
        for i in ids {
            let a = m.atoms[i].key();
            if let Some(max) = limit {
                m.metadata.insert(format!("maxbond.{a}"), max.to_string());
            }
            if let Some(x) = r {
                m.metadata.insert(format!("conn.{a}"), x.to_string());
            }
        }
        return Ok(());
    }
    if kind == "BIND" && args.len() >= 2 && args.iter().all(|w| w.parse::<i32>().is_ok()) {
        let parts = args
            .iter()
            .map(|w| w.parse::<i32>().unwrap())
            .collect::<BTreeSet<_>>();
        ensure!(
            (2..=256).contains(&parts.len()),
            "BIND 需要至少两个不同的 PART"
        );
        for a in &parts {
            for b in parts.range(..a) {
                m.metadata.insert(format!("bindpart.{b}.{a}"), "1".into());
            }
        }
        return Ok(());
    }
    ensure!(
        matches!(kind.as_str(), "FREE" | "BIND") && !args.is_empty() && args.len() % 2 == 0,
        "{kind} 需要成对列出位点"
    );
    for pair in args.chunks_exact(2) {
        if let (Ok(a), Ok(b)) = (pair[0].parse::<i32>(), pair[1].parse::<i32>()) {
            ensure!(kind == "BIND" && a != b, "BIND 应指定不同的 PART");
            m.metadata
                .insert(format!("bindpart.{}.{}", a.min(b), a.max(b)), "1".into());
            continue;
        }
        if pair.iter().any(|s| s.contains("_$") || s.contains('@')) {
            let (a, pa) = site_op(m, pair[0])?;
            let (b, pb) = site_op(m, pair[1])?;
            let image = relative(&pa, &pb);
            ensure!(
                (m.cell.a * (m.atoms[a].p - image.apply(m.atoms[b].p))).norm() > 0.001,
                "指定的两个位点重合"
            );
            if image.t.norm() < 1e-8 && (image.r - M::identity()).norm() < 1e-8 {
                let p = crate::crystal::pair(a, b);
                if kind == "FREE" {
                    m.exclude.insert(p);
                    m.bonds.remove(&p);
                } else {
                    m.bonds.insert(p);
                    m.exclude.remove(&p);
                }
                continue;
            }
            let same = |op: &Op| (op.r - image.r).norm() < 1e-7 && (op.t - image.t).norm() < 1e-7;
            m.image_bonds.retain(|x| {
                !(x.a == a && x.b == b && same(&x.image)
                    || x.a == b && x.b == a && same(&x.image.inv()))
            });
            m.image_bonds.push(ImageBond {
                a,
                b,
                image,
                enabled: kind == "BIND",
            });
            continue;
        }
        let ids = pair_ids(m, pair[0])?;
        let others = pair_ids(m, pair[1])?;
        ensure!(
            ids.len().saturating_mul(others.len()) <= 200000,
            "连接对数量过大"
        );
        for &a in &ids {
            for &b in &others {
                ensure!(a != b, "连接需要不同的原子");
                let p = crate::crystal::pair(a, b);
                if kind == "FREE" {
                    m.exclude.insert(p);
                    m.bonds.remove(&p);
                } else {
                    m.bonds.insert(p);
                    m.exclude.remove(&p);
                }
            }
        }
    }
    Ok(())
}
pub fn rebuild_topology(m: &mut Model) {
    m.metadata.retain(|k, _| {
        !k.starts_with("bindpart.") && !k.starts_with("maxbond.") && !k.starts_with("conn.")
    });
    m.bonds = m.imported_bonds.clone();
    m.exclude.clear();
    m.image_bonds.clear();
    let mut warnings = BTreeSet::new();
    for card in m
        .cards
        .iter()
        .filter(|x| matches!(key(x).as_str(), "FREE" | "BIND" | "CONN"))
        .cloned()
        .collect::<Vec<_>>()
    {
        let result = expand(m, &card).and_then(|rows| {
            for line in rows {
                topology(m, &line)?
            }
            Ok(())
        });
        if let Err(e) = result {
            warnings.insert(format!("连接指令 {card} · {e}"));
        }
    }
    m.notes.extend(warnings);
}
