//! SAME uses the next non-hydrogen records as the reference fragment.
//! Freeze both sides by site key when the file is read. A sort must not
//! change a restraint, or separate an AFIX group to put its parent first.
use super::{scoped, shelx::key};
use crate::{
    crystal::*,
    geometry,
    native::params::{atom_tokens, lookup},
};
use anyhow::{Context, Result, ensure};
use std::collections::{BTreeMap, BTreeSet};

fn heavy(m: &Model) -> impl Iterator<Item = usize> + '_ {
    m.atoms
        .iter()
        .enumerate()
        .filter_map(|(i, a)| (!a.is_h() && !a.is_q()).then_some(i))
}
fn targets(m: &Model, map: &BTreeMap<String, usize>, row: &str) -> Result<(String, usize)> {
    let words = row.split_whitespace().skip(1).collect::<Vec<_>>();
    let n = words.iter().take_while(|s| number(s).is_ok()).count();
    ensure!(
        n <= 2 && words[..n].iter().all(|s| number(s).is_ok_and(|x| x > 0.)),
        "SAME 需要正数标准差"
    );
    let mut out = vec![String::from("SAME")];
    out.extend(words[..n].iter().map(|s| s.to_string()));
    let mut sites = BTreeSet::new();
    // Explicit image references retain the user's EQIV code.
    let names = &words[n..];
    let explicit = names.iter().any(|s| s.contains("_$"));
    if explicit {
        for site in names {
            let (i, _) = scoped::site_op(m, site)?;
            if m.atoms[i].is_h() || m.atoms[i].is_q() {
                continue;
            }
            ensure!(
                sites.insert(site.to_ascii_uppercase()),
                "SAME 位点重复 {site}"
            );
            out.push(site.to_string());
        }
    } else {
        for i in atom_tokens(m, map, names)
            .with_context(|| format!("SAME 对照片段包含无效位点 {row}"))?
        {
            if m.atoms[i].is_h() || m.atoms[i].is_q() {
                continue;
            }
            let name = m.atoms[i].key();
            ensure!(
                sites.insert(name.to_ascii_uppercase()),
                "SAME 位点重复 {name}"
            );
            out.push(name)
        }
    }
    ensure!(sites.len() >= 2, "SAME 至少需要两个非氢位点");
    Ok((out.join(" "), sites.len()))
}
pub fn bind(m: &mut Model, positions: &[usize]) -> Result<()> {
    if positions.is_empty() {
        return Ok(());
    }
    let map = lookup(m);
    let mut pos = positions.iter();
    let mut cards = vec![];
    let mut references = vec![];
    for card in &m.cards {
        if key(card) != "SAME" {
            cards.push(card.clone());
            continue;
        }
        let &start = pos.next().context("缺少 SAME 参照起点")?;
        for row in scoped::expand(m, card)? {
            let (line, n) = targets(m, &map, &row)?;
            let reference = heavy(m)
                .filter(|&i| i >= start)
                .take(n)
                .map(|i| m.atoms[i].key())
                .collect::<Vec<_>>();
            ensure!(
                reference.len() == n,
                "{row} 后只有 {} 个非氢原子，需要 {n} 个",
                reference.len()
            );
            references.push(reference);
            cards.push(line)
        }
    }
    m.cards = cards;
    m.same_refs = references;
    Ok(())
}
pub fn append(m: &mut Model, card: &str, reference: &[usize]) -> Result<()> {
    let map = lookup(m);
    for row in scoped::expand(m, card)? {
        let (line, n) = targets(m, &map, &row)?;
        let sites = if reference.is_empty() {
            heavy(m).take(n).collect::<Vec<_>>()
        } else {
            reference.to_vec()
        };
        ensure!(
            sites.len() == n
                && sites
                    .iter()
                    .all(|&i| !m.atoms[i].is_h() && !m.atoms[i].is_q()),
            "SAME 参照片段需要 {n} 个非氢位点"
        );
        let keys = sites.iter().map(|&i| m.atoms[i].key()).collect::<Vec<_>>();
        if m.cards
            .iter()
            .filter(|s| key(s) == "SAME")
            .zip(&m.same_refs)
            .any(|(r, k)| r.eq_ignore_ascii_case(&line) && *k == keys)
        {
            continue;
        }
        m.cards.push(line);
        m.same_refs.push(keys)
    }
    Ok(())
}
pub fn reference(
    m: &Model,
    index: usize,
    n: usize,
    map: &BTreeMap<String, usize>,
) -> Result<Vec<usize>> {
    // Older project files only recorded header restraints.
    let v = if let Some(r) = m.same_refs.get(index) {
        r.iter()
            .map(|k| {
                map.get(&k.to_ascii_uppercase())
                    .copied()
                    .with_context(|| format!("找不到 SAME 参照 {k}"))
            })
            .collect::<Result<Vec<_>>>()?
    } else {
        heavy(m).take(n).collect::<Vec<_>>()
    };
    ensure!(
        n >= 2
            && v.len() == n
            && v.iter()
                .all(|&i| i < m.atoms.len() && !m.atoms[i].is_q() && !m.atoms[i].is_h()),
        "SAME 参照与目标的非氢位点数不一致"
    );
    ensure!(
        v.iter().collect::<BTreeSet<_>>().len() == n,
        "SAME 参照位点重复"
    );
    Ok(v)
}
/// Edges and two-bond paths of the reference graph, indexed in fragment order.
pub fn paths(reference: &[usize], adj: &[Vec<usize>]) -> Vec<(usize, usize, usize)> {
    let indices = reference
        .iter()
        .enumerate()
        .map(|(i, &s)| (s, i))
        .collect::<BTreeMap<_, _>>();
    let mut pairs = BTreeMap::new();
    for (i, &s) in reference.iter().enumerate() {
        for &k in &adj[s] {
            if let Some(&j) = indices.get(&k)
                && j > i
            {
                pairs.insert((i, j), 0);
            }
            for t in &adj[k] {
                if let Some(&j) = indices.get(t)
                    && j > i
                {
                    pairs.entry((i, j)).or_insert(1);
                }
            }
        }
    }
    pairs
        .into_iter()
        .map(|((i, j), level)| (i, j, level))
        .collect()
}
pub fn plan(m: &Model, expand_all: bool) -> Result<(Vec<String>, BTreeMap<usize, Vec<String>>)> {
    let mut header = vec![];
    let mut before = BTreeMap::<_, Vec<_>>::new();
    if !m.cards.iter().any(|r| key(r) == "SAME") {
        return Ok((header, before));
    }
    let map = lookup(m);
    let mut graph = None;
    let def = m
        .cards
        .iter()
        .find(|r| key(r) == "DEFS")
        .and_then(|r| r.split_whitespace().nth(1))
        .and_then(|t| number(t).ok())
        .unwrap_or(0.02);
    for (k, card) in m.cards.iter().filter(|r| key(r) == "SAME").enumerate() {
        let (line, n) = targets(m, &map, card)?;
        let anchor = reference(m, k, n, &map)?;
        if !expand_all
            && heavy(m)
                .filter(|&i| i >= anchor[0])
                .take(n)
                .eq(anchor.iter().copied())
        {
            before.entry(anchor[0]).or_default().push(line);
            continue;
        }
        // A discontiguous fragment is accurately represented by SADI rows.
        let adj = graph.get_or_insert_with(|| {
            let mut adj = vec![vec![]; m.atoms.len()];
            for (a, b) in geometry::direct_bonds(m) {
                adj[a].push(b);
                adj[b].push(a)
            }
            adj
        });
        let mut words = line.split_whitespace().skip(1);
        let a = words
            .clone()
            .next()
            .and_then(|s| number(s).ok())
            .unwrap_or(def);
        let b = words
            .clone()
            .nth(1)
            .and_then(|s| number(s).ok())
            .unwrap_or(2. * a);
        let target = words
            .by_ref()
            .skip_while(|s| number(s).is_ok())
            .collect::<Vec<_>>();
        let pairs = paths(&anchor, adj);
        ensure!(!pairs.is_empty(), "SAME 参照片段无可导出的 1,2 或 1,3 距离");
        for (i, j, level) in pairs {
            header.push(format!(
                "SADI {} {} {} {} {}",
                [a, b][level],
                m.atoms[anchor[i]].key(),
                m.atoms[anchor[j]].key(),
                target[i],
                target[j]
            ))
        }
    }
    Ok((header, before))
}
pub fn explicit(m: &mut Model) -> Result<()> {
    if m.cards.iter().any(|r| key(r) == "SAME") {
        let (lines, _) = plan(m, true)?;
        m.cards.retain(|r| key(r) != "SAME");
        m.cards.extend(lines);
        m.same_refs.clear();
    }
    Ok(())
}
