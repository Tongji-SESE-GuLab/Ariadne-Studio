use super::State;
use crate::{crystal::*, geometry::*};
use anyhow::{Context, Result, bail, ensure};
use std::collections::BTreeSet;

pub fn atom_id(m: &Model, name: &str) -> Result<usize> {
    let n = name.trim_matches(['"', '\'']);
    if let Some(s) = n.strip_prefix('#') {
        let k: usize = s.parse()?;
        ensure!(k > 0 && k <= m.atoms.len(), "原子序号超出范围");
        return Ok(k - 1);
    }
    if let Some(i) = m.atoms.iter().position(|a| a.key().eq_ignore_ascii_case(n)) {
        return Ok(i);
    }
    let mut found = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| a.label.eq_ignore_ascii_case(n));
    let i = found.next().with_context(|| format!("没有原子 {name}"))?.0;
    ensure!(
        found.next().is_none(),
        "{name} 对应多个残基，请指定原子名_残基号"
    );
    Ok(i)
}
pub fn element_test(a: &Atom, s: &str) -> bool {
    match s.to_ascii_uppercase().as_str() {
        "M" => a.elem().is_some_and(|e| e.metal),
        "X" => matches!(a.el.as_str(), "F" | "Cl" | "Br" | "I" | "At"),
        "*" => true,
        "Q" => a.is_q(),
        "H" => a.is_h(),
        _ => a.el.eq_ignore_ascii_case(s),
    }
}
fn atom_value(a: &Atom, key: &str) -> Result<f64> {
    let s = key.rsplit('.').next().unwrap_or("").to_ascii_lowercase();
    Ok(match s.as_str() {
        "u" | "ueq" | "uiso" => a.u,
        "peak" | "qpeak" => a.peak.unwrap_or(0.),
        "sof" | "occ" | "occu" | "occupancy" => a.occ,
        "part" => a.part as f64,
        "x" => a.p.x,
        "y" => a.p.y,
        "z" if key == "z" => a.p.z,
        "z" | "number" => a.z() as f64,
        "mass" | "mw" => a.elem().map_or(0., |e| e.mass),
        "is_metal" | "metal" => a.elem().is_some_and(|e| e.metal) as u8 as f64,
        "vdw" => a.vdw(),
        "afix" => a.afix as f64,
        "charge" => a.charge as f64,
        _ => bail!("未知原子属性 {key}"),
    })
}
fn condition(a: f64, op: &str, b: f64) -> Result<bool> {
    Ok(match op {
        ">" => a > b,
        "<" => a < b,
        ">=" => a >= b,
        "<=" => a <= b,
        "=" | "==" => (a - b).abs() < 1e-6,
        "!=" | "<>" => (a - b).abs() >= 1e-6,
        _ => bail!("需要比较符"),
    })
}
fn query(m: &Model, t: &[&str], bonds: bool) -> Result<Vec<usize>> {
    let mut out = vec![];
    let s = t.join("").to_ascii_lowercase();
    let re = regex::Regex::new(r"^([a-z_0-9.]+)(>=|<=|==|!=|<>|>|<|=)([-+a-z0-9.]+)$").unwrap();
    let mut tests = vec![];
    if !s.is_empty() {
        for expr in s.split("&&") {
            let f = re.captures(expr).context("表达式示例：xatom.bai.z > 8")?;
            tests.push((f[1].to_owned(), f[2].to_owned(), number(&f[3])?));
        }
    }
    if bonds {
        for e in edges(m, &base(m)) {
            let mut a = &m.atoms[e.a];
            let mut b = &m.atoms[e.b];
            if a.z() < b.z() {
                std::mem::swap(&mut a, &mut b)
            }
            let mut pass = true;
            for (key, op, y) in &tests {
                let d = if key.ends_with("length") {
                    e.length
                } else if key.contains(".b.") {
                    atom_value(b, key)?
                } else {
                    atom_value(a, key)?
                };
                pass &= condition(d, op, *y)?;
            }
            if pass {
                out.extend([e.a, e.b])
            }
        }
    } else {
        for (k, a) in m.atoms.iter().enumerate() {
            let mut pass = true;
            for (key, op, y) in &tests {
                pass &= condition(atom_value(a, key)?, op, *y)?
            }
            if pass {
                out.push(k)
            }
        }
    }
    Ok(out)
}
pub fn ring_match(m: &Model, items: &[usize], formula: &str) -> bool {
    let formula = formula.trim();
    if formula.is_empty() {
        return true;
    }
    if let Ok(n) = formula.parse::<usize>() {
        return n == items.len();
    }
    let mut expect = std::collections::BTreeMap::<String, i32>::new();
    let mut seen = std::collections::BTreeMap::new();
    let re = regex::Regex::new(r"([A-Z][a-z]?)([0-9]*)").unwrap();
    for cap in re.captures_iter(formula) {
        *expect.entry(cap[1].to_string()).or_default() += cap[2].parse().unwrap_or(1)
    }
    for &id in items {
        *seen.entry(m.atoms[id].el.clone()).or_default() += 1
    }
    seen == expect
}
pub fn unique(mut ids: Vec<usize>) -> Vec<usize> {
    let mut seen = BTreeSet::new();
    ids.retain(|i| seen.insert(*i));
    ids
}
pub fn ids(state: &State, args: &[&str]) -> Result<Vec<usize>> {
    let m = &state.model;
    if args.is_empty() {
        return Ok(state.selection.clone());
    }
    let all = || 0..m.atoms.len();
    let mut out = vec![];
    let mut k = 0;
    while k < args.len() {
        let arg = args[k];
        k += 1;
        let l = arg.to_ascii_lowercase();
        match l.as_str() {
            "" | "," | "+" => (),
            "*" | "all" => out.extend(all()),
            "-a" | "sel" | "selected" => out.extend(state.selection.iter().copied()),
            "none" | "clear" => (),
            "inv" | "invert" | "-i" => out.extend(all().filter(|i| !state.selection.contains(i))),
            "visible" => out.extend(all().filter(|i| {
                !state.view.hidden.contains(i)
                    && (!m.atoms[*i].is_h() || state.view.hydrogen)
                    && (!m.atoms[*i].is_q() || state.view.peaks)
            })),
            "hidden" => out.extend(state.view.hidden.iter().copied()),
            "nonh" | "non-h" => {
                out.extend(all().filter(|i| !m.atoms[*i].is_h() && !m.atoms[*i].is_q()))
            }
            "metals" | "metal" => {
                out.extend(all().filter(|i| m.atoms[*i].elem().is_some_and(|e| e.metal)))
            }
            "isot" | "iso" => {
                out.extend(all().filter(|i| m.atoms[*i].aniso.is_none() && !m.atoms[*i].is_q()))
            }
            "anis" => out.extend(all().filter(|i| m.atoms[*i].aniso.is_some())),
            "npd" => out.extend(all().filter(|i| {
                m.atoms[*i]
                    .u_cart(&m.cell)
                    .symmetric_eigen()
                    .eigenvalues
                    .min()
                    <= 0.
            })),
            "part" | "fvar" | "resi" | "afix" => {
                let name = *args.get(k).context("请提供编号")?;
                k += 1;
                let n = name.parse::<i32>().unwrap_or(i32::MIN);
                out.extend(all().filter(|&i| {
                    let a = &m.atoms[i];
                    match l.as_str() {
                        "part" => a.part == n,
                        "afix" => a.afix == n,
                        "resi" => a
                            .resi
                            .split_whitespace()
                            .any(|s| s.eq_ignore_ascii_case(name)),
                        _ => a.sof.is_some_and(|x| ((x / 10.).trunc() as i32) == n),
                    }
                }))
            }
            "frag" | "fragment" => {
                let seeds = if k < args.len() {
                    ids(state, &args[k..])?
                } else {
                    state.selection.clone()
                };
                ensure!(!seeds.is_empty(), "请选择片段中的一个原子");
                let e = edges(m, &base(m));
                let labels = components(m.atoms.len(), &e);
                let comps = seeds.iter().map(|i| labels[*i]).collect::<BTreeSet<_>>();
                out.extend(all().filter(|i| comps.contains(&labels[*i])));
                break;
            }
            "near" | "sphere" => {
                let r = number(args.get(k).context("需要半径")?)?;
                k += 1;
                let seed = ids(state, &args[k..])?;
                ensure!(!seed.is_empty(), "请选择中心原子");
                for i in all() {
                    if seed.iter().any(|&j| {
                        m.ops
                            .iter()
                            .any(|op| m.cell.closest(op.apply(m.atoms[i].p) - m.atoms[j].p).2 <= r)
                    }) {
                        out.push(i)
                    }
                }
                break;
            }
            "rings" | "ring" => {
                let formula = *args.get(k).unwrap_or(&"");
                for cycle in crate::packing_contacts::cycles(m, 12)? {
                    let r = cycle.iter().map(|p| p.site).collect::<Vec<_>>();
                    if ring_match(m, &r, formula) {
                        out.extend(r)
                    }
                }
                break;
            }
            "atoms" | "bonds" | "where" => {
                if k < args.len() && args[k].eq_ignore_ascii_case("where") {
                    k += 1
                }
                out.extend(query(m, &args[k..], l == "bonds")?);
                break;
            }
            _ if arg.starts_with('$') => {
                let invert = arg.starts_with("$,") || arg.starts_with("$!");
                let types = arg[1..]
                    .trim_start_matches([',', '!'])
                    .split(',')
                    .collect::<Vec<_>>();
                out.extend(
                    all().filter(|i| types.iter().any(|x| element_test(&m.atoms[*i], x)) != invert),
                )
            }
            _ if arg.contains(',') => out.extend(ids(state, &arg.split(',').collect::<Vec<_>>())?),
            _ if arg.contains('*') || arg.contains('?') => {
                let re = regex::Regex::new(&format!(
                    "(?i)^{}$",
                    regex::escape(arg).replace(r"\*", ".*").replace(r"\?", ".")
                ))?;
                out.extend(all().filter(|i| re.is_match(&m.atoms[*i].key())))
            }
            _ if arg.contains('>') || arg.contains('<') => {
                let (a, b) = arg.split_once(['>', '<']).unwrap();
                let i = atom_id(m, a)?;
                let j = atom_id(m, b)?;
                if i <= j {
                    out.extend(i..=j)
                } else {
                    out.extend((j..=i).rev())
                }
            }
            _ => {
                if k + 1 < args.len() && matches!(args[k], ">" | "<") {
                    let i = atom_id(m, arg)?;
                    let j = atom_id(m, args[k + 1])?;
                    k += 2;
                    if i <= j {
                        out.extend(i..=j)
                    } else {
                        out.extend((j..=i).rev())
                    }
                } else {
                    out.push(atom_id(m, arg)?)
                }
            }
        }
    }
    Ok(unique(out))
}
pub fn required(s: &State, args: &[&str]) -> Result<Vec<usize>> {
    let v = ids(s, args)?;
    ensure!(!v.is_empty(), "请先选择原子，或在命令后输入原子名");
    Ok(v)
}
pub fn points(s: &State, args: &[&str]) -> Result<Vec<(usize, M, V)>> {
    let m = &s.model;
    if args.is_empty() && !s.picked.is_empty() {
        return Ok(s
            .picked
            .iter()
            .map(|q| (q.site, m.ops[q.op].r, q.frac))
            .collect());
    }
    if args.iter().any(|x| x.contains('@')) {
        args.iter()
            .map(|x| {
                let (name, code) = x.split_once('@').unwrap_or((x, ""));
                let i = atom_id(m, name)?;
                let op = if code.is_empty() {
                    Op::identity()
                } else {
                    image_op(m, code)?
                };
                Ok((i, op.r, op.apply(m.atoms[i].p)))
            })
            .collect()
    } else {
        Ok(required(s, args)?
            .into_iter()
            .map(|i| (i, M::identity(), m.atoms[i].p))
            .collect())
    }
}
pub fn positions(s: &State, args: &[&str]) -> Result<Vec<V>> {
    Ok(points(s, args)?
        .iter()
        .map(|q| s.model.cell.a * q.2)
        .collect())
}
pub fn image_op(m: &Model, code: &str) -> Result<Op> {
    if code.contains(',') {
        return Op::parse(code);
    }
    let (n, shift) = if let Some((n, w)) = code.split_once('_') {
        (n, w)
    } else if code.len() >= 4 && code.is_ascii() {
        code.split_at(code.len() - 3)
    } else {
        (code, "555")
    };
    let k = n.parse::<usize>()?;
    ensure!(
        k > 0 && k <= m.ops.len() && shift.len() == 3 && shift.bytes().all(|x| x.is_ascii_digit()),
        "对称码示例 2_555"
    );
    let mut op = m.ops[k - 1].clone();
    for (j, b) in shift.bytes().enumerate() {
        op.t[j] += b as f64 - b'5' as f64
    }
    Ok(op)
}
