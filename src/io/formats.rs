use super::{cif, shelx};
use crate::crystal::*;
use anyhow::{Result, bail, ensure};
use std::fmt::Write;

pub fn read(name: &str, text: &str) -> Result<Model> {
    let suffix = name.rsplit('.').next().unwrap_or(name).to_ascii_lowercase();
    let body = text.trim_start_matches('\u{feff}').trim_start();
    ensure!(!body.is_empty(), "结构文件为空");
    let m = match suffix.as_str() {
        "p4p" => super::instrument::p4p(body)?,
        "crs" => super::instrument::crs(body)?,
        "sca" => super::instrument::scalepack(body)?,
        _ if body.contains("!FORMAT=XDS_ASCII") => super::instrument::xds(body)?,
        "cif" | "mcif" | "mmcif" | "fcf" => cif::read(body, None)?,
        "ins" | "res" | "shelx" => shelx::read(body)?,
        "pdb" | "ent" => super::pdb::read(text)?,
        "mol" | "sdf" | "xyz" | "mol2" => molecule(text, &suffix)?,
        "json" if body.starts_with('{') => {
            let mut model: Model = serde_json::from_str(body)?;
            model.cell = Cell::new(model.cell.params)?;
            model
        }
        _ if body
            .lines()
            .any(|s| s.to_ascii_lowercase().starts_with("data_")) =>
        {
            cif::read(body, None)?
        }
        _ if body
            .lines()
            .any(|l| l.to_ascii_uppercase().starts_with("CELL ")) =>
        {
            shelx::read(body)?
        }
        _ => bail!("无法识别结构格式 {name}"),
    };
    m.validate()?;
    Ok(m)
}
fn field(s: &str, a: usize, b: usize) -> &str {
    s.get(a..b.min(s.len())).unwrap_or("").trim()
}
fn molecule(s: &str, kind: &str) -> Result<Model> {
    let l = s.lines().collect::<Vec<_>>();
    let mut atoms = vec![];
    let mut bonds = vec![];
    let mut orders = vec![];
    let mut unit = None;
    let mut label = l.first().copied().unwrap_or("Molecule").trim().to_string();
    match kind {
        "xyz" => {
            let n = label.parse::<usize>()?;
            ensure!(n <= 200_000 && l.len() >= n + 2, "XYZ 记录不足");
            label = l[1].into();
            for (i, t) in l.iter().skip(2).take(n).enumerate() {
                let x = t.split_whitespace().collect::<Vec<_>>();
                ensure!(x.len() >= 4, "XYZ 坐标缺失");
                let el = symbol(x[0])?;
                atoms.push(Atom::new(&format!("{el}{}", i + 1), &el, vector(&x[1..4])?))
            }
        }
        "mol2" => {
            let mut sec = "";
            let mut ids = std::collections::HashMap::new();
            for t in l {
                if t.starts_with("@<TRIPOS>") {
                    sec = t.trim();
                    continue;
                }
                let x = t.split_whitespace().collect::<Vec<_>>();
                match sec {
                    "@<TRIPOS>ATOM" if x.len() >= 6 => {
                        let e = symbol(x[5].split('.').next().unwrap())?;
                        ids.insert(x[0], atoms.len());
                        atoms.push(Atom::new(&format!("{}{}", e, x[0]), &e, vector(&x[2..5])?))
                    }
                    "@<TRIPOS>BOND" if x.len() >= 3 => {
                        if let (Some(&a), Some(&b)) = (ids.get(x[1]), ids.get(x[2])) {
                            bonds.push(pair(a, b));
                            let order = match x.get(3).copied() {
                                Some("1" | "am") => 1,
                                Some("2") => 2,
                                Some("3") => 3,
                                Some("ar") => 4,
                                _ => 0,
                            };
                            if order > 0 {
                                orders.push((a, b, order))
                            }
                        }
                    }
                    "@<TRIPOS>CRYSIN" if x.len() >= 6 => {
                        unit = Some(Cell::new(values(&x[..6])?.try_into().unwrap())?)
                    }
                    _ => {}
                }
            }
        }
        _ => {
            ensure!(
                l.len() > 3 && !l[3].contains("V3000"),
                "需要 MOL V2000 记录"
            );
            let n = field(l[3], 0, 3).parse::<usize>()?;
            let b = field(l[3], 3, 6).parse::<usize>()?;
            ensure!(l.len() >= 4 + n + b, "MOL 记录截断");
            for (i, t) in l[4..4 + n].iter().enumerate() {
                let x = t.split_whitespace().collect::<Vec<_>>();
                ensure!(x.len() >= 4, "MOL 原子记录不完整");
                let e = symbol(x[3])?;
                atoms.push(Atom::new(&format!("{e}{}", i + 1), &e, vector(&x[..3])?));
            }
            for t in &l[4 + n..4 + n + b] {
                let i: usize = field(t, 0, 3).parse()?;
                let j: usize = field(t, 3, 6).parse()?;
                ensure!(i > 0 && j > 0 && i <= n && j <= n, "MOL 键序号越界");
                bonds.push(pair(i - 1, j - 1));
                if let Ok(n @ 1..=4) = field(t, 6, 9).parse::<u8>() {
                    orders.push((i - 1, j - 1, n))
                }
            }
        }
    }
    ensure!(!atoms.is_empty(), "没有原子坐标");
    let generated = unit.is_none();
    let cell = if let Some(c) = unit {
        c
    } else {
        let mut lo = atoms[0].p;
        let mut hi = lo;
        for a in &atoms {
            lo = lo.inf(&a.p);
            hi = hi.sup(&a.p)
        }
        let dims = hi - lo + V::repeat(10.);
        Cell::new([dims.x, dims.y, dims.z, 90., 90., 90.])?
    };
    let ops = vec![Op::identity()];
    let mut m = Model::new(&label, cell, ops);
    for a in &mut atoms {
        a.p = m.cell.inv * a.p
    }
    for (i, j, n) in orders {
        m.bond_order(i, j, n)
    }
    m.atoms = atoms;
    m.bonds = bonds.into_iter().collect();
    m.imported_bonds = m.bonds.clone();
    m.fix_unit();
    if generated {
        m.notes
            .push("分子文件没有晶胞，已添加带 10 Å 间隙的 P 1 显示晶胞并保留笛卡尔原点".into())
    }
    Ok(m)
}
pub fn write(m: &Model, kind: &str) -> Result<String> {
    m.validate()?;
    let mut s = String::new();
    let sites = m
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| !a.is_q())
        .collect::<Vec<_>>();
    match kind.to_ascii_lowercase().as_str() {
        "p4p" => return super::instrument::p4p_write(m),
        "crs" => return super::instrument::crs_write(m),
        "cif" | "mcif" => return Ok(cif::write(m)),
        "json" => return Ok(serde_json::to_string_pretty(m)?),
        "ins" | "res" => return shelx::write(m, kind.eq_ignore_ascii_case("res")),
        "xyz" => {
            writeln!(s, "{}\n{}", sites.len(), m.title)?;
            for (_, a) in sites {
                let p = m.cell.a * a.p;
                writeln!(s, "{} {:.8} {:.8} {:.8}", a.el, p.x, p.y, p.z)?
            }
        }
        "pdb" | "ent" => return super::pdb::write(m),
        "mmcif" => return super::pdb::write_cif(m),
        "csv" => {
            s += "label,element,x,y,z,occupancy,Ueq,part,multiplicity\n";
            for (_, a) in sites {
                writeln!(
                    s,
                    "\"{}\",{},{:.9},{:.9},{:.9},{:.7},{:.8},{},{}",
                    a.key().replace('"', "\"\""),
                    a.el,
                    a.p.x,
                    a.p.y,
                    a.p.z,
                    a.occ,
                    a.u,
                    a.part,
                    m.mult(a.p)
                )?
            }
        }
        "mol" | "sdf" | "mol2" => {
            let ids = sites
                .iter()
                .enumerate()
                .map(|(k, (i, _))| (*i, k + 1))
                .collect::<std::collections::BTreeMap<_, _>>();
            let links = crate::geometry::direct_bonds(m)
                .into_iter()
                .filter_map(|(i, j)| {
                    Some((*ids.get(&i)?, *ids.get(&j)?, m.order(i, j).unwrap_or(1)))
                })
                .collect::<Vec<_>>();
            if kind == "mol2" {
                writeln!(
                    s,
                    "@<TRIPOS>MOLECULE\n{}\n{} {} 0 0 0\nSMALL\nNO_CHARGES\n\n@<TRIPOS>ATOM",
                    m.title,
                    sites.len(),
                    links.len()
                )?;
                for (k, (_, a)) in sites.iter().enumerate() {
                    let p = m.cell.a * a.p;
                    writeln!(
                        s,
                        "{} {} {:.7} {:.7} {:.7} {} 1 MOL 0.0",
                        k + 1,
                        a.key(),
                        p.x,
                        p.y,
                        p.z,
                        a.el
                    )?
                }
                s += "@<TRIPOS>BOND\n";
                for (k, (i, j, n)) in links.iter().enumerate() {
                    let code = if *n == 4 { "ar".into() } else { n.to_string() };
                    writeln!(s, "{} {i} {j} {code}", k + 1)?
                }
            } else {
                ensure!(
                    sites.len() < 1000 && links.len() < 1000,
                    "V2000 原子或键数超过 999"
                );
                writeln!(
                    s,
                    "{}\n  Ariadne Studio\n\n{:3}{:3}  0  0  0  0  0  0  0  0999 V2000",
                    m.title,
                    sites.len(),
                    links.len()
                )?;
                for (_, a) in sites {
                    let p = m.cell.a * a.p;
                    writeln!(
                        s,
                        "{:10.4}{:10.4}{:10.4} {:3} 0  0  0  0  0  0  0  0  0  0  0  0",
                        p.x, p.y, p.z, a.el
                    )?
                }
                for (i, j, n) in links {
                    writeln!(s, "{i:3}{j:3}{n:3}  0")?
                }
                s += "M  END\n";
                if kind == "sdf" {
                    s += "$$$$\n"
                }
            }
        }
        _ => bail!("未知结构格式 {kind}"),
    }
    Ok(s)
}
