//! Instrument metadata and cells accompanying reduced intensity data.
use crate::{crystal::*, io::shelx, uncertainty::GeometrySu};
use anyhow::{Context, Result, ensure};
use std::{collections::BTreeMap, fmt::Write};

fn entries<'a>(text: &'a str) -> BTreeMap<String, &'a str> {
    let mut fields = BTreeMap::new();
    for l in text.lines() {
        if let Some((k, v)) = l.trim().split_once(char::is_whitespace) {
            let key = k.to_ascii_uppercase();
            if key != "REF1K" && key != "REF2K" {
                fields.entry(key).or_insert(v.trim());
            }
        }
    }
    fields
}
fn six_values(text: &str) -> Result<[f64; 6]> {
    let nums = text.split_whitespace().take(6).collect::<Vec<_>>();
    values(&nums)?
        .try_into()
        .map_err(|_| anyhow::anyhow!("需要六个晶胞参数"))
}
pub fn p4p_get(text: &str, key: &str) -> Option<String> {
    let key = key.to_ascii_uppercase();
    let values = text
        .lines()
        .filter_map(|l| {
            let (k, v) = l.trim().split_once(char::is_whitespace)?;
            k.eq_ignore_ascii_case(&key).then(|| v.trim().into())
        })
        .collect::<Vec<String>>();
    (!values.is_empty()).then(|| values.join("\n"))
}
pub fn p4p(text: &str) -> Result<Model> {
    let fields = entries(text);
    let get = |key: &str| fields.get(key).copied().unwrap_or("");
    let cell = Cell::new(six_values(get("CELL")).context("P4P 缺少有效 CELL 记录")?)?;
    let sg = get("SPACEGROUP");
    let ops = if let Some(g) = group(sg) {
        group_ops(g)
    } else {
        vec![Op::identity()]
    };
    let mut m = Model::new(get("TITLE"), cell, ops);
    if m.title.is_empty() {
        m.title = "SAINT".into()
    }
    if sg.is_empty() {
        m.notes
            .push("P4P 仅给出晶格信息，先以 P 1 读入，可在求解中筛选空间群".into())
    }
    m.z = number(get("Z")).ok().filter(|q| *q > 0.).unwrap_or(1.);
    if let Ok(sd) = six_values(get("CELLSD")) {
        m.extra.push(format!(
            "ZERR {} {}",
            m.z,
            sd.map(|x| x.to_string()).join(" ")
        ))
    }
    let source = get("SOURCE").split_whitespace().collect::<Vec<_>>();
    let wavelength = source
        .iter()
        .take(2)
        .find_map(|x| number(x).ok())
        .filter(|x| *x > 0.);
    if let Some(w) = wavelength {
        m.wavelength = w
    } else {
        m.notes.push("未读到射线波长，暂用 Mo Kα 0.71073 Å".into())
    }
    if let Some(&name) = source.first().filter(|n| number(n).is_err() && **n != "?") {
        m.metadata
            .insert("diffrn_radiation_type".into(), name.into());
    }
    for (item, tag) in [
        ("MORPH", "exptl_crystal_description"),
        ("CCOLOR", "exptl_crystal_colour"),
    ] {
        if !matches!(get(item), "?" | "" | ".") {
            m.metadata.insert(tag.into(), get(item).into());
        }
    }
    let csize = get("CSIZE").split_whitespace().collect::<Vec<_>>();
    if let Some(fields) = csize.get(..3)
        && let Ok(mut sizes) = values(fields)
        && sizes.iter().all(|&x| x > 0.)
    {
        sizes.sort_by(f64::total_cmp);
        for (name, x) in ["min", "mid", "max"].iter().zip(&sizes) {
            m.metadata
                .insert(format!("exptl_crystal_size_{name}"), x.to_string());
        }
        m.cards
            .push(format!("SIZE {} {} {}", sizes[2], sizes[1], sizes[0]))
    }
    if let Some(t) = csize
        .get(4)
        .and_then(|x| number(x).ok())
        .filter(|&v| v > -273.15)
    {
        m.cards.push(format!("TEMP {t}"));
        m.metadata.insert(
            "diffrn_ambient_temperature".into(),
            format!("{:.4}", t + 273.15),
        );
    }
    for (key, value) in &fields {
        if !["SAINOV", "SAINGL", "SAINMC"].contains(&key.as_str()) {
            m.metadata.insert(format!("p4p.{key}"), value.to_string());
        }
    }
    let chem = get("CHEM").split_whitespace().collect::<String>();
    let re = regex::Regex::new(r"([A-Z][a-z]?)([0-9]+(?:\.[0-9]+)?)?").unwrap();
    let mut index = 0;
    let mut counts = vec![];
    let mut explicit = false;
    for cap in re.captures_iter(&chem) {
        if cap.get(0).unwrap().start() != index {
            break;
        }
        let Ok(el) = strict_symbol(&cap[1]) else {
            break;
        };
        if el == "Q" || m.sfac.contains(&el) {
            break;
        }
        explicit |= cap.get(2).is_some();
        m.sfac.push(el);
        counts.push(cap.get(2).map_or(Ok(1.), |x| number(x.as_str()))? * m.z);
        index = cap.get(0).unwrap().end();
    }
    if explicit && index == chem.len() {
        m.unit = counts
    } else if !m.sfac.is_empty() {
        m.notes
            .push(format!("元素 {} 待填写化学式和 Z", m.sfac.join("、")))
    }
    let n = text
        .lines()
        .filter(|l| l.trim_start().starts_with("REF1K"))
        .count();
    if n > 0 {
        m.metadata.insert("p4p.REF1K_count".into(), n.to_string());
    }
    m.validate()?;
    Ok(m)
}
pub fn import_metadata(m: &mut Model, source: &Model, replace: bool) -> Result<usize> {
    let mut count = 0;
    for (key, value) in &source.metadata {
        if ![
            "p4p.",
            "exptl_",
            "diffrn_",
            "cell_measurement_",
            "chemical_name_",
        ]
        .iter()
        .any(|p| key.starts_with(p))
        {
            continue;
        }
        if replace || !m.metadata.contains_key(key) {
            m.metadata.insert(key.clone(), value.clone());
            count += 1
        }
    }
    for card in &source.cards {
        let key = shelx::key(card);
        if !matches!(key.as_str(), "TEMP" | "SIZE") {
            continue;
        }
        if replace {
            m.cards.retain(|c| shelx::key(c) != key)
        }
        if !m.cards.iter().any(|c| shelx::key(c) == key) {
            m.cards.push(card.clone());
            count += 1
        }
    }
    if source
        .cell
        .params
        .iter()
        .zip(&m.cell.params)
        .any(|(a, b)| (a - b).abs() > 0.005 * a.abs())
    {
        m.notes
            .push("实验记录中的晶胞与模型相差超过 0.5%，请检查样品和衍射批次".into())
    }
    Ok(count)
}
pub fn p4p_write(m: &Model) -> Result<String> {
    let get = |key: &str| {
        m.metadata
            .get(key)
            .map(|v| v.replace(['\r', '\n'], " "))
            .unwrap_or("?".into())
    };
    let mut out = format!(
        "FILEID Ariadne Studio {}\nTITLE  {}\n",
        env!("CARGO_PKG_VERSION"),
        m.title.replace(['\r', '\n'], " ")
    );
    writeln!(
        out,
        "CHEM   {}\nZ      {}",
        if m.unit.len() == m.sfac.len() && !m.unit.is_empty() {
            m.formula().replace(' ', "")
        } else {
            m.sfac.join("")
        },
        m.z
    )?;
    if m.group != "Custom" {
        writeln!(out, "SPACEGROUP {}", m.group)?
    }
    writeln!(
        out,
        "CELL   {} {:.6}",
        m.cell.params.map(|x| format!("{x:12.7}")).join(" "),
        m.cell.volume
    )?;
    let same = m
        .metadata
        .get("p4p.CELL")
        .and_then(|s| six_values(s).ok())
        .is_some_and(|p| p == m.cell.params);
    let volume_esd = if same {
        m.metadata
            .get("p4p.CELLSD")
            .and_then(|s| s.split_whitespace().nth(6))
            .and_then(|x| number(x).ok())
    } else {
        None
    };
    writeln!(
        out,
        "CELLSD {} {:.6}",
        m.cell_su().map(|x| format!("{x:12.7}")).join(" "),
        volume_esd
            .or_else(|| GeometrySu::new(m).volume())
            .unwrap_or(0.)
    )?;
    writeln!(
        out,
        "SOURCE {} {:.8}",
        get("diffrn_radiation_type")
            .split_whitespace()
            .next()
            .unwrap_or("?"),
        m.wavelength
    )?;
    for (item, tag) in [
        ("MORPH", "exptl_crystal_description"),
        ("CCOLOR", "exptl_crystal_colour"),
    ] {
        writeln!(out, "{item} {}", get(tag))?
    }
    let t = m
        .cards
        .iter()
        .find(|c| shelx::key(c) == "TEMP")
        .and_then(|c| c.split_whitespace().nth(1))
        .and_then(|x| number(x).ok())
        .or_else(|| {
            number(&get("diffrn_ambient_temperature"))
                .ok()
                .map(|v| v - 273.15)
        });
    let sizes = m
        .cards
        .iter()
        .find(|c| shelx::key(c) == "SIZE")
        .and_then(|c| values(&c.split_whitespace().skip(1).take(3).collect::<Vec<_>>()).ok())
        .filter(|v| v.len() == 3);
    let sizes = if let Some(mut data) = sizes {
        data.sort_by(f64::total_cmp);
        data.iter()
            .map(|x| x.to_string())
            .collect::<Vec<_>>()
            .join(" ")
    } else {
        ["min", "mid", "max"]
            .map(|name| get(&format!("exptl_crystal_size_{name}")))
            .join(" ")
    };
    writeln!(
        out,
        "CSIZE  {sizes} ? {}",
        t.map(|x| format!("{x:.5}")).unwrap_or("?".into())
    )?;
    if same {
        for k in [
            "ORT1", "ORT2", "ORT3", "ZEROS", "ADPAR", "ADCOR", "BRAVAIS", "LIMITS", "MOSAIC",
        ] {
            let v = get(&format!("p4p.{k}"));
            if v != "?" {
                writeln!(out, "{k} {v}")?
            }
        }
    }
    Ok(out)
}
pub fn xds(text: &str) -> Result<Model> {
    let header = text
        .lines()
        .take_while(|l| l.starts_with('!'))
        .collect::<Vec<_>>()
        .join(" ");
    let field = |s: &str| {
        header
            .split_once(&format!("{s}="))
            .map(|(_, r)| r.trim())
            .unwrap_or("")
    };
    let cell = Cell::new(
        six_values(field("UNIT_CELL_CONSTANTS")).context("XDS 文件缺少 UNIT_CELL_CONSTANTS")?,
    )?;
    let g = field("SPACE_GROUP_NUMBER")
        .split_whitespace()
        .next()
        .and_then(group);
    let mut m = Model::new(
        "XDS_ASCII",
        cell,
        g.map(group_ops).unwrap_or_else(|| vec![Op::identity()]),
    );
    if let Some(w) = field("X-RAY_WAVELENGTH").split_whitespace().next() {
        m.wavelength = number(w)?;
    }
    if let Some(v) = field("FRIEDEL'S_LAW").split_whitespace().next() {
        m.metadata.insert("xds.friedel".into(), v.into());
    }
    if g.is_none() {
        m.notes.push("没有已指定的空间群，先以 P 1 载入".into())
    }
    m.validate()?;
    Ok(m)
}
pub fn scalepack(text: &str) -> Result<Model> {
    let line = text.lines().nth(2).context("SCALEPACK 缺少晶胞记录")?;
    let cell = Cell::new(six_values(line)?)?;
    let key = line.split_whitespace().skip(6).collect::<Vec<_>>().join("");
    let g = group(&key).context("SCALEPACK 中的空间群无效")?;
    let mut m = Model::new("SCALEPACK", cell, group_ops(g));
    m.notes
        .push("请在晶体信息中核对实验波长，初始值为 Mo Kα".into());
    Ok(m)
}
pub fn extract_cell(m: &Model) -> Result<Vec<String>> {
    let centering = crate::lattice::centering(m);
    let cell = &m.cell;
    let reduced = crate::lattice::reduce(cell, centering)?;
    let mut fields = vec![centering.to_string()];
    let add = |fields: &mut Vec<String>, p: &[f64], x: f64| {
        fields.extend(p.iter().copied().chain([x]).map(|x| {
            format!("{x:.8}")
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_string()
        }))
    };
    add(&mut fields, &cell.params, cell.volume);
    add(
        &mut fields,
        &m.cell_su(),
        GeometrySu::new(m).volume().unwrap_or(0.),
    );
    add(&mut fields, &reduced.cell.params, reduced.cell.volume);
    ensure!(fields.len() == 22, "提取晶胞字段错误");
    Ok(fields)
}

/// CRS keeps the indexed faces in their measured order. Each FACE record
/// consists of integer Miller indices and a positive plane offset.
pub fn crs(text: &str) -> Result<Model> {
    let mut header = String::new();
    let mut sym = String::new();
    let mut faces = Vec::new();
    for raw in shelx::logical(text) {
        let body = raw.split('!').next().unwrap_or("").trim();
        let Some((name, args)) = body.split_once(char::is_whitespace) else {
            continue;
        };
        let args = args.trim();
        match name.to_ascii_uppercase().as_str() {
            "TITLE" | "TITL" => writeln!(header, "TITL {args}")?,
            "SPGR" | "SPACEGROUP" => sym = args.to_owned(),
            "CELL" | "ZERR" | "SFAC" | "UNIT" => writeln!(header, "{name} {args}")?,
            "FACE" => {
                let fields = args.split_whitespace().collect::<Vec<_>>();
                ensure!(fields.len() >= 4, "FACE 应包含 h k l 和晶面距");
                let h: H = [fields[0].parse()?, fields[1].parse()?, fields[2].parse()?];
                let x = number(fields[3])?;
                ensure!(
                    h != [0; 3] && h.iter().all(|n| n.unsigned_abs() < 1_000_000) && x > 0.,
                    "无效晶面 {args}"
                );
                ensure!(faces.len() < 1024, "晶面记录过多");
                faces.push((h, x))
            }
            _ => (),
        }
    }
    header += "LATT -1\nHKLF 4\nEND\n";
    let mut m = shelx::read(&header)?;
    if !sym.is_empty() && sym != "?" {
        let g = group(&sym).with_context(|| format!("CRS 的空间群 {sym} 无法识别"))?;
        m.ops = group_ops(g);
        m.group = g.xhm.clone();
        m.metadata.insert("crs.space_group".into(), g.short.clone());
    } else {
        m.notes
            .push("CRS 未指定空间群，先按 P 1 读取，可用 sge 从衍射数据筛选".into());
    }
    if !faces.is_empty() {
        m.metadata.remove("crs.mm");
        m.metadata
            .insert("crs.faces".into(), serde_json::to_string(&faces)?);
    }
    m.validate()?;
    Ok(m)
}

pub fn crs_write(m: &Model) -> Result<String> {
    let g = match_group(&m.ops).context("导出 CRS 需要已知的空间群")?;
    let mut s = format!(
        "TITLE {}\nCELL {} {}\nZERR {} {}\n",
        m.title.replace(['\r', '\n'], " "),
        m.wavelength,
        m.cell.params.map(|x| x.to_string()).join(" "),
        m.z,
        m.cell_su().map(|x| x.to_string()).join(" ")
    );
    let mut system = g.system.clone();
    if let Some(x) = system.get_mut(0..1) {
        x.make_ascii_uppercase()
    }
    writeln!(
        s,
        "LATT {system} {}\nSPGR {}",
        crate::lattice::centering(m),
        g.short
    )?;
    if !m.sfac.is_empty() {
        if m.extra.iter().any(|l| shelx::key(l) == "SFAC") {
            for el in &m.sfac {
                if let Some(raw) = m.extra.iter().find(|l| {
                    shelx::key(l) == "SFAC"
                        && l.split_whitespace()
                            .nth(1)
                            .is_some_and(|x| x.eq_ignore_ascii_case(el))
                }) {
                    writeln!(s, "{raw}")?
                } else {
                    writeln!(s, "SFAC {el}")?
                }
            }
        } else {
            writeln!(s, "SFAC {}", m.sfac.join(" "))?
        }
        if m.unit.len() == m.sfac.len() {
            writeln!(
                s,
                "UNIT {}",
                m.unit
                    .iter()
                    .map(f64::to_string)
                    .collect::<Vec<_>>()
                    .join(" ")
            )?
        }
    }
    for ([h, k, l], x) in faces(m)? {
        writeln!(s, "FACE {h} {k} {l} {x}")?
    }
    Ok(s)
}
pub fn faces(m: &Model) -> Result<Vec<(H, f64)>> {
    Ok(if let Some(raw) = m.metadata.get("crs.faces") {
        serde_json::from_str(raw)?
    } else {
        vec![]
    })
}
pub fn import_faces(m: &mut Model, source: &Model) -> Result<usize> {
    let faces = faces(source)?;
    if !faces.is_empty() {
        ensure!(
            source
                .cell
                .params
                .iter()
                .zip(m.cell.params)
                .all(|(&x, y)| (x - y).abs() <= x.abs() * 0.005),
            "晶胞相差超过 0.5%，请先检查晶面指数和坐标系"
        );
        m.metadata.remove("crs.mm");
        m.metadata
            .insert("crs.faces".into(), serde_json::to_string(&faces)?);
    }
    Ok(faces.len())
}
