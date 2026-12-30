//! MTZ reflection data. The observed columns and their standard deviations
//! must come from one data set. Preserve Bijvoet pairs and negative I.
use crate::{
    crystal::*,
    reflections::{self, Data, Reflection},
};
use anyhow::{Context, Result, ensure};
use std::{collections::BTreeMap, sync::LazyLock};
type Asu = (usize, [[i32; 3]; 3]);
static ASU: LazyLock<BTreeMap<String, Asu>> =
    LazyLock::new(|| serde_json::from_str(include_str!("../../assets/asu.json")).unwrap());
fn contains((i, b): &Asu, hkl: H) -> bool {
    let [h, k, l] = b.map(|v| v[0] * hkl[0] + v[1] * hkl[1] + v[2] * hkl[2]);
    match i {
        0 => h >= 0 && k > 0 || h == 0 && k == 0 && l >= 0,
        1 => h >= 0 && (l >= h && k > h || l == h && k == h),
        2 => h >= 0 && k >= 0 && l >= 0,
        3 => h >= k && k >= 0 && (h > k || l >= 0),
        4 => h >= k && k >= 0 && (k > 0 || l >= 0),
        5 => h >= k && k >= 0 && l >= 0,
        6 => k >= 0 && (l > 0 || l == 0 && h >= 0),
        7 => k >= l && l >= h && h >= 0,
        8 => l > 0 || l == 0 && (h > 0 || h == 0 && k >= 0),
        _ => l >= 0 && (h >= 0 && k > 0 || h == 0 && k == 0),
    }
}
pub fn asu(g: &Group, ops: &[Op], h: H) -> Result<(H, usize)> {
    let rule = ASU.get(&g.xhm).context("缺少倒易不对称单元定义")?;
    for (j, op) in ops.iter().enumerate() {
        let h = op.reciprocal(h);
        if contains(rule, h) {
            return Ok((h, 2 * j + 1));
        }
        let neg = h.map(|v| -v);
        if contains(rule, neg) {
            return Ok((neg, 2 * j + 2));
        }
    }
    anyhow::bail!("无法将 {:?} 映射至 {} 倒易不对称单元", h, g.xhm)
}
struct Column {
    label: String,
    kind: String,
    id: i32,
}
struct Pair {
    index: usize,
    sig: usize,
    negative: bool,
    amplitude: bool,
}
fn columns(cols: &[Column]) -> Result<Vec<Pair>> {
    let mut choices = vec![];
    for (i, col) in cols.iter().enumerate() {
        if !matches!(col.kind.as_str(), "J" | "K" | "G" | "F") {
            continue;
        }
        let amp = matches!(col.kind.as_str(), "F" | "G");
        let anomalous = matches!(col.kind.as_str(), "K" | "G")
            || col.label.contains('+')
            || col.label.contains('-');
        let negative = col.label.contains('-') || col.label.ends_with("MINUS");
        let matching = cols
            .iter()
            .position(|q| q.id == col.id && q.label == format!("SIG{}", col.label))
            .or_else(|| {
                cols.get(i + 1)
                    .filter(|q| {
                        q.id == col.id
                            && matches!(q.kind.as_str(), "Q" | "L" | "M")
                            && q.label.starts_with("SIG")
                    })
                    .map(|_| i + 1)
            });
        if let Some(sig) = matching {
            let priority = 2 * amp as u8 + u8::from(!anomalous);
            choices.push((
                priority,
                col.id,
                Pair {
                    index: i,
                    sig,
                    negative,
                    amplitude: amp,
                },
            ))
        }
    }
    choices.sort_by_key(|(priority, id, _)| (*priority, *id));
    let (p, id, _) = choices
        .first()
        .context("MTZ 中缺少带 σ 的 I、F 或 Friedel 正负观测列")?;
    let pick = (*p, *id);
    let mut out = vec![];
    for (p, id, c) in choices {
        if (p, id) == pick
            && (out.is_empty()
                || p % 2 == 0 && !out.iter().any(|q: &Pair| q.negative == c.negative))
        {
            out.push(c)
        }
    }
    Ok(out)
}
pub fn read(name: &str, bytes: &[u8]) -> Result<(Model, Data)> {
    ensure!(
        bytes.len() >= 160 && bytes.get(..4) == Some(b"MTZ "),
        "无效的 MTZ 文件标识或头长度"
    );
    let little = match bytes[8] >> 4 {
        1 => false,
        4 => true,
        _ => u32::from_le_bytes(bytes[4..8].try_into().unwrap()) as usize <= bytes.len() / 4,
    };
    let word = |j: usize| {
        let data = bytes[j..j + 4].try_into().unwrap();
        if little {
            u32::from_le_bytes(data)
        } else {
            u32::from_be_bytes(data)
        }
    };
    let offset = word(4) as usize;
    ensure!((21..=bytes.len() / 4).contains(&offset), "MTZ 头偏移无效");
    let start = (offset - 1) * 4;
    let mut fields = vec![];
    let mut cell = None;
    let mut wave = BTreeMap::new();
    let mut cells = BTreeMap::new();
    let mut ops = vec![];
    let mut group_name = String::new();
    let mut title = String::new();
    let mut ncol = 0;
    let mut nref = 0;
    let mut missing = f64::NAN;
    let mut finished = false;
    for line in bytes[start..].chunks_exact(80).take(50000) {
        let rec = String::from_utf8_lossy(line);
        let tokens = rec.split_whitespace().collect::<Vec<_>>();
        if tokens.is_empty() {
            continue;
        }
        match tokens[0] {
            "END" => {
                finished = true;
                break;
            }
            "TITLE" => title = rec[5..].trim().to_string(),
            "NCOL" if tokens.len() >= 3 => {
                ncol = tokens[1].parse::<usize>()?;
                nref = tokens[2].parse::<usize>()?
            }
            "CELL" if tokens.len() >= 7 => {
                cell = Some(Cell::new(values(&tokens[1..7])?.try_into().unwrap())?)
            }
            "SYMINF" => group_name = rec.split('\'').nth(1).unwrap_or("").trim().to_string(),
            "SYMM" => {
                let o = Op::parse(rec[4..].trim())?.canonical();
                if !ops.iter().any(|q: &Op| q.eq_mod(&o)) {
                    ops.push(o)
                }
            }
            "VALM" if tokens.len() > 1 => {
                missing = tokens[1].parse::<f32>().unwrap_or(f32::NAN) as f64
            }
            "COLUMN" if tokens.len() >= 5 => fields.push(Column {
                label: tokens[1].to_ascii_uppercase(),
                kind: tokens[2].into(),
                id: tokens.get(5).and_then(|x| x.parse().ok()).unwrap_or(0),
            }),
            "DCELL" if tokens.len() >= 8 => {
                if let Ok(c) = Cell::new(values(&tokens[2..8])?.try_into().unwrap()) {
                    cells.insert(tokens[1].parse::<i32>()?, c);
                }
            }
            "DWAVEL" if tokens.len() >= 3 => {
                wave.insert(tokens[1].parse::<i32>()?, number(tokens[2])?);
            }
            _ => (),
        }
    }
    ensure!(
        finished
            && fields.len() == ncol
            && ncol >= 5
            && nref > 0
            && nref <= 10_000_000
            && nref <= (start - 80) / 4 / ncol,
        "MTZ 反射矩阵尺寸无效"
    );
    if ops.is_empty() {
        ops = group_ops(group(&group_name).context("MTZ 未指定有效空间群")?)
    }
    let pairs = columns(&fields)?;
    let dataset = fields[pairs[0].index].id;
    let cell = cells.remove(&dataset).or(cell).context("MTZ 缺少晶胞")?;
    let mut m = Model::new(if title.is_empty() { name } else { &title }, cell, ops);
    if let Some(&w) = wave.get(&dataset).filter(|&&x| x > 0.) {
        m.wavelength = w
    } else {
        m.notes.push("MTZ 缺少波长，初始值为 Mo Kα".into())
    }
    m.validate()?;
    let index = |name: &str| fields.iter().position(|c| c.label == name);
    let keys = ["H", "K", "L"].map(|v| index(v).context("缺少 H K L 指标列"));
    let [a, b, c] = keys;
    let axes = [a?, b?, c?];
    let batch = index("ORIGBATCH").or_else(|| index("BATCH"));
    let isym = index("M/ISYM").or_else(|| index("ISYM"));
    let inverse = m.ops.iter().map(Op::inv).collect::<Vec<_>>();
    let mut rows = Vec::with_capacity(nref);
    let mut invalid = 0;
    for k in 0..nref {
        let num = |i: usize| f32::from_bits(word(80 + (ncol * k + i) * 4)) as f64;
        let base = axes.map(num);
        ensure!(
            base.iter().all(|q| q.abs() < 1e6 && q.fract() == 0.),
            "MTZ 第 {} 行指标非整数",
            k + 1
        );
        let mut h = base.map(|q| q as i32);
        if h == [0; 3] {
            continue;
        }
        if let Some(j) = isym {
            let code = num(j) as usize & 255;
            if code > 0 {
                let op = inverse.get((code - 1) / 2).context("MTZ M/ISYM 编号无效")?;
                h = op.reciprocal(h);
                if code % 2 == 0 {
                    h = h.map(|v| -v)
                }
            }
        }
        for obs in &pairs {
            let mut y = num(obs.index);
            let mut s = num(obs.sig);
            if !y.is_finite() || !s.is_finite() || y == missing || s == missing {
                invalid += 1;
                continue;
            }
            if obs.amplitude {
                s *= 2. * y.abs();
                y *= y
            }
            let mut r = Reflection::new(if obs.negative { h.map(|i| -i) } else { h }, y, s);
            r.source_row = Some(k + 1);
            if let Some(b) = batch {
                r.batch = num(b) as i32
            }
            ensure!(r.valid(), "MTZ 观测无效");
            rows.push(r)
        }
    }
    ensure!(!rows.is_empty(), "MTZ 中没有有效强度");
    let mut notes = vec![format!(
        "MTZ 数据集 {dataset}，强度来源 {}",
        pairs
            .iter()
            .map(|p| fields[p.index].label.clone())
            .collect::<Vec<_>>()
            .join(" / ")
    )];
    if pairs[0].amplitude {
        notes.push("从 F 换算 I，按 2|F|σ(F) 传播误差".into())
    }
    if invalid > 0 {
        notes.push(format!("跳过 {invalid} 项缺失记录"))
    }
    if isym.is_some() {
        notes.push("已按 M/ISYM 恢复原始反射指标".into())
    }
    m.notes.extend(notes.clone());
    Ok((
        m,
        Data {
            name: name.into(),
            rows,
            format: 4,
            notes,
        },
    ))
}

/// Merged MTZ with I(+), I(-) kept in separate columns. An acentric site's
/// sign is defined by its symmetry mapping to the CCP4 reciprocal ASU.
pub fn write(m: &Model, d: &Data) -> Result<Vec<u8>> {
    ensure!(d.format == 4, "请先分离 HKLF 5 的重叠强度");
    let g = match_group(&m.ops).context("导出 MTZ 需要标准空间群设置")?;
    let ops = group_ops(g);
    let merged = reflections::merge(m, &d.usable(m), false).rows;
    let mut table = BTreeMap::<H, [f32; 4]>::new();
    for r in merged {
        let (h, code) = asu(g, &ops, r.h)?;
        let centric = ops.iter().any(|op| op.reciprocal(h) == h.map(|v| -v));
        let j = if code % 2 == 1 || centric { 0 } else { 2 };
        let entry = table.entry(h).or_insert([f32::NAN; 4]);
        ensure!(entry[j].is_nan(), "倒易不对称单元遇到重复记录");
        ensure!(
            (r.i as f32).is_finite() && (r.sig as f32).is_finite(),
            "强度超过 MTZ 精度范围"
        );
        entry[j] = r.i as f32;
        entry[j + 1] = r.sig as f32;
    }
    ensure!(!table.is_empty(), "没有强度数据");
    let cols: Vec<_> = if m.centrosymmetric() {
        vec![
            ("H", "H"),
            ("K", "H"),
            ("L", "H"),
            ("IMEAN", "J"),
            ("SIGIMEAN", "Q"),
        ]
    } else {
        vec![
            ("H", "H"),
            ("K", "H"),
            ("L", "H"),
            ("I(+)", "K"),
            ("SIGI(+)", "M"),
            ("I(-)", "K"),
            ("SIGI(-)", "M"),
        ]
    };
    let rows = table
        .into_iter()
        .map(|(h, [a, b, c, d])| Ok((h, [a, b, c, d, 0.])));
    write_table(m, g, &ops, &cols, rows, &[])
}

/// Emit the actual observations, order and original indices, including the
/// Friedel sign. Where HKL carries no image number, describe one unassigned
/// batch and retain the incoming numeric code separately.
pub fn unmerged(m: &Model, d: &Data) -> Result<Vec<u8>> {
    ensure!(d.format == 4, "HKLF 5 的重叠分量请保存为 HKL");
    let g = match_group(&m.ops).context("导出 MTZ 需要标准空间群设置")?;
    let ops = group_ops(g);
    let data = d.usable(m);
    ensure!(!data.is_empty(), "没有有效观测");
    let mut batches = data
        .iter()
        .filter_map(|r| (r.batch > 0).then_some(r.batch))
        .collect::<std::collections::BTreeSet<_>>();
    let unassigned = (1..=999999)
        .find(|x| !batches.contains(x))
        .context("批次号已用尽")?;
    if data.iter().any(|r| r.batch <= 0) {
        batches.insert(unassigned);
    }
    ensure!(
        batches.len() <= 100000 && batches.last().is_some_and(|&n| n <= 999999),
        "MTZ 批次超出范围"
    );
    let cols = [
        ("H", "H"),
        ("K", "H"),
        ("L", "H"),
        ("M/ISYM", "Y"),
        ("BATCH", "B"),
        ("I", "J"),
        ("SIGI", "Q"),
        ("ORIGBATCH", "I"),
    ];
    let rows = data.into_iter().map(|r| {
        let (h, isym) = asu(g, &ops, r.h)?;
        ensure!(
            isym <= 255 && (r.batch as f32) as i32 == r.batch,
            "ISYM 或批次号不能精确保存"
        );
        let batch = if r.batch <= 0 { unassigned } else { r.batch };
        Ok((
            h,
            [
                isym as f32,
                batch as f32,
                r.i as f32,
                r.sig as f32,
                r.batch as f32,
            ],
        ))
    });
    write_table(
        m,
        g,
        &ops,
        &cols,
        rows,
        &batches.into_iter().collect::<Vec<_>>(),
    )
}
fn write_table(
    m: &Model,
    g: &Group,
    ops: &[Op],
    cols: &[(&str, &str)],
    rows: impl ExactSizeIterator<Item = Result<(H, [f32; 5])>>,
    batches: &[i32],
) -> Result<Vec<u8>> {
    let count = rows.len();
    let mut bytes = vec![0u8; 80];
    bytes[..4].copy_from_slice(b"MTZ ");
    bytes[8..10].copy_from_slice(b"DA");
    let mut min = [f32::INFINITY; 8];
    let mut max = [f32::NEG_INFINITY; 8];
    let (mut lo, mut hi) = (f64::INFINITY, 0_f64);
    for row in rows {
        let (h, [a, b, c, d, e]) = row?;
        let res = m.cell.reciprocal(h).norm_squared();
        lo = lo.min(res);
        hi = hi.max(res);
        for (j, x) in [h[0] as f32, h[1] as f32, h[2] as f32, a, b, c, d, e]
            .into_iter()
            .take(cols.len())
            .enumerate()
        {
            ensure!(
                x.is_finite() || x.is_nan() && batches.is_empty(),
                "强度超过 MTZ 精度范围"
            );
            min[j] = min[j].min(x);
            max[j] = max[j].max(x);
            bytes.extend_from_slice(&x.to_le_bytes())
        }
    }
    let start = bytes.len() / 4 + 1;
    ensure!(start < i32::MAX as usize, "MTZ 偏移超限");
    bytes[4..8].copy_from_slice(&(start as u32).to_le_bytes());
    let mut record = |s: &str| -> Result<()> {
        ensure!(s.is_ascii() && s.len() <= 80, "MTZ 头记录过长 {s}");
        bytes.extend_from_slice(format!("{s:80}").as_bytes());
        Ok(())
    };
    let title = m
        .title
        .chars()
        .map(|c| if c.is_ascii_graphic() { c } else { ' ' })
        .take(73)
        .collect::<String>();
    let cell = m.cell.params.map(|x| format!("{x:.6}")).join(" ");
    record("VERS MTZ:V1.1")?;
    record(&format!("TITLE {title}"))?;
    record(&format!("NCOL {} {} {}", cols.len(), count, batches.len()))?;
    record(&format!("CELL {cell}"))?;
    record(if batches.is_empty() {
        "SORT 1 2 3 0 0"
    } else {
        "SORT 0 0 0 0 0"
    })?;
    let primitive = ops.len() / ops.iter().filter(|x| x.r == M::identity()).count();
    record(&format!(
        "SYMINF {} {} {} {} '{}' PG{}",
        ops.len(),
        primitive,
        g.hm.chars().next().unwrap(),
        g.no,
        g.xhm,
        g.point
    ))?;
    for op in ops {
        record(&format!("SYMM {}", op.xyz().to_ascii_uppercase()))?
    }
    record(&format!("RESO {lo:.14} {hi:.14}"))?;
    record("VALM NAN")?;
    for (j, (label, kind)) in cols.iter().enumerate() {
        let (low, high) = if min[j].is_finite() {
            (min[j], max[j])
        } else {
            (0., 0.)
        };
        record(&format!(
            "COLUMN {label} {kind} {low:.8e} {high:.8e} {}",
            usize::from(j >= 3)
        ))?
    }
    record("NDIF 2")?;
    for (i, name, wave) in [(0, "HKL_base", 0.), (1, "crystal", m.wavelength)] {
        for key in ["PROJECT", "CRYSTAL", "DATASET"] {
            record(&format!("{key} {i} {name}"))?
        }
        record(&format!("DCELL {i} {cell}"))?;
        record(&format!("DWAVEL {i} {wave:.8}"))?;
    }
    for chunk in batches.chunks(12) {
        record(&format!(
            "BATCH {}",
            chunk.iter().map(|v| format!("{v:6}")).collect::<String>()
        ))?;
    }
    record("END")?;
    if !batches.is_empty() {
        record("MTZBATS")?;
        for batch in batches {
            bytes.extend_from_slice(
                format!("BH   {batch:6}{:8}{:8}{:8}{}", 185, 29, 156, " ".repeat(45)).as_bytes(),
            );
            bytes.extend_from_slice(
                format!(
                    "{:80}",
                    "TITLE Observed intensities (no goniometer angles recorded)"
                )
                .as_bytes(),
            );
            let mut ints = [0i32; 29];
            ints[..3].copy_from_slice(&[185, 29, 156]);
            ints[20] = 1;
            let mut floats = [0f32; 156];
            floats[..6].copy_from_slice(&m.cell.params.map(|x| x as f32));
            floats[43] = 1.;
            floats[86] = m.wavelength as f32;
            for i in ints {
                bytes.extend_from_slice(&i.to_le_bytes())
            }
            for f in floats {
                bytes.extend_from_slice(&f.to_le_bytes())
            }
            bytes.extend_from_slice(format!("{:80}", "BHCH").as_bytes());
        }
    }
    bytes.extend_from_slice(format!("{:80}", "MTZENDOFHEADERS").as_bytes());
    Ok(bytes)
}
