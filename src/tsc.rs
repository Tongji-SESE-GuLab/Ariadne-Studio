//! Direction-dependent atomic X-ray form factors in TSC and TSCB format.
//! The tabulated Fourier transform is relative to an atom's centre. Under
//! (R,t), use f(Rᵀh) exp(2πi h·(Rp+t)). Only the Fourier part of f obeys
//! Friedel conjugacy. Add resonant dispersion *after* selecting the mate.
use crate::{crystal::*, radiation::Probe, scattering};
use anyhow::{Context, Result, bail, ensure};
use rustfft::num_complex::Complex64 as C;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, HashMap},
    fmt::Write,
    io::{Cursor, Read},
    sync::Arc,
};

#[derive(Clone, Debug)]
pub struct Table {
    pub name: String,
    pub labels: Vec<String>,
    pub dispersed: bool,
    indices: Vec<H>,
    offset: HashMap<H, usize>,
    values: Vec<C>,
    bindings: BTreeMap<String, (usize, String)>,
    cell: [f64; 6],
    ops: Vec<Op>,
}
fn get<const N: usize>(b: &mut Cursor<&[u8]>) -> Result<[u8; N]> {
    let mut bytes = [0; N];
    b.read_exact(&mut bytes).context("TSCB 意外结束")?;
    Ok(bytes)
}
fn block(b: &mut Cursor<&[u8]>) -> Result<String> {
    let n = u32::from_le_bytes(get(b)?) as usize;
    ensure!(n <= 4 * 1024 * 1024, "TSCB 头部长度无效");
    let mut bytes = vec![0; n];
    b.read_exact(&mut bytes)?;
    Ok(String::from_utf8(bytes)?.trim_end_matches('\0').to_owned())
}
fn read_label(s: &str) -> String {
    s.trim_matches(['\'', '"']).to_ascii_uppercase()
}
fn header_entry(h: &str, name: &str) -> Option<String> {
    h.lines()
        .filter_map(|l| l.split_once(':'))
        .find(|(k, _)| k.trim().eq_ignore_ascii_case(name))
        .map(|(_, v)| v.trim().to_string())
}
// Since NoSpherA2 1.3, a table can carry 16-byte identifiers encoding
// fractional coordinates, PART, and Z. Match before the first LS step.
// Retain label bindings in the project as positions move during refinement.
fn id_labels(m: &Model, ids: &[[u8; 16]]) -> Result<String> {
    let mut list = BTreeMap::new();
    for a in m.atoms.iter().filter(|a| !a.is_q()) {
        list.entry((a.z(), a.part, (a.p.x * 1e5).round() as i64))
            .or_insert_with(Vec::new)
            .push(a)
    }
    let mut names = vec![];
    for raw in ids {
        let p = V::from_fn(|i, _| {
            i32::from_le_bytes(raw[4 * i..4 * i + 4].try_into().unwrap()) as f64 * 16.
                / i32::MAX as f64
        });
        let part = i16::from_le_bytes(raw[12..14].try_into().unwrap()) as i32;
        let z = raw[14];
        let key = (p.x * 1e5).round() as i64;
        let mut matched = None;
        for k in key - 1..=key + 1 {
            if let Some(atoms) = list.get(&(z, part, k)) {
                for a in atoms {
                    if (a.p - p).amax() > 1.5e-6 {
                        continue;
                    }
                    ensure!(
                        matched.is_none(),
                        "TSC 中的坐标标识同时匹配 {} 和 {}，请核对同位点原子",
                        matched.as_deref().unwrap_or(""),
                        a.key()
                    );
                    matched = Some(a.key());
                }
            }
        }
        names.push(matched.with_context(||format!("TSC 中的 Z={z}、PART {part}、({:.7} {:.7} {:.7}) 与当前结构不符，请选择生成散射表时使用的 CIF",p.x,p.y,p.z))?);
    }
    Ok(names.join(" "))
}
const MAX_FACTORS: usize = 18_000_000;
impl Table {
    pub fn read(m: &Model, name: &str, bytes: &[u8]) -> Result<Arc<Self>> {
        ensure!(
            m.probe() == Probe::Xray && !m.nonstandard_sfac(),
            "TSC 需要 X 射线模型，去除自定义 SFAC 后再载入"
        );
        ensure!(crate::edit::safe_name(name), "散射表名称无效");
        let mut b = Cursor::new(bytes);
        let binary = crate::edit::suffix(name) == "tscb";
        let (header, labels, n, body) = if binary {
            let header = block(&mut b)?;
            let names = if header.lines().any(|s| s.trim() == "SCATTERER_IDS") {
                let width = u32::from_le_bytes(get(&mut b)?) as usize;
                ensure!((1..=200000).contains(&width), "TSCB 原子 ID 数量无效");
                let ids = (0..width)
                    .map(|_| get(&mut b))
                    .collect::<Result<Vec<_>>>()?;
                id_labels(m, &ids)?
            } else {
                block(&mut b)?
            };
            let n = u32::from_le_bytes(get(&mut b)?) as usize;
            (header, names, n, "")
        } else {
            let t = std::str::from_utf8(bytes)?.trim_start_matches('\u{feff}');
            let k = t
                .lines()
                .find(|l| l.trim().eq_ignore_ascii_case("DATA:"))
                .context("TSC 缺少 DATA:")?;
            let (h, data) = t.split_at(
                t.match_indices(k)
                    .find(|(i, _)| *i == 0 || t.as_bytes()[i - 1] == b'\n')
                    .context("无效 DATA 头")?
                    .0,
            );
            let names = if let Some(row) = header_entry(h, "SCATTERER_IDS") {
                let ids = row
                    .split_whitespace()
                    .map(|token| -> Result<[u8; 16]> {
                        ensure!(
                            token.is_ascii() && token.len() == 32,
                            "TSC 原子标识格式无效"
                        );
                        let (a, b) = token.split_at(16);
                        let mut id = [0; 16];
                        id[..8].copy_from_slice(&u64::from_str_radix(a, 16)?.to_le_bytes());
                        id[8..].copy_from_slice(&u64::from_str_radix(b, 16)?.to_le_bytes());
                        Ok(id)
                    })
                    .collect::<Result<Vec<_>>>()?;
                id_labels(m, &ids)?
            } else {
                header_entry(h, "SCATTERERS").context("TSC 缺少 SCATTERERS")?
            };
            (h.to_owned(), names, 0, &data[k.len()..])
        };
        let dispersed = match header_entry(&header, "AD")
            .as_deref()
            .map(str::to_ascii_lowercase)
            .as_deref()
        {
            Some("true" | "yes" | "1") => true,
            Some("false" | "no" | "0") | None => false,
            _ => bail!("请把 TSC 的 AD 标志设为 TRUE 或 FALSE"),
        };
        let labels = labels
            .split_whitespace()
            .map(read_label)
            .collect::<Vec<_>>();
        let width = labels.len();
        ensure!(width > 0 && width <= 200000, "散射位点数无效");
        let mut by_name = BTreeMap::new();
        for (i, k) in labels.iter().enumerate() {
            ensure!(
                !k.is_empty() && k.len() < 128 && by_name.insert(k.clone(), i).is_none(),
                "TSC 位点名无效或重复 {k}"
            )
        }
        let mut bindings = BTreeMap::new();
        for a in m.atoms.iter().filter(|a| !a.is_q()) {
            let key = read_label(&a.key());
            let col = *by_name
                .get(&key)
                .with_context(|| format!("TSC 缺少位点 {key}，请核对残基和标签"))?;
            bindings.insert(key, (col, a.el.clone()));
        }
        ensure!(!bindings.is_empty(), "请先载入结构");
        let mut out = Self {
            name: name.to_string(),
            labels,
            dispersed,
            indices: Vec::new(),
            offset: HashMap::new(),
            values: Vec::new(),
            bindings,
            cell: m.cell.params,
            ops: m.ops.clone(),
        };
        if binary {
            ensure!(
                n > 0
                    && n <= 3_000_000
                    && n.saturating_mul(width) <= MAX_FACTORS
                    && b.position() as usize + n * (12 + 16 * width) == bytes.len(),
                "TSCB 记录长度与表头不符"
            );
            out.values.reserve(n * width);
            for _ in 0..n {
                let h = [
                    i32::from_le_bytes(get(&mut b)?),
                    i32::from_le_bytes(get(&mut b)?),
                    i32::from_le_bytes(get(&mut b)?),
                ];
                out.start(h)?;
                for _ in 0..width {
                    let re = f64::from_le_bytes(get(&mut b)?);
                    let im = f64::from_le_bytes(get(&mut b)?);
                    out.push(re, im)?;
                }
            }
        } else {
            for line in body
                .lines()
                .map(str::trim)
                .filter(|l| !l.is_empty() && !l.starts_with('#'))
            {
                let mut f = line.split_whitespace();
                let mut one = || -> Result<i32> { Ok(f.next().context("缺少 h k l")?.parse()?) };
                let h = [one()?, one()?, one()?];
                out.start(h)?;
                for _ in 0..width {
                    let (a, c) = f
                        .next()
                        .and_then(|v| v.split_once(','))
                        .with_context(|| format!("TSC {h:?} 需要 {width} 个复数"))?;
                    out.push(a.parse()?, c.parse()?)?;
                }
                ensure!(f.next().is_none(), "TSC {h:?} 列数过多");
            }
        }
        ensure!(!out.indices.is_empty(), "散射因子表为空");
        Ok(Arc::new(out))
    }
    fn start(&mut self, h: H) -> Result<()> {
        ensure!(
            h.iter().all(|k| k.unsigned_abs() <= 1_000_000)
                && self.indices.len() < 3_000_000
                && self.values.len() + self.labels.len() <= MAX_FACTORS,
            "TSC 指标或表长超出范围"
        );
        ensure!(
            self.offset.insert(h, self.values.len()).is_none(),
            "TSC 中存在重复指标 {h:?}"
        );
        self.indices.push(h);
        Ok(())
    }
    fn push(&mut self, re: f64, im: f64) -> Result<()> {
        ensure!(re.is_finite() && im.is_finite(), "TSC 出现非有限数值");
        self.values.push(C::new(re, im));
        Ok(())
    }
    pub fn count(&self) -> usize {
        self.indices.len()
    }
    pub fn describe(&self) -> Value {
        json!({"name":self.name,"columns":self.labels.len(),"hkl":self.count(),"dispersed":self.dispersed,
        "bound":self.bindings.len(),"complex":self.values.iter().any(|v|v.im.abs()>1e-10)})
    }
    pub fn compatible(&self, m: &Model) -> bool {
        m.probe() == Probe::Xray
            && !m.nonstandard_sfac()
            && m.cell.params == self.cell
            && m.ops.len() == self.ops.len()
            && self.ops.iter().zip(&m.ops).all(|(a, b)| a.eq_mod(b))
            && m.atoms.iter().filter(|a| !a.is_q()).all(|a| {
                self.bindings
                    .get(&read_label(&a.key()))
                    .is_some_and(|(_, e)| e == &a.el)
            })
            && m.atoms.iter().filter(|a| !a.is_q()).count() == self.bindings.len()
    }
    pub fn column(&self, m: &Model, a: &Atom) -> Result<(usize, C)> {
        let (i, el) = self
            .bindings
            .get(&read_label(&a.key()))
            .context("散射表位点已经改变，请更新散射因子")?;
        ensure!(el == &a.el, "{} 的元素类型已经改变", a.key());
        let [re, im] = if self.dispersed {
            [0.; 2]
        } else {
            scattering::site_dispersion(m, a)
        };
        Ok((*i, C::new(re, im)))
    }
    pub fn row(&self, h: H) -> Option<(usize, bool)> {
        if let Some(&p) = self.offset.get(&h) {
            return Some((p, false));
        }
        if self.dispersed {
            return None;
        }
        self.offset
            .get(&h.map(i32::wrapping_neg))
            .map(|&p| (p, true))
    }
    pub fn value(&self, row: (usize, bool), column: usize) -> C {
        let z = self.values[row.0 + column];
        if row.1 { z.conj() } else { z }
    }
    pub fn check(&self, m: &Model, h: H) -> Result<()> {
        for op in &m.ops {
            let v = op.reciprocal(h);
            ensure!(
                self.row(v).is_some(),
                "散射表 {} 缺少 {v:?}，由 {h:?} 经 {} 生成。请扩大计算分辨率或使用 tsc off",
                self.name,
                op.xyz()
            )
        }
        Ok(())
    }
    pub fn binary(&self) -> Vec<u8> {
        let mut b = Vec::new();
        let h = if self.dispersed { "AD: TRUE\n" } else { "" };
        for s in [h, &self.labels.join(" ")] {
            b.extend((s.len() as u32).to_le_bytes());
            b.extend(s.as_bytes());
        }
        b.extend((self.indices.len() as u32).to_le_bytes());
        for (h, row) in self
            .indices
            .iter()
            .zip(self.values.chunks(self.labels.len()))
        {
            for k in h {
                b.extend(k.to_le_bytes())
            }
            for c in row {
                b.extend(c.re.to_le_bytes());
                b.extend(c.im.to_le_bytes())
            }
        }
        b
    }
    pub fn text(&self) -> String {
        let mut s = format!(
            "TITLE: Ariadne Studio\nSYMM: expanded\nAD: {}\nSCATTERERS: {}\nDATA:\n",
            if self.dispersed { "TRUE" } else { "FALSE" },
            self.labels.join(" ")
        );
        for ([h, k, l], row) in self
            .indices
            .iter()
            .zip(self.values.chunks(self.labels.len()))
        {
            write!(s, "{h} {k} {l}").unwrap();
            for v in row {
                write!(s, " {:.16e},{:.16e}", v.re, v.im).unwrap()
            }
            s.push('\n')
        }
        s
    }
}
