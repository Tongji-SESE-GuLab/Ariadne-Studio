//! Chemical composition, mass envelopes and solvent estimates.
//! Isotope mass, natural abundance and coherent neutron lengths are from
//! OlexSys xlib/chemdata.cpp, see tools/extract_isotopes.py and licenses.
use crate::crystal::*;
use anyhow::{Context, Result, bail, ensure};
use nalgebra::{DMatrix, DVector};
use serde::Deserialize;
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::LazyLock};

#[derive(Deserialize)]
struct Tables {
    isotopes: BTreeMap<String, Vec<[f64; 2]>>,
    neutron: BTreeMap<String, [f64; 3]>,
}
static TABLES: LazyLock<Tables> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/isotopes.json")).unwrap());
/// Bound coherent length (real and imaginary, fm) and thermal absorption (barn).
pub fn neutron(symbol: &str) -> Option<[f64; 3]> {
    TABLES.neutron.get(symbol).copied()
}

/// Use the tabulated weights directly for reproducibility of CalcCHN.
fn chn_weight(el: &str) -> f64 {
    TABLES.isotopes.get(el).map_or_else(
        || ELEMENTS[el].mass,
        |v| v.iter().map(|&[m, x]| m * x).sum(),
    )
}

#[derive(Default, Clone, Debug)]
pub struct Formula(pub Vec<(String, f64)>);
impl Formula {
    fn add(&mut self, k: &str, v: f64) -> Result<()> {
        ensure!(ELEMENTS.contains_key(k) && k != "Q", "未知元素 {k}");
        let n = if let Some((_, count)) = self.0.iter_mut().find(|(el, _)| el == k) {
            *count += v;
            *count
        } else {
            self.0.push((k.to_owned(), v));
            v
        };
        ensure!((0.0..1e7).contains(&n), "化学式中 {k} 的计数无效");
        Ok(())
    }
    fn extend(&mut self, rhs: &Self, n: f64) -> Result<()> {
        for (k, v) in &rhs.0 {
            self.add(k, v * n)?
        }
        Ok(())
    }
    pub fn parse(text: &str) -> Result<Self> {
        let mut clean = String::new();
        for c in text.chars() {
            if c.is_whitespace() {
                continue;
            }
            clean.push(match c {
                '₀'..='₉' => char::from(b'0' + (c as u32 - '₀' as u32) as u8),
                '·' | '•' | '∙' | '⋅' | '*' => '+',
                _ => c,
            });
        }
        ensure!(
            clean.is_ascii() && clean.len() < 8192,
            "请用元素符号、括号、数字和结晶水间隔点填写化学式"
        );
        let mut p = Parser { input: &clean };
        let f = p.group(0)?;
        ensure!(p.input.is_empty(), "请检查化学式 {}", p.input);
        ensure!(f.mass() > 0., "化学式缺少有效元素");
        Ok(f)
    }
    pub fn current(m: &Model, per_formula: bool) -> Result<Self> {
        let mut f = Self::default();
        for (k, v) in m.counts() {
            f.add(&k, if per_formula { v / m.z } else { v })?
        }
        ensure!(f.mass() > 0., "请输入化学式或载入结构");
        Ok(f)
    }
    pub fn declare(&self, m: &mut Model) {
        for (k, _) in &self.0 {
            if !m.sfac.contains(k) {
                m.sfac.push(k.clone())
            }
        }
        m.unit = m.sfac.iter().map(|k| self.count(k) * m.z).collect()
    }
    pub fn mass(&self) -> f64 {
        self.0.iter().map(|(k, v)| chn_weight(k) * v).sum()
    }
    fn count(&self, k: &str) -> f64 {
        self.0.iter().find(|(e, _)| e == k).map_or(0., |x| x.1)
    }
    fn percent(&self, k: &str) -> f64 {
        100. * chn_weight(k) * self.count(k) / self.mass()
    }
    pub fn label(&self) -> String {
        let mut el = self.0.iter().filter(|(_, n)| *n > 0.).collect::<Vec<_>>();
        let carbon = self.count("C") > 0.;
        el.sort_by_key(|(e, _)| {
            (
                match e.as_str() {
                    "C" if carbon => 0,
                    "H" if carbon => 1,
                    _ => 2,
                },
                e,
            )
        });
        el.iter()
            .map(|(e, n)| {
                if (n - 1.).abs() < 1e-7 {
                    e.clone()
                } else {
                    format!(
                        "{e}{}",
                        format!("{n:.6}")
                            .trim_end_matches('0')
                            .trim_end_matches('.')
                    )
                }
            })
            .collect()
    }
    pub fn chn(&self) -> Value {
        let elements=self.0.iter().map(|(k,v)|json!({"element":k,"n_formula":v,"mass":v*chn_weight(k),"percent":self.percent(k)})).collect::<Vec<_>>();
        json!({"formula":self.label(),"mass":self.mass(),"C_percent":self.percent("C"),"H_percent":self.percent("H"),"N_percent":self.percent("N"),"elements":elements})
    }
    pub fn spectrum(&self, threshold: f64) -> Result<Value> {
        ensure!(
            (1e-10..=100.).contains(&threshold),
            "相对强度下限应在 1e-10 至 100 之间"
        );
        let mut envelope = singleton();
        let mut count = 0;
        for (k, n) in &self.0 {
            ensure!(
                (n - n.round()).abs() < 1e-5,
                "{} 在当前式量中的计数为 {n:.5}，请指定具有整数计数的分子式",
                k
            );
            let mut n = n.round() as u32;
            if n == 0 {
                continue;
            }
            count += n;
            ensure!(count <= 25000, "分子式超过 25000 个原子");
            let table = TABLES
                .isotopes
                .get(k)
                .with_context(|| format!("缺少 {k} 的同位素数据"))?;
            let total = table.iter().map(|a| a[1]).sum::<f64>();
            let mut span = table
                .iter()
                .map(|&[m, p]| (m.round() as i32, (p / total, m)))
                .collect::<Peaks>();
            while n != 0 {
                if n & 1 == 1 {
                    envelope = convolve(&envelope, &span)?;
                }
                n >>= 1;
                if n != 0 {
                    span = convolve(&span, &span)?;
                }
            }
        }
        let max = envelope.values().map(|a| a.0).fold(0., f64::max);
        let mut peaks = Vec::new();
        for (nominal, (p, m)) in envelope {
            let intensity = 100. * (p / max);
            if intensity >= threshold {
                peaks.push(
                    json!({"nominal":nominal,"mass_da":m,"intensity":intensity,"probability":p}),
                )
            }
        }
        Ok(
            json!({"formula":self.label(),"mass":self.mass(),"isotope_peaks":peaks,"cutoff_percent":threshold,"abundance":"natural"}),
        )
    }
}

struct Parser<'a> {
    input: &'a str,
}
impl Parser<'_> {
    fn take(&mut self) -> u8 {
        let x = self.peek();
        if x != 0 {
            self.input = &self.input[1..]
        }
        x
    }
    fn peek(&self) -> u8 {
        self.input.as_bytes().first().copied().unwrap_or(0)
    }
    fn factor(&mut self) -> Result<f64> {
        if !matches!(self.peek(), b'0'..=b'9' | b'.') {
            return Ok(1.);
        }
        let s = self.input;
        while self.peek().is_ascii_digit() {
            self.take();
        }
        if self.peek() == b'.' {
            self.take();
            ensure!(self.peek().is_ascii_digit(), "缺少小数位，分隔组分请使用 ·");
            while self.peek().is_ascii_digit() {
                self.take();
            }
        }
        let n = s[..s.len() - self.input.len()].parse::<f64>()?;
        if self.peek() != b'/' {
            return Ok(n);
        }
        self.take();
        let s = self.input;
        while self.peek().is_ascii_digit() {
            self.take();
        }
        let d = s[..s.len() - self.input.len()].parse::<f64>()?;
        ensure!(d > 0., "组成分母不能为零");
        Ok(n / d)
    }
    fn group(&mut self, depth: usize) -> Result<Formula> {
        ensure!(depth < 32, "化学式括号嵌套过深");
        let mut result = Formula::default();
        loop {
            let multiple = self.factor()?;
            let mut part = Formula::default();
            loop {
                match self.peek() {
                    b'A'..=b'Z' => {
                        let start = self.input;
                        self.take();
                        if self.peek().is_ascii_lowercase() {
                            self.take();
                        }
                        let el = &start[..start.len() - self.input.len()];
                        part.add(el, self.factor()?)?;
                    }
                    b'(' | b'[' | b'{' => {
                        let close = match self.take() {
                            b'(' => b')',
                            b'[' => b']',
                            _ => b'}',
                        };
                        let nested = self.group(depth + 1)?;
                        ensure!(self.take() == close, "化学式括号不匹配");
                        part.extend(&nested, self.factor()?)?
                    }
                    0 | b'+' | b')' | b']' | b'}' => break,
                    _ => bail!("化学式无法解析 {}", self.input),
                }
            }
            ensure!(!part.0.is_empty(), "化学式中有空的组分");
            result.extend(&part, multiple)?;
            if self.peek() != b'+' {
                return Ok(result);
            }
            self.take();
        }
    }
}

// Each nominal mass holds (probability, exact mass centroid). A distribution
// carried through exponentiation by squaring retains both moments per bin.
type Peaks = BTreeMap<i32, (f64, f64)>;
fn singleton() -> Peaks {
    BTreeMap::from([(0, (1., 0.))])
}
fn convolve(a: &Peaks, b: &Peaks) -> Result<Peaks> {
    ensure!(
        a.len().saturating_mul(b.len()) <= 12_000_000,
        "同位素峰数过多"
    );
    let mut out = Peaks::new();
    for (&ia, &(pa, ma)) in a {
        for (&ib, &(pb, mb)) in b {
            let p = pa * pb;
            if p < 1e-22 {
                continue;
            }
            let entry = out.entry(ia + ib).or_default();
            entry.0 += p;
            entry.1 += (ma + mb) * p;
        }
    }
    out.retain(|_, v| {
        v.1 /= v.0;
        v.0 > 1e-19
    });
    Ok(out)
}

/// The percentages are affine in *mass fractions*. Fit in this parameterization
/// before converting the optimal simplex point into stoichiometric coefficients.
pub fn fit_chn(args: &[&str]) -> Result<Value> {
    let base = Formula::parse(
        args.first()
            .context("fitchn 主体式 溶剂式… C:百分比 H:百分比 N:百分比")?,
    )?;
    let mut solvents = vec![];
    let mut obs = BTreeMap::new();
    for t in &args[1..] {
        if let Some((k, v)) = t.split_once(':') {
            let e = strict_symbol(k)?;
            let x = number(v.trim_end_matches('%'))?;
            ensure!(
                ELEMENTS.contains_key(&e)
                    && (0.0..=100.).contains(&x)
                    && obs.insert(e, x).is_none(),
                "无效的元素含量 {t}"
            );
        } else {
            solvents.push(Formula::parse(t)?)
        }
    }
    ensure!(
        !obs.is_empty() && (1..=32).contains(&solvents.len()),
        "指定实测质量百分比和 1–32 种候选溶剂"
    );
    ensure!(obs.values().sum::<f64>() <= 101., "实测含量之和超过 101%");
    let el = obs.keys().collect::<Vec<_>>();
    let y = DVector::from_iterator(el.len(), el.iter().map(|k| obs[*k] - base.percent(k)));
    let mut rows = vec![];
    let mut fit = |indices: &[usize]| -> Result<()> {
        let a = DMatrix::from_fn(el.len(), indices.len(), |i, j| {
            solvents[indices[j]].percent(el[i]) - base.percent(el[i])
        });
        let svd = a.svd(true, true);
        if svd.singular_values.min() < 1e-9 {
            return Ok(());
        }
        let Ok(x) = svd.solve(&y, 1e-9) else {
            return Ok(());
        };
        let host = 1. - x.sum();
        if host <= 1e-8 || x.min() <= 0. {
            return Ok(());
        }
        let mut total = base.clone();
        let mut name = base.label();
        let mut fit_parts = BTreeMap::new();
        for (j, &k) in indices.iter().enumerate() {
            let s = &solvents[k];
            let amount = x[j] * base.mass() / (host * s.mass());
            if !(0.05..=5.).contains(&amount) {
                return Ok(());
            }
            total.extend(s, amount)?;
            name += &format!(" · {:.3}{}", amount, s.label());
            fit_parts.insert(s.label(), amount);
        }
        let predicted = el
            .iter()
            .map(|k| (*k, total.percent(k)))
            .collect::<BTreeMap<_, _>>();
        let deviation = el
            .iter()
            .map(|k| (predicted[*k] - obs[*k]).powi(2))
            .sum::<f64>()
            .sqrt();
        rows.push((deviation,json!({"formula":name,"coefficients":fit_parts,"predicted":predicted,"deviation_percent":deviation,"mass":total.mass()})));
        Ok(())
    };
    for i in 0..solvents.len() {
        fit(&[i])?;
        if obs.len() < 2 {
            continue;
        }
        for j in 0..i {
            fit(&[j, i])?;
            if obs.len() >= 3 {
                for k in 0..j {
                    fit(&[k, j, i])?
                }
            }
        }
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(
        json!({"host":base.label(),"measured_percent":obs,"fits":rows.into_iter().map(|(_,v)|v).collect::<Vec<_>>()}),
    )
}
