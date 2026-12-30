//! Incident probe, bound coherent neutron lengths and electron scattering.
//! The native least-squares kernel and structure factor evaluator share this
//! model. The electron table uses the five-term C4322 fit (see tools/electron.py).
use crate::{chemistry, crystal::*, io::shelx, scattering};
use anyhow::{Context, Result, bail, ensure};
use rustfft::num_complex::Complex64 as C;
use serde_json::{Value, json};
use std::{collections::BTreeMap, sync::LazyLock};

static ELECTRONS: LazyLock<BTreeMap<String, [f64; 10]>> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/electron.json")).unwrap());
#[derive(Copy, Clone, Eq, PartialEq, Debug, serde::Serialize)]
#[serde(rename_all = "lowercase")]
pub enum Probe {
    Xray,
    Neutron,
    Electron,
}
impl Probe {
    pub fn from_name(name: &str) -> Result<Self> {
        match name.trim().to_lowercase().as_str() {
            "x" | "xray" | "x-ray" | "xr" => Ok(Self::Xray),
            "neut" | "n" | "neutron" | "neutrons" => Ok(Self::Neutron),
            "ed" | "e" | "electron" | "electrons" => Ok(Self::Electron),
            _ => bail!("辐射类型可选 xray / neutron / electron"),
        }
    }
    pub fn cif(self) -> &'static str {
        match self {
            Self::Xray => "x-ray",
            Self::Neutron => "neutron",
            Self::Electron => "electron",
        }
    }
    pub fn units(self) -> &'static str {
        match self {
            Self::Xray => "e/Å³",
            Self::Neutron => "fm/Å³",
            Self::Electron => "Å⁻²",
        }
    }
    pub fn set(self, m: &mut Model) {
        m.cards.retain(|s| {
            shelx::key(s) != "NEUT" && !s.to_ascii_uppercase().starts_with("REM STUDIO-PROBE ")
        });
        m.metadata
            .insert("diffrn_radiation_probe".into(), self.cif().into());
        match self {
            Self::Neutron => m.cards.push("NEUT".into()),
            Self::Electron => m.cards.push("REM STUDIO-PROBE electron".into()),
            Self::Xray => {}
        }
    }
}
impl Model {
    pub fn probe(&self) -> Probe {
        if self.cards.iter().any(|s| {
            s.split_whitespace()
                .next()
                .is_some_and(|k| k.eq_ignore_ascii_case("NEUT"))
        }) {
            return Probe::Neutron;
        }
        if self
            .cards
            .iter()
            .any(|s| s.eq_ignore_ascii_case("REM STUDIO-PROBE electron"))
        {
            return Probe::Electron;
        }
        if let Some(p) = self
            .metadata
            .get("diffrn_radiation_probe")
            .and_then(|v| Probe::from_name(v).ok())
        {
            return p;
        }
        if self
            .metadata
            .get("diffrn_radiation_type")
            .is_some_and(|t| t.to_lowercase().contains("neutron"))
        {
            return Probe::Neutron;
        }
        Probe::Xray
    }
    pub fn nonstandard_sfac(&self) -> bool {
        self.extra.iter().any(|s| shelx::key(s) == "SFAC")
    }
}

#[derive(Clone, Copy)]
pub enum Factor {
    Xray([f64; 9], C),
    Electron([f64; 10]),
    Constant(C),
}
impl Factor {
    pub fn new(m: &Model, k: &str, key: Option<&str>) -> Result<Self> {
        let el = ELEMENTS.get(k).context("缺少元素数据")?;
        let probe = m.probe();
        let fpp = |b| {
            if crate::reflections::merge_mode(m) == 4 {
                0.
            } else {
                b
            }
        };
        if let Some(s) = custom(m, k, "SFAC") {
            let p = values(&s.split_whitespace().skip(2).collect::<Vec<_>>())?;
            ensure!(p.len() >= 9, "{k} 的 SFAC 应有 4 组 a、b 和常数 c");
            let f = [p[0], p[2], p[4], p[6], p[1], p[3], p[5], p[7], p[8]];
            let [a, b] = if key.is_some() || custom(m, k, "DISP").is_some() {
                dispersion(m, k, key)
            } else {
                [
                    p.get(9).copied().unwrap_or(0.),
                    p.get(10).copied().unwrap_or(0.),
                ]
            };
            return Ok(Self::Xray(f, C::new(a, fpp(b))));
        }
        Ok(match probe {
            Probe::Neutron => {
                let [a, b, _] = chemistry::neutron(k)
                    .with_context(|| format!("缺少 {k} 的相干中子散射长度"))?;
                Self::Constant(C::new(a, b))
            }
            Probe::Electron => Self::Electron(
                *ELECTRONS
                    .get(k)
                    .with_context(|| format!("缺少 {k} 的 C4322 电子散射因子"))?,
            ),
            Probe::Xray => {
                let f = if scattering::henke(m) {
                    scattering::henke_gaussian(k).or(el.f)
                } else {
                    el.f
                };
                let f = f.with_context(|| format!("缺少 {k} 的 IT92 散射因子"))?;
                let [a, b] = dispersion(m, k, key);
                Self::Xray(f, C::new(a, fpp(b)))
            }
        })
    }
    pub fn at(self, s2: f64) -> C {
        match self {
            Self::Constant(c) => c,
            Self::Xray(f, c) => c + scattering::f0(&f, s2),
            Self::Electron(f) => C::new(
                (0..5).map(|k| f[k] * (-f[k + 5] * s2).exp()).sum::<f64>(),
                0.,
            ),
        }
    }
}
fn dispersion(m: &Model, el: &str, key: Option<&str>) -> [f64; 2] {
    key.and_then(|s| {
        values(&s.split_whitespace().collect::<Vec<_>>())
            .ok()?
            .try_into()
            .ok()
    })
    .unwrap_or_else(|| scattering::dispersion(m, el))
}
fn custom<'a>(m: &'a Model, k: &str, card: &str) -> Option<&'a str> {
    let lines = if card == "SFAC" { &m.extra } else { &m.cards };
    lines
        .iter()
        .find(|line| is_card(line, k, card))
        .map(String::as_str)
}
fn is_card(line: &str, k: &str, card: &str) -> bool {
    let mut t = line.split_whitespace();
    t.next().is_some_and(|v| v.eq_ignore_ascii_case(card))
        && t.next().is_some_and(|e| e.eq_ignore_ascii_case(k))
}
/// Single atom cross-section in barns. Neutron thermal absorption assumes a
/// 1/v law away from resonances, referenced to 2200 m/s (1.7982 Å).
pub fn absorption(m: &Model, k: &str) -> Option<f64> {
    if let Some(mu) = custom(m, k, "DISP")
        .and_then(|s| s.split_whitespace().nth(4))
        .or_else(|| custom(m, k, "SFAC").and_then(|s| s.split_whitespace().nth(13)))
        .and_then(|v| number(v).ok())
    {
        return Some(mu);
    }
    match m.probe() {
        Probe::Xray => {
            let el = if k == "D" { "H" } else { k };
            Some(
                scattering::mass_attenuation(el, m.wavelength)? * ELEMENTS.get(el)?.mass
                    / 0.602214076,
            )
        }
        Probe::Neutron => Some(chemistry::neutron(k)?[2] * m.wavelength / 1.7982),
        Probe::Electron => None,
    }
}
pub fn describe(m: &Model, s2: f64) -> Result<Value> {
    let mut rows = vec![];
    for (e, n) in m.counts() {
        let v = Factor::new(m, &e, None)?.at(s2);
        rows.push(json!({"element":e,"n_cell":n,"real":v.re,"imag":v.im,"cross_section_barn":absorption(m,&e)}))
    }
    Ok(
        json!({"probe":m.probe(),"wavelength":m.wavelength,"s_squared":s2,"elements":rows,"mu_mm":scattering::attenuation(m)}),
    )
}
/// Generate explicit SHELXL DISP or full SFAC records while keeping the
/// order of existing SFAC indices. Old user coefficients survive unless forced.
pub fn generate(m: &mut Model, args: &[&str]) -> Result<Vec<String>> {
    let force = args.contains(&"-force");
    let neut = args.contains(&"-n") || m.probe() == Probe::Neutron;
    let full = args.contains(&"-f") || neut;
    if neut && m.probe() != Probe::Neutron {
        ensure!(
            force || !m.nonstandard_sfac(),
            "已有自定义 SFAC，使用 gendisp -n -force 替换为中子散射参数"
        );
        Probe::Neutron.set(m)
    }
    ensure!(
        m.probe() != Probe::Electron,
        "电子散射使用 C4322 五项系数，请使用 probe 查看"
    );
    let counts = m.counts();
    for e in counts.keys() {
        if !m.sfac.contains(e) {
            m.sfac.push(e.clone());
            m.unit.push(counts[e]);
        }
    }
    let mut result = vec![];
    for k in &m.sfac {
        if !force && (custom(m, k, "SFAC").is_some() || !full && custom(m, k, "DISP").is_some()) {
            continue;
        }
        if force || full {
            m.extra.retain(|l| !is_card(l, k, "SFAC"));
        }
        let saved = (!force && !neut && custom(m, k, "DISP").is_some())
            .then(|| scattering::dispersion(m, k));
        m.cards.retain(|l| !is_card(l, k, "DISP"));
        let el = ELEMENTS.get(k).context("未知的散射元素")?;
        let mu = absorption(m, k).with_context(|| format!("缺少 {k} 的吸收系数"))?;
        let [fp, fpp] = if neut {
            [0., chemistry::neutron(k).context("无中子散射参数")?[1]]
        } else {
            saved.unwrap_or_else(|| scattering::dispersion(m, k))
        };
        let tail = format!("{fp:.7} {fpp:.7} {mu:.5}");
        if full {
            let f = if neut {
                let mut f = [0.; 9];
                f[8] = chemistry::neutron(k).unwrap()[0];
                f
            } else {
                el.f.context("无 IT92 散射参数")?
            };
            let values = [0, 4, 1, 5, 2, 6, 3, 7, 8]
                .map(|i| f[i].to_string())
                .join(" ");
            let card = format!("SFAC {k} {values} {tail} {} {}", el.cov, el.mass);
            m.extra.push(card.clone());
            result.push(card)
        } else {
            let card = format!("DISP {k} {tail}");
            m.cards.push(card.clone());
            result.push(card)
        }
    }
    Ok(result)
}
