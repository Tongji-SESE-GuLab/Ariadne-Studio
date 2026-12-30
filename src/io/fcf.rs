//! SHELX LIST 3 / 4 / 6 exchange, including conversion from an attached FCF.
//! A scale below multiplies Fo² and σ(Fo²). Fc stays on the model scale.
use crate::{
    crystal::*,
    edit::{Answer, State, analyze},
    reflections::{self, Reflection},
    scattering::{self, Scatter},
    weighting::{SIGMA, Scheme},
};
use anyhow::{Context, Result, bail, ensure};
use rustfft::num_complex::Complex64 as C;
use serde_json::{Value, json};
use std::fmt::Write;

type Term = (Reflection, C);

pub fn command(kind: &str, words: &[&str]) -> Result<Answer> {
    let mut files = vec![];
    let mut p = json!({"format":kind,"name":""});
    for word in words {
        let q = word.to_ascii_lowercase();
        if q == "-c" && kind == "fcfcreate" {
            p["convert"] = json!(true)
        } else if kind == "fcfcreate" && matches!(q.as_str(), "-henke" | "-cl") {
            p["dispersion"] = json!(&q[1..])
        } else if kind == "fcfcreate" && matches!(q.as_str(), "-shelx" | "-variance") {
            p["merge_method"] = json!(&q[1..])
        } else if let Some(scale) = q.strip_prefix("-scale=") {
            if kind == "fcfcreate" {
                ensure!(
                    matches!(scale, "external" | "none" | "sigma" | "shelx" | "auto"),
                    "FCF 标度请用 external、sigma、shelx、auto 或 none"
                );
                p["scale"] = json!(scale);
            } else {
                p["multiplier"] = json!(number(scale)?)
            }
        } else if word.starts_with('-') {
            bail!("未知的输出选项 {word}")
        } else {
            files.push(*word)
        }
    }
    if kind == "fcfcreate" {
        if let Some(list) = files.first().and_then(|n| n.parse::<u8>().ok()) {
            ensure!(matches!(list, 3 | 4 | 6), "FCF 支持 LIST 3、4 或 6");
            files.remove(0);
            p["list"] = json!(list);
            if p["dispersion"].is_null() {
                p["dispersion"] = json!("henke")
            }
            if p["merge_method"].is_null() {
                p["merge_method"] = json!("shelx")
            }
            if p["scale"].is_null() {
                p["scale"] = json!(if p["convert"] == true {
                    "none"
                } else {
                    "external"
                })
            }
        }
        ensure!(
            files.len() <= 1,
            "fcfcreate [3/4/6] [文件.fcf] [-scale=模式] [-c]"
        );
        if let Some(f) = files.first() {
            p["name"] = json!(f)
        }
    } else {
        ensure!(
            matches!(files.len(), 0 | 1 | 3),
            "hklcreate [文件.hkl [波长 d_min]]"
        );
        if let Some(f) = files.first() {
            let path = if f.to_ascii_lowercase().ends_with(".hkl") {
                f.to_string()
            } else {
                format!("{f}.hkl")
            };
            p["name"] = json!(path);
        }
        if files.len() == 3 {
            p["format"] = json!("simulated-hkl");
            p["wavelength"] = json!(number(files[1])?);
            p["d_min"] = json!(number(files[2])?);
        } else {
            ensure!(
                p["multiplier"].is_null(),
                "计算模拟 HKL 时可指定 -scale=倍数"
            )
        }
    }
    Ok(Answer::event("export", p))
}

fn scale(m: &Model, terms: &[Term], mode: &str, default: f64, w: Scheme) -> Result<f64> {
    let ext = m.fvar.first().copied().unwrap_or(1.).powi(2).recip();
    let k = match mode {
        "none" => 1.,
        "external" => ext,
        "auto" => default,
        "sigma" | "shelx" => {
            let (mut xx, mut xy) = (0., 0.);
            for &(r, fc) in terms {
                let y = fc.norm_sqr();
                let wt = if mode == "sigma" {
                    SIGMA.weight(&m.cell, &r, y)
                } else {
                    let mut scaled = r;
                    scaled.i *= ext;
                    scaled.sig *= ext;
                    w.weight(&m.cell, &scaled, y)
                };
                xx += wt * y * y;
                xy += wt * y * r.i;
            }
            xx / xy
        }
        _ => bail!("未知的强度标度 {mode}"),
    };
    ensure!(
        k.is_finite() && k > 0.,
        "无法获得有效的正比例因子，请检查 FVAR 和观测强度"
    );
    Ok(k)
}

pub fn export(s: &State, p: &Value) -> Result<String> {
    let list = p["list"].as_u64().unwrap_or(6);
    ensure!(matches!(list, 3 | 4 | 6), "FCF 支持 LIST 3、4 或 6");
    let mut m = s.model.clone();
    if let Some(key) = p["merge_method"].as_str() {
        m.metadata
            .insert("studio.merge_method".into(), key.to_owned());
    }
    if m.tsc.is_none()
        && m.probe() == crate::radiation::Probe::Xray
        && let Some(key) = p["dispersion"].as_str()
    {
        m.metadata
            .insert("studio.dispersion".into(), key.to_owned());
    }
    let m = &m;
    let calc;
    let values;
    let (terms, default, source) = if p["convert"] == true {
        let d = s.fcf.as_deref().context("需要先附加一份 FCF")?;
        values = d
            .rows
            .iter()
            .filter(|r| r.sig > 0. && !r.excluded)
            .map(|r| -> Result<_> {
                let amplitude = r.fc.context("FCF 缺少 Fc")?;
                let phase = if list == 4 {
                    0.
                } else {
                    r.phase
                        .context("此转换需要含相位的 LIST 3 或 6")?
                        .to_radians()
                };
                Ok((*r, C::from_polar(amplitude, phase)))
            })
            .collect::<Result<Vec<_>>>()?;
        (&values[..], 1., "Converted from the attached FCF")
    } else {
        calc = scattering::evaluate(m, s.data()?, true, s.fab.as_deref().map(String::as_str))?;
        let rows = calc.exchange_terms(list);
        (rows, calc.scale.recip(), calc.treatment.as_str())
    };
    ensure!(!terms.is_empty(), "没有可导出的结构因子");
    let w = Scheme::active(m)?;
    let k = scale(m, terms, p["scale"].as_str().unwrap_or("auto"), default, w)?;
    let source = if p["convert"] == true {
        source.to_string()
    } else {
        let merger = if reflections::shelx_merge(m, p)? {
            "SHELX"
        } else {
            "inverse variance"
        };
        let anomalous = if m.probe() != crate::radiation::Probe::Xray {
            "not applicable"
        } else if scattering::henke(m) {
            "Henke"
        } else {
            "Cromer-Liberman"
        };
        format!("{source}\n# Merge scheme: {merger}. Default dispersion: {anomalous}.")
    };
    Ok(write(m, terms, list, k, &source, w))
}
pub fn list6(m: &Model, f: &scattering::Factors) -> String {
    write(m, f.exchange_terms(6), 6, 1. / f.scale, &f.treatment, SIGMA)
}
fn write(m: &Model, terms: &[Term], list: u64, k: f64, source: &str, w: Scheme) -> String {
    let mut s = format!(
        "data_ariadne\n_shelx_refln_list_code {list}\n# {source}\n# Observed intensity multiplier {k:.14e}\n"
    );
    for (key, v) in [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ]
    .iter()
    .zip(m.cell.params)
    {
        writeln!(s, "_cell_{key} {v}").unwrap()
    }
    if list == 4 {
        let high = terms
            .iter()
            .map(|(r, _)| m.cell.d(r.h))
            .fold(f64::INFINITY, f64::min);
        writeln!(
            s,
            "_reflns_d_resolution_high {high:.7}\n_shelx_F_squared_multiplier 1.0"
        )
        .unwrap();
        if let Some(z) = analyze::composition(m)["F000_dispersion"].as_f64() {
            writeln!(s, "_exptl_crystal_F_000 {z:.6}").unwrap()
        }
    }
    s += "loop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n";
    for (i, o) in m.ops.iter().enumerate() {
        writeln!(s, "{} '{}'", i + 1, o.xyz()).unwrap()
    }
    s += "loop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n";
    s += match list {
        3 => "_refln_F_meas\n_refln_F_sigma\n_refln_A_calc\n_refln_B_calc\n",
        4 => {
            "_refln_F_squared_calc\n_refln_F_squared_meas\n_refln_F_squared_sigma\n_refln_F_squared_weight\n_refln_observed_status\n"
        }
        _ => "_refln_F_squared_meas\n_refln_F_squared_sigma\n_refln_F_calc\n_refln_phase_calc\n",
    };
    let weight = |(r, f): &Term| {
        let mut r = *r;
        r.i *= k;
        r.sig *= k;
        w.weight(&m.cell, &r, f.norm_sqr())
    };
    let norm = if list == 4 {
        10. * terms.len() as f64 / terms.iter().map(weight).sum::<f64>()
    } else {
        1.
    };
    let centric = m.ops.iter().any(|op| {
        (op.r + M::identity()).norm() < 1e-8 && op.t.iter().all(|v| (v - v.round()).abs() < 1e-8)
    });
    for t @ (r, fc) in terms {
        let [a, b, c] = r.h;
        let obs = r.i * k;
        let sig = r.sig * k;
        match list {
            3 => {
                let fo = obs.max(0.).sqrt();
                let su = sig / (fo + (obs.max(0.) + sig).sqrt());
                let (re, im) = if centric {
                    (fc.norm().copysign(fc.re), 0.)
                } else {
                    (fc.re, fc.im)
                };
                writeln!(s, "{a} {b} {c} {fo:.10} {su:.10} {re:.10} {im:.10}")
            }
            4 => writeln!(
                s,
                "{a} {b} {c} {:.9} {obs:.9} {sig:.9} {:.9e} o",
                fc.norm_sqr(),
                weight(t) * norm
            ),
            _ => writeln!(
                s,
                "{a} {b} {c} {obs:.9} {sig:.9} {:.9} {:.9}",
                fc.norm(),
                fc.arg().to_degrees()
            ),
        }
        .unwrap();
    }
    s
}

/// The three-argument form creates calculated intensities, with no random
/// displacement. A fixed uncertainty model makes repeat calculations identical.
pub fn simulated(m: &Model, p: &Value) -> Result<String> {
    let wavelength = p["wavelength"].as_f64().unwrap_or(m.wavelength);
    let d = p["d_min"].as_f64().context("需要模拟反射的最高分辨率")?;
    let mult = p["multiplier"].as_f64().unwrap_or(1.);
    ensure!(
        wavelength > 0. && wavelength < 100. && d > 0. && mult > 0.,
        "波长、分辨率和强度倍数必须为正"
    );
    let mut source = m.clone();
    if (wavelength - source.wavelength).abs() > 1e-8 {
        ensure!(
            source.tsc.is_none()
                && !source.nonstandard_sfac()
                && !source.cards.iter().any(|l| super::shelx::key(l) == "DISP")
                && !source
                    .metadata
                    .keys()
                    .any(|k| k.starts_with("dispersion.atom.")),
            "更改波长前请更新自定义散射因子"
        );
        source.wavelength = wavelength;
    }
    let sc = Scatter::new(&source)?;
    let sphere = reflections::sphere(&source, d.max(wavelength * 0.5), false, 4_000_000)?;
    ensure!(!sphere.is_empty(), "当前分辨率内没有反射");
    let mut rows = vec![];
    for h in sphere {
        if let Some(t) = &source.tsc {
            t.check(&source, h)?
        }
        let intensity = mult * sc.fc(h).norm_sqr();
        ensure!(intensity.is_finite(), "反射 {h:?} 的计算强度无效");
        rows.push(Reflection::new(h, intensity, 0.01 + 0.02 * intensity))
    }
    let mut hkl = reflections::to_hkl(&rows)?;
    writeln!(
        hkl,
        "! Ariadne Studio simulated |Fc|^2  lambda={wavelength} A  dmin={} A  multiplier={mult}\n! sigma=0.01+0.02 I  unique indices without systematic absences",
        d.max(wavelength * 0.5)
    )?;
    Ok(hkl)
}
