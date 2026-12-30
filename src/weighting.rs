//! SHELXL-style variance model and resolution diagnostics.
//! A proposed weight is kept outside the active instruction list.
use crate::{
    crystal::*,
    io::shelx,
    reflections::{Data, Reflection},
    scattering,
};
use anyhow::{Context, Result, ensure};
use nalgebra::{DMatrix, DVector};
use serde_json::{Value, json};

#[derive(Clone, Copy, Debug, PartialEq, serde::Serialize)]
#[serde(transparent)]
pub struct Scheme(pub [f64; 6]);
pub const SIGMA: Scheme = Scheme([0., 0., 0., 0., 0., 1. / 3.]);
impl Scheme {
    pub fn from_slice(a: &[f64]) -> Result<Self> {
        ensure!(
            !a.is_empty() && a.len() <= 6 && a.iter().all(|x| x.is_finite()),
            "WGHT 接受 1 至 6 个有限数值"
        );
        let mut q = SIGMA;
        q.0[..a.len()].copy_from_slice(a);
        ensure!(
            (0.0..=1.).contains(&q.0[5]),
            "WGHT 中的 Fo² 比例应在 0 到 1 之间"
        );
        Ok(q)
    }
    pub fn parse(card: &str) -> Result<Self> {
        let words = card.split_whitespace().skip(1).collect::<Vec<_>>();
        if words.is_empty() {
            return Ok(Scheme([0.1, 0., 0., 0., 0., 1. / 3.]));
        }
        Self::from_slice(&values(&words)?)
    }
    pub fn active(m: &Model) -> Result<Self> {
        m.cards
            .iter()
            .rev()
            .find(|v| shelx::key(v) == "WGHT")
            .map(|v| Self::parse(v))
            .unwrap_or(Ok(SIGMA))
    }
    pub fn card(self) -> String {
        let n = if self.0[2..] == SIGMA.0[2..] { 2 } else { 6 };
        format!(
            "WGHT {}",
            self.0[..n]
                .iter()
                .map(|x| x.to_string())
                .collect::<Vec<_>>()
                .join(" ")
        )
    }
    pub fn weight(self, cell: &Cell, r: &Reflection, ic: f64) -> f64 {
        let [a, b, c, d, e, f] = self.0;
        if self.0[2..] == SIGMA.0[2..] {
            return scattering::weight(r, ic, [a, b]);
        }
        let p = f * r.i.max(0.) + (1. - f) * ic;
        let stl = if c != 0. || e != 0. {
            cell.reciprocal(r.h).norm() * 0.5
        } else {
            0.
        };
        let q = if c < 0. {
            -(c * stl * stl).exp_m1()
        } else {
            (c * stl * stl).clamp(0., 90.).exp()
        };
        q / (r.sig * r.sig + (a * p).powi(2) + b * p + d + e * stl).max(1e-20)
    }
}
pub fn proposed(m: &Model) -> Option<&str> {
    m.extra
        .iter()
        .find(|v| shelx::key(v) == "WGHT")
        .map(String::as_str)
}
pub fn store(m: &mut Model, w: Option<Scheme>) {
    m.extra.retain(|v| shelx::key(v) != "WGHT");
    if let Some(w) = w {
        m.extra.push(w.card())
    }
}
pub fn use_scheme(m: &mut Model, w: Scheme) {
    m.cards.retain(|l| shelx::key(l) != "WGHT");
    m.cards.push(w.card());
}
/// Fit residual variance r² ≈ σ² + b P + a² P² on equal-population
/// intensity bins. Update nonnegative coefficients by weighted least squares
/// with the variance predicted in the previous cycle. This estimates a trend,
/// not a change to the input uncertainties.
pub fn estimate(data: impl Iterator<Item = (Reflection, f64)>, rank: usize) -> Option<Scheme> {
    let mut rows = data
        .filter_map(|(r, y)| {
            let p = (r.i.max(0.) + 2. * y) / 3.;
            (r.sig > 0. && p > 0. && y.is_finite()).then_some((p, r.sig * r.sig, (r.i - y).powi(2)))
        })
        .collect::<Vec<_>>();
    let n = rows.len();
    if n < rank + 50 {
        return None;
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let correction = n as f64 / (n - rank) as f64;
    let bins = rows
        .chunks((n / 24).max(20))
        .filter(|g| g.len() >= 12)
        .map(|g| {
            let mut out = [0.; 4];
            for &(p, s, e) in g {
                out[0] += p * p;
                out[1] += p;
                out[2] += s;
                out[3] += e * correction;
            }
            out.map(|v| v / g.len() as f64)
        })
        .collect::<Vec<_>>();
    let mut x = 0.0025;
    let mut y = 0.5;
    for _ in 0..12 {
        let mut mat = [0.; 5];
        for &[q, p, s, r] in &bins {
            let w = (s + x * q + y * p).max(1e-20).powi(-2);
            for (k, v) in [q * q, p * q, p * p, (r - s) * q, (r - s) * p]
                .iter()
                .enumerate()
            {
                mat[k] += v * w;
            }
        }
        let [a, b, c, d, e] = mat;
        let det = a * c - b * b;
        if det < 1e-12 * a * c || a <= 0. || c <= 0. {
            return None;
        }
        let mut params = vec![(0., (e / c).max(0.)), ((d / a).max(0.), 0.)];
        let free = ((d * c - b * e) / det, (a * e - b * d) / det);
        if free.0 >= 0. && free.1 >= 0. {
            params.push(free)
        }
        let score =
            |(x, y): (f64, f64)| a * x * x + 2. * b * x * y + c * y * y - 2. * (x * d + y * e);
        (x, y) = params
            .into_iter()
            .min_by(|&i, &j| score(i).total_cmp(&score(j)))?;
    }
    Scheme::from_slice(&[x.sqrt(), y]).ok()
}

pub fn resolution_ratio(m: &Model, data: &Data, bins: usize) -> Result<Value> {
    ratio(m, data, bins, None)
}
fn ratio(m: &Model, data: &Data, bins: usize, fab: Option<&str>) -> Result<Value> {
    ensure!((2..=250).contains(&bins), "分箱个数应在 2 到 250 之间");
    let mut rows = data
        .rows
        .iter()
        .filter(|r| !r.excluded)
        .filter_map(|r| Some((0.5 / m.cell.d(r.h), r.i.max(0.).sqrt(), r.fc?)))
        .collect::<Vec<_>>();
    let source = if rows.is_empty() {
        let f = scattering::evaluate(m, data, true, fab)?;
        rows = f
            .rows
            .iter()
            .map(|(r, v)| {
                (
                    0.5 / m.cell.d(r.h),
                    r.i.max(0.).sqrt(),
                    f.scale.sqrt() * v.norm(),
                )
            })
            .collect();
        "model"
    } else {
        "fcf"
    };
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let lo = rows.first().context("缺少有效反射")?.0;
    let hi = rows.last().unwrap().0;
    ensure!(hi > lo, "分辨率范围不足");
    let step = (hi - lo) / bins as f64;
    let mut points = vec![];
    for k in 0..(2 * bins - 1) {
        let x = lo + 0.5 * step * k as f64;
        let from = rows.partition_point(|v| v.0 < x);
        let to = if k == 2 * bins - 2 {
            rows.len()
        } else {
            rows.partition_point(|v| v.0 < x + step)
        };
        let mut sum = [0.; 3];
        for &(s, a, b) in &rows[from..to] {
            sum[0] += s;
            sum[1] += a;
            sum[2] += b;
        }
        if to == from || sum[2] <= 0. {
            continue;
        }
        points.push((sum[0] / (to - from) as f64, sum[1] / sum[2], to - from));
    }
    let n = points.len();
    ensure!(n >= 2, "缺少足够分箱");
    let degree = (n - 1).min(3);
    let design = DMatrix::from_fn(n, degree + 1, |i, k| points[i].0.powi(k as i32));
    let obs = DVector::from_fn(n, |i, _| points[i].1);
    let coef = design
        .clone()
        .svd(true, true)
        .solve(&obs, 1e-11)
        .map_err(anyhow::Error::msg)?;
    let fit = design * &coef;
    let rms = (&obs - &fit).norm() / (n as f64).sqrt();
    let data = points
        .iter()
        .enumerate()
        .map(|(i, (s, r, n))| json!({"stol":s,"ratio":r,"fit":fit[i],"count":n}))
        .collect::<Vec<_>>();
    Ok(json!({"source":source,"coefficients":coef.as_slice(),"rms":rms,"ratios":data}))
}

pub fn command(s: &mut crate::edit::State, cmd: &str, t: &[&str]) -> Result<crate::edit::Answer> {
    use crate::edit::Answer;
    match cmd {
        "graphsr" => {
            let mut bins = 11;
            for &v in t {
                if let Some(b) = v.strip_prefix("-b=") {
                    bins = b.parse::<usize>()? / 2
                } else if let Ok(n) = v.parse::<usize>() {
                    bins = n
                } else {
                    ensure!(!v.starts_with('-'), "graphsr -b=22")
                }
            }
            let r = ratio(
                &s.model,
                s.fcf.as_deref().unwrap_or(s.data()?),
                bins,
                s.fab.as_deref().map(String::as_str),
            )?;
            Ok(Answer::data("分辨率与 ΣFo / ΣFc", r))
        }
        "asr" => {
            ensure!(t.is_empty(), "asr 使用当前结构");
            let m = &s.model;
            ensure!(!m.centrosymmetric(), "中心对称空间群无法区分反演畴");
            ensure!(
                m.hklf
                    .split_whitespace()
                    .nth(1)
                    .is_none_or(|w| !matches!(w, "5" | "6"))
                    && s.data.as_ref().is_none_or(|v| v.format != 5),
                "重叠反射模型已经定义畴"
            );
            let m = &mut s.model;
            let exists = |key: &str| m.cards.iter().any(|l| shelx::key(l) == key);
            let law = !exists("TWIN");
            let fraction = !exists("BASF");
            let mut text = vec![];
            if law {
                m.cards.push("TWIN".into());
                text.push("TWIN")
            }
            if fraction {
                m.cards.push("BASF 0.2".into());
                text.push("BASF 0.2")
            }
            if m.cards
                .iter()
                .any(|l| shelx::key(l) == "MERG" && l.split_whitespace().nth(1) == Some("4"))
            {
                text.push("MERG 4 会合并 Friedel 对，请检查原始反射")
            }
            Ok(Answer {
                edit: law || fraction,
                ..Answer::say(if text.is_empty() {
                    "已有 TWIN 与 BASF".into()
                } else {
                    text.join(" · ")
                })
            })
        }
        "suggestwght" => {
            ensure!(t.is_empty(), "建议权重来自当前模型的逐反射偏差");
            let data = s.data()?;
            let m = &s.model;
            let f = scattering::evaluate(m, data, true, s.fab.as_deref().map(String::as_str))?;
            let guess = estimate(
                f.rows.into_iter().map(|(r, c)| (r, f.scale * c.norm_sqr())),
                m.metrics.parameters.unwrap_or(1),
            )
            .context("反射数量或强度范围不足以估计权重")?;
            let detail = json!({"current":Scheme::active(m)?.card(),"proposed":guess.card(),"method":"binned residual variance"});
            store(&mut s.model, Some(guess));
            Ok(Answer::data("按强度分箱估计权重参数", detail).remember())
        }
        _ => {
            let w = if !t.is_empty() {
                Scheme::from_slice(&values(t)?)?
            } else if cmd == "updatewght" {
                Scheme::parse(proposed(&s.model).context("没有建议权重，可先输入 suggestwght")?)?
            } else {
                Scheme::parse("WGHT")?
            };
            use_scheme(&mut s.model, w);
            if cmd == "updatewght" {
                store(&mut s.model, None)
            }
            Ok(Answer::mutation(format!("已设置 {}", w.card())))
        }
    }
}

/// Use the same intensities (with twin terms and scale) and the exact row order
/// supplied to the installed Pro engine.
pub fn pro_estimate(obs: &Value, fit: &Value) -> Option<Scheme> {
    let i = obs["intensity"].as_array()?;
    let sigma = obs["sigma"].as_array()?;
    let predicted = fit["calculated"].as_array()?;
    if i.len() != sigma.len() || i.len() != predicted.len() {
        return None;
    }
    let metrics = &fit["metrics"];
    let rank = metrics["jacobian_rank"]
        .as_u64()
        .or_else(|| metrics["n_parameters"].as_u64())
        .unwrap_or(1) as usize;
    let rows = (0..i.len()).filter_map(|k| {
        Some((
            Reflection::new([0, 0, 0], i[k].as_f64()?, sigma[k].as_f64()?),
            predicted[k].as_f64()?,
        ))
    });
    estimate(rows, rank)
}
