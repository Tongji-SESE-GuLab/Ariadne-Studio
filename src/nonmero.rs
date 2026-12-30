//! Search for a second orientation on a set of singly indexed intensities.
//! Each observed row belongs to the first domain. For a twofold candidate,
//! the mate only contributes if it falls inside the reciprocal-space tolerance.
use crate::{
    crystal::*,
    io,
    lattice::rows,
    reflections::{self, Data, Reflection},
    scattering::{self, Scatter},
    weighting::Scheme,
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::{HashMap, HashSet},
    sync::atomic::{AtomicBool, Ordering},
};

#[derive(Clone, Copy)]
struct Axis {
    h: H,
    reciprocal: bool,
    mat: M,
}
fn gcd(a: i32, b: i32) -> i32 {
    if b == 0 { a.abs() } else { gcd(b, a % b) }
}
fn axes(m: &Model, n: i32) -> Vec<Axis> {
    let mut seen = HashSet::new();
    let mut out = vec![];
    let b = m.cell.inv.transpose();
    let key = |t: M| std::array::from_fn::<i64, 9, _>(|i| (t[i] * 1e8).round() as i64);
    for g in &m.ops {
        seen.insert(key(g.r.transpose()));
    }
    let mut hkl = vec![];
    for h in -n..=n {
        for k in -n..=n {
            for l in 0..=n {
                if l == 0 && (k < 0 || k == 0 && h <= 0) || gcd(gcd(h, k), l) != 1 {
                    continue;
                }
                hkl.push([h, k, l])
            }
        }
    }
    hkl.sort_by_key(|v| v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
    for h in hkl {
        for reciprocal in [false, true] {
            let z = ((if reciprocal { b } else { m.cell.a }) * v(h)).normalize();
            let rot = 2. * z * z.transpose() - M::identity();
            let mat = m.cell.a.transpose() * rot * b;
            if !seen.insert(key(mat)) {
                continue;
            }
            for g in &m.ops {
                seen.insert(key(g.r.transpose() * mat));
            }
            out.push(Axis { h, reciprocal, mat })
        }
    }
    out
}
#[derive(Clone, Copy)]
struct Overlap {
    b: M,
    epsilon2: f64,
    fraction2: f64,
}
impl Overlap {
    fn new(cell: &Cell, opt: &Value) -> Result<Self> {
        let eps = opt["tolerance"].as_f64().unwrap_or(0.005);
        let frac = opt["index_tolerance"].as_f64().unwrap_or(0.25);
        ensure!(
            (0.000001..=0.06).contains(&eps) && (0.000001..=0.5).contains(&frac),
            "请检查倒易距离与指数容差"
        );
        Ok(Self {
            b: cell.inv.transpose(),
            epsilon2: eps * eps,
            fraction2: frac * frac,
        })
    }
    #[inline(always)]
    fn mate(&self, op: &M, h: H) -> Option<(H, f64)> {
        let h = *op * v(h);
        let x = h.map(f64::round);
        let dif = h - x;
        if dif.norm_squared() > self.fraction2 {
            return None;
        }
        let ds = (self.b * dif).norm_squared();
        if ds > self.epsilon2 || x.amax() >= 1e6 || x == V::zeros() {
            return None;
        }
        Some((x.map(|v| v as i32).into(), ds))
    }
}
#[derive(Default, Clone, Copy)]
struct Sums {
    n: usize,
    overlap: usize,
    d2: f64,
    aa: f64,
    ab: f64,
    bb: f64,
    ag: f64,
    bg: f64,
    gg: f64,
}
impl Sums {
    fn add(&mut self, x: f64, y: f64, g: f64, w: f64, ds: Option<f64>) {
        self.n += 1;
        if let Some(d) = ds {
            self.overlap += 1;
            self.d2 += d
        }
        self.aa += x * x * w;
        self.ab += x * y * w;
        self.bb += y * y * w;
        self.ag += x * g * w;
        self.bg += y * g * w;
        self.gg += g * g * w;
    }
    fn solve(self) -> Option<(f64, f64, f64)> {
        let det = self.aa * self.bb - self.ab.powi(2);
        if det <= 1e-9 * self.aa * self.bb || self.gg <= 0. {
            return None;
        }
        let a = (self.bb * self.ag - self.ab * self.bg) / det;
        let b = (self.aa * self.bg - self.ab * self.ag) / det;
        if a <= 0. || b <= 0. {
            return None;
        }
        let var =
            (self.bb * b * b + 2. * self.ab * a * b + self.aa * a * a) / det / (a + b).powi(4);
        Some((a, b, var.max(0.).sqrt()))
    }
    fn wr(self, a: f64, b: f64) -> f64 {
        let chi = self.gg + a * a * self.aa + 2. * a * b * self.ab + b * b * self.bb
            - 2. * a * self.ag
            - 2. * b * self.bg;
        (chi.max(0.) / self.gg.max(1e-12)).sqrt()
    }
}
struct Obs {
    r: Reflection,
    x: f64,
    w: f64,
    test: bool,
}
fn test(h: H) -> bool {
    // Split by symmetry orbit, so multiple measurements and Friedel mates
    // stay on the same side of the comparison.
    let t = h.map(|a| a as i64);
    (t[0] * t[0] + 3 * t[1] * t[1] + 7 * t[2] * t[2] + t[0] * t[2] + 2 * t[0] + t[1] + 5 * t[2])
        .rem_euclid(101)
        < 20
}

pub fn search(m: &Model, d: &Data, opt: &Value, cancel: &AtomicBool) -> Result<Value> {
    ensure!(d.format == 4, "TestR 需要单一取向指标的 HKLF 4 观测");
    let limit = opt["max_index"].as_i64().unwrap_or(8);
    ensure!((1..=16).contains(&limit), "方向指标上限应为 1 至 16");
    let overlap = Overlap::new(&m.cell, opt)?;
    let sc = Scatter::new(m)?;
    let w = Scheme::active(m)?;
    let stats = scattering::eval(m, d, true)?;
    let sigma_only = opt["sigma_only"] == true;
    // Calibrate the starting scale and weights without using withheld I.
    let training = stats
        .rows
        .iter()
        .filter(|(r, _)| !test(reflections::canonical(&m.ops, r.h, true)))
        .collect::<Vec<_>>();
    let mut scale = 1.;
    for step in 0..8 {
        let mut num = 0.;
        let mut den = 0.;
        for (r, f) in &training {
            let x = f.norm_sqr();
            let wt = if step == 0 || sigma_only {
                1. / r.sig.powi(2)
            } else {
                w.weight(&m.cell, r, x * scale)
            };
            num += x * r.i * wt;
            den += x * x * wt
        }
        ensure!(den > 0. && num > 0., "无法从拟合组确定强度比例");
        scale = num / den
    }
    let mut train = Sums::default();
    let mut held = Sums::default();
    let mut cache = HashMap::new();
    let mut obs = vec![];
    let mut deviations = vec![];
    for (r, f) in &stats.rows {
        let x = f.norm_sqr();
        cache.insert(r.h, x);
        let wt = if sigma_only {
            1. / r.sig.powi(2)
        } else {
            w.weight(&m.cell, r, x * scale)
        };
        let withheld = test(reflections::canonical(&m.ops, r.h, true));
        let subset = if withheld { &mut held } else { &mut train };
        subset.add(x, 0., r.i, wt, None);
        obs.push(Obs {
            r: *r,
            x,
            w: wt,
            test: withheld,
        });
        deviations.push((wt.sqrt() * (r.i - x * stats.scale), obs.len() - 1));
    }
    ensure!(
        train.n >= 25 && held.n >= 5 && train.ag > 0. && held.gg > 0.,
        "有效训练观测不足 25 条或检验集不足 5 条"
    );
    let base = train.ag / train.aa;
    let original = train.wr(base, 0.);
    let control = held.wr(base, 0.);
    deviations.sort_by(|a, b| b.0.abs().total_cmp(&a.0.abs()));
    let outliers=deviations.iter().take(50).map(|&(z,i)|{
        let q=&obs[i];json!({"hkl":q.r.h,"i":q.r.i,"sigma":q.r.sig,"ic":q.x*stats.scale,"z":z,"holdout":q.test})
    }).collect::<Vec<_>>();
    let axes = axes(m, limit as i32);
    ensure!(
        axes.len().saturating_mul(obs.len()) <= 1_500_000_000,
        "请缩小 -n 方向指标范围"
    );
    let mut hits = vec![];
    let mut factor = |h: H| -> Result<f64> {
        if let Some(f) = cache.get(&h) {
            return Ok(*f);
        }
        if let Some(t) = &m.tsc {
            t.check(m, h)?
        }
        let key = reflections::canonical(&m.ops, h, false);
        let f = *cache.entry(key).or_insert_with(|| sc.fc(key).norm_sqr());
        if cache.len() < 2_000_000 {
            cache.insert(h, f);
        }
        Ok(f)
    };
    let min_count = opt["min_overlaps"].as_u64().unwrap_or(30) as usize;
    let mut tried = 0;
    for axis in &axes {
        ensure!(!cancel.load(Ordering::Relaxed), "计算已取消");
        let mut a = train;
        for obs in obs.iter().filter(|r| !r.test) {
            let Some((mate, ds)) = overlap.mate(&axis.mat, obs.r.h) else {
                continue;
            };
            let y = factor(mate)?;
            a.overlap += 1;
            a.d2 += ds;
            a.ab += obs.w * obs.x * y;
            a.bb += obs.w * y * y;
            a.bg += obs.w * y * obs.r.i;
        }
        if a.overlap < min_count.max(4) {
            continue;
        }
        let Some((first, second, su)) = a.solve() else {
            continue;
        };
        tried += 1;
        let alpha = second / (first + second);
        if !(0.005..=0.995).contains(&alpha) {
            continue;
        }
        let fit = a.wr(first, second);
        if fit >= original || !fit.is_finite() {
            continue;
        }
        hits.push((original - fit, axis, a, first, second, su));
    }
    hits.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut laws = vec![];
    for (delta, axis, a, first, second, su) in hits.into_iter().take(50) {
        let mut check = Sums::default();
        for obs in obs.iter().filter(|r| r.test) {
            let pair = overlap.mate(&axis.mat, obs.r.h);
            let mate = pair.map_or(Ok(0.), |(h, _)| factor(h))?;
            check.add(obs.x, mate, obs.r.i, obs.w, pair.map(|q| q.1))
        }
        let approx = check.wr(first, second);
        let f = second / (first + second);
        let n = a.overlap + check.overlap;
        laws.push(json!({"direction":axis.h,"frame":if axis.reciprocal{"reciprocal"}else{"direct"},"matrix":rows(axis.mat),
            "overlaps":n,"overlap_fraction":n as f64/obs.len()as f64,"rms_A_inv":((a.d2+check.d2)/n as f64).sqrt(),
            "fraction":f,"sigma_conditional":su,"scale":first+second,"wr2":original-delta,"improvement":delta,
            "holdout_wr2":approx,"holdout_improvement":control-approx,"holdout_overlaps":check.overlap,
            "positive_holdout":check.overlap>0&&approx<control}));
    }
    Ok(
        json!({"operation":"testr","angle_deg":180.,"max_index":limit,"tolerance":overlap.epsilon2.sqrt(),"index_tolerance":overlap.fraction2.sqrt(),
        "directions":axes.len(),"identifiable":tried,"n":obs.len(),"r1":stats.r1,"r1_all":stats.r1_all,"wr2":original,
        "train":train.n,"holdout":held.n,"holdout_wr2":control,"outliers":outliers,"laws":laws,"sigma_only":sigma_only}),
    )
}

/// Generate HKLF 5 from a selected twofold hypothesis. Unmatched observations
/// stay as domain 1 singlets. The supplied fraction provides a BASF start.
pub fn convert(m: &mut Model, d: &Data, opt: &Value) -> Result<Data> {
    ensure!(d.format == 4, "已载入 HKLF 5 数据");
    let overlap = Overlap::new(&m.cell, opt)?;
    let raw: [[f64; 3]; 3] =
        serde_json::from_value(opt["matrix"].clone()).context("请提供 3 × 3 二重孪晶矩阵")?;
    let op = M::from_fn(|i, j| raw[i][j]);
    let rot = m.cell.inv.transpose() * op * m.cell.a.transpose();
    ensure!(
        (op * op - M::identity()).amax() < 1e-6
            && (op.determinant() - 1.).abs() < 1e-6
            && (rot.transpose() * rot - M::identity()).amax() < 1e-6
            && (op.trace() + 1.).abs() < 1e-6,
        "矩阵应表示与晶胞度量相容的 180° 旋转"
    );
    let fraction = opt["fraction"].as_f64().unwrap_or(0.2);
    ensure!((0.0..1.).contains(&fraction), "比例应满足 0 ≤ BASF < 1");
    let mut n = 0;
    let mut rows = vec![];
    for r in &d.rows {
        if let Some((mate, _)) = overlap.mate(&op, r.h) {
            let mut q = *r;
            q.h = mate;
            q.fc = None;
            q.phase = None;
            q.batch = -2;
            rows.push(q);
            n += 1;
        }
        let mut q = *r;
        q.batch = 1;
        q.fc = None;
        q.phase = None;
        rows.push(q)
    }
    ensure!(n > 0, "没有符合容差的重叠反射");
    m.hklf = "HKLF 5".into();
    m.cards
        .retain(|c| !matches!(io::shelx::key(c).as_str(), "BASF" | "TWIN"));
    m.cards.push(format!("BASF {fraction:.10}"));
    let note = format!(
        "双畴旋转 180° · 匹配 {n} / {} 组，容差 {:.6} Å⁻¹",
        d.rows.len(),
        overlap.epsilon2.sqrt()
    );
    Ok(Data {
        name: "testr.hkl".into(),
        format: 5,
        rows,
        notes: vec![note],
    })
}
