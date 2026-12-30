//! Independent-atom structure factors. Phase convention is exp(+2πi h·x).
use crate::{
    crystal::*,
    geometry,
    radiation::{self, Factor, Probe},
    reflections::{self, Data, Reflection},
};
use anyhow::{Result, bail, ensure};
use rustfft::num_complex::Complex64 as C;
use serde::Serialize;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    f64::consts::TAU,
    sync::LazyLock,
};
type Dispersion = BTreeMap<String, BTreeMap<String, [f64; 2]>>;
static DISP: LazyLock<Dispersion> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/dispersion.json")).unwrap());
type CrossSections = BTreeMap<String, Vec<[f64; 2]>>;
static ATTENUATION: LazyLock<CrossSections> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/attenuation.json")).unwrap());
type GridTable = BTreeMap<String, Vec<[f64; 3]>>;
static ENERGY_GRID: LazyLock<GridTable> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/dispersion_grid.json")).unwrap());
/// NIST tabulated attenuation. Interpolation is log-log on each side of an
/// edge. A value exactly on the edge uses the upper-energy branch.
pub fn mass_attenuation(el: &str, wavelength: f64) -> Option<f64> {
    let rows = ATTENUATION.get(if el == "D" { "H" } else { el })?;
    let x = 0.01239841984332 / wavelength;
    let k = rows.partition_point(|row| row[0] <= x);
    let [a, v] = *rows.get(k.checked_sub(1)?)?;
    if a == x {
        return Some(v);
    }
    let [b, w] = *rows.get(k)?;
    let t = (x / a).ln() / (b / a).ln();
    Some(v * (w / v).powf(t))
}
pub fn attenuation(m: &Model) -> Option<f64> {
    let mut mu = 0.;
    for (el, n) in m.counts() {
        mu += radiation::absorption(m, &el)? * n / (m.cell.volume * 10.);
    }
    (mu > 0.).then_some(mu)
}
#[derive(serde::Deserialize)]
struct Henke {
    gaussian: BTreeMap<String, [f64; 9]>,
    dispersion: GridTable,
}
static HENKE: LazyLock<Henke> =
    LazyLock::new(|| serde_json::from_str(include_str!("../assets/henke.json")).unwrap());
pub fn henke(m: &Model) -> bool {
    m.metadata
        .get("studio.dispersion")
        .is_some_and(|s| s == "henke")
}
pub fn henke_gaussian(el: &str) -> Option<[f64; 9]> {
    HENKE.gaussian.get(el).copied()
}
pub fn dispersion(m: &Model, el: &str) -> [f64; 2] {
    for l in &m.cards {
        let t = l.split_whitespace().collect::<Vec<_>>();
        if t.len() >= 4
            && t[0].eq_ignore_ascii_case("DISP")
            && t[1].eq_ignore_ascii_case(el)
            && let (Ok(a), Ok(b)) = (number(t[2]), number(t[3]))
        {
            return [a, b];
        }
    }
    if let Some(s) = m.metadata.get(&format!("dispersion.{el}")) {
        let t = s.split_whitespace().collect::<Vec<_>>();
        if let [x, y] = t.as_slice()
            && let (Ok(x), Ok(y)) = (number(x), number(y))
        {
            return [x, y];
        }
    }
    if henke(m)
        && let Some(rows) = HENKE.dispersion.get(if el == "D" { "H" } else { el })
    {
        // The constants and grid interpolation used by Olex2 at the
        // experimental wavelength. DISP and site overrides have priority.
        let energy = 6626.0755 * 2.99792458 / 1.60217733 / m.wavelength;
        let k = rows.partition_point(|row| row[0] < energy);
        if k < rows.len() {
            let [y, c, d] = rows[k];
            if y == energy {
                return [c, d];
            }
            if k > 0 {
                let [x, a, b] = rows[k - 1];
                let t = (energy - x) / (y - x);
                return [a + (c - a) * t, b + (d - b) * t];
            }
        }
    }
    let mut best = (0.00000051, [0., 0.]);
    for (w, v) in DISP.iter() {
        let d = (number(w).unwrap() - m.wavelength).abs();
        if d < best.0
            && let Some(t) = v.get(el)
        {
            best = (d, *t)
        }
    }
    if best.0 < 0.00000051 {
        return best.1;
    }
    if let Some(rows) = ENERGY_GRID.get(el) {
        let e = 12398.41984332 / m.wavelength;
        let k = rows.partition_point(|row| row[0] < e);
        if k > 0 && k < rows.len() {
            let [x, a, b] = rows[k - 1];
            let [y, c, d] = rows[k];
            let t = (e - x) / (y - x);
            return [a + (c - a) * t, b + (d - b) * t];
        }
    }
    [0., 0.]
}
pub fn site_dispersion(m: &Model, a: &Atom) -> [f64; 2] {
    let [fp, fpp] = if let Some(text) = m.metadata.get(&format!("dispersion.atom.{}", a.key()))
        && let Ok(v) = values(&text.split_whitespace().collect::<Vec<_>>())
        && v.len() == 2
    {
        [v[0], v[1]]
    } else {
        dispersion(m, &a.el)
    };
    [
        fp,
        if reflections::merge_mode(m) == 4 {
            0.
        } else {
            fpp
        },
    ]
}
pub fn f0(f: &[f64; 9], s2: f64) -> f64 {
    f[8] + (0..4).map(|k| f[k] * (-f[k + 4] * s2).exp()).sum::<f64>()
}
pub struct Scatter<'a> {
    pub m: &'a Model,
    pub groups: Vec<(Factor, Vec<(V, M, f64)>)>,
    tabulated: Vec<(usize, C, V, M, f64)>,
}
impl<'a> Scatter<'a> {
    pub fn new(m: &'a Model) -> Result<Self> {
        if let Some(t) = &m.tsc {
            ensure!(t.compatible(m), "散射表不再匹配当前模型");
            let mut tabulated = vec![];
            for a in m.atoms.iter().filter(|a| !a.is_q()) {
                let (col, disp) = t.column(m, a)?;
                let fraction = a.occ * m.mult(a.p) as f64 / m.ops.len() as f64;
                tabulated.push((col, disp, a.p, a.u_cart(&m.cell), fraction));
            }
            return Ok(Self {
                m,
                groups: Vec::new(),
                tabulated,
            });
        }
        let mut groups = BTreeMap::<(String, Option<String>), Vec<(V, M, f64)>>::new();
        for x in geometry::unit_sites(m) {
            let a = &m.atoms[x.site];
            let key = m
                .metadata
                .get(&format!("dispersion.atom.{}", a.key()))
                .cloned();
            groups
                .entry((a.el.clone(), key))
                .or_default()
                .push((x.frac, tensor(x.u), a.occ));
        }
        ensure!(!groups.is_empty(), "请先载入原子模型");
        let groups = groups
            .into_iter()
            .map(|((el, key), sites)| Ok((Factor::new(m, &el, key.as_deref())?, sites)))
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            m,
            groups,
            tabulated: vec![],
        })
    }
    pub fn fc(&self, h: H) -> C {
        if let Some(table) = &self.m.tsc {
            let mut fc = C::default();
            for op in &self.m.ops {
                let ht = op.reciprocal(h);
                let Some(row) = table.row(ht) else {
                    return C::new(f64::NAN, f64::NAN);
                };
                let t = v(h).dot(&op.t);
                let q = self.m.cell.reciprocal(ht);
                let k = v(ht);
                for (column, disp, p, u, occ) in &self.tabulated {
                    let dw = (-0.5 * TAU * TAU * q.dot(&(u * q))).clamp(-90., 30.).exp();
                    fc += (table.value(row, *column) + disp)
                        * C::from_polar(occ * dw, TAU * (k.dot(p) + t));
                }
            }
            return fc;
        }
        let q = self.m.cell.reciprocal(h);
        let s2 = q.norm_squared() * 0.25;
        let h = v(h);
        let mut fc = C::new(0., 0.);
        for (f, sites) in &self.groups {
            let sf = f.at(s2);
            let mut sum = C::new(0., 0.);
            for (p, u, occ) in sites {
                let dw = (-0.5 * TAU * TAU * q.dot(&(u * q))).clamp(-90., 30.).exp();
                sum += C::from_polar(occ * dw, TAU * h.dot(p));
            }
            fc += sf * sum;
        }
        fc
    }
}
#[derive(Clone, Debug, Serialize)]
pub struct Factors {
    pub scale: f64,
    pub r1: Option<f64>,
    pub r1_all: f64,
    pub wr2: f64,
    pub n: usize,
    pub observed: usize,
    pub gof: Option<f64>,
    pub wr2_gt: Option<f64>,
    pub sigma_rmse: f64,
    pub chi_squared: f64,
    #[serde(skip)]
    pub rows: Vec<(Reflection, C)>,
    pub outliers: Vec<Value>,
    pub bins: Vec<Value>,
    pub treatment: String,
    #[serde(skip)]
    pub separated: Option<Vec<(Reflection, C)>>,
    #[serde(skip)]
    extinction_corrected: Option<Vec<(Reflection, C)>>,
    #[serde(skip)]
    detwinned: bool,
}
pub fn weights(m: &Model) -> [f64; 2] {
    let mut w = [0., 0.];
    for c in &m.cards {
        let t = c.split_whitespace().collect::<Vec<_>>();
        if !t.is_empty() && t[0].eq_ignore_ascii_case("WGHT") {
            for (i, x) in t[1..].iter().take(2).enumerate() {
                w[i] = number(x).unwrap_or(0.)
            }
        }
    }
    w
}
pub fn weight(r: &Reflection, ic: f64, ab: [f64; 2]) -> f64 {
    let p = (r.i.max(0.) + 2. * ic) / 3.;
    1. / (r.sig.powi(2) + (ab[0] * p).powi(2) + ab[1] * p).max(1e-20)
}
pub fn eval(m: &Model, data: &Data, merged: bool) -> Result<Factors> {
    ensure!(
        data.format != 5,
        "HKLF 5 需要按重叠组及畴比例计算，请选择孪晶精修"
    );
    let sc = Scatter::new(m)?;
    let shelx = reflections::shelx_merge(m, &Value::Null)?;
    let input = data.fit_rows(m, shelx, merged);
    let mut cache = HashMap::new();
    if let Some(table) = &m.tsc {
        for r in input.iter().filter(|r| !m.is_absent(r.h)) {
            table.check(m, r.h)?
        }
    }
    let rows: Vec<_> = input
        .iter()
        .filter(|r| !m.is_absent(r.h))
        .map(|r| (*r, *cache.entry(r.h).or_insert_with(|| sc.fc(r.h))))
        .collect();
    ensure!(!rows.is_empty(), "缺少可用于结构因子计算的反射");
    compare(m, rows)
}
fn compare(m: &Model, rows: Vec<(Reflection, C)>) -> Result<Factors> {
    ensure!(!rows.is_empty(), "没有可以计算的有效反射");
    let mut scale = 1.;
    let w = crate::weighting::Scheme::active(m)?;
    for t in 0..8 {
        let (mut a, mut b) = (0., 0.);
        for (r, f) in &rows {
            let y = f.norm_sqr();
            let wt = if t == 0 {
                weight(r, y * scale, [0., 0.])
            } else {
                w.weight(&m.cell, r, y * scale)
            };
            a += wt * y * r.i;
            b += wt * y * y;
        }
        ensure!(a > 0. && b > 0., "模型和强度无法求得正比例因子");
        scale = a / b;
    }
    let mut residuals = vec![];
    let mut sum = [0.; 9];
    let mut obs = 0;
    let mut bins = [[0.; 5]; 10];
    let high = rows
        .iter()
        .map(|(r, _)| 1. / m.cell.d(r.h))
        .fold(0., f64::max);
    for (idx, (r, f)) in rows.iter().enumerate() {
        let obsf = r.i.max(0.).sqrt();
        let calc = scale * f.norm_sqr();
        let dif = (obsf - calc.sqrt()).abs();
        let wt = w.weight(&m.cell, r, calc);
        let z = wt.sqrt() * (r.i - calc);
        residuals.push((idx, z));
        if r.i > 2. * r.sig {
            obs += 1;
            sum[0] += dif;
            sum[1] += obsf;
            sum[6] += z * z;
            sum[7] += wt * r.i * r.i
        }
        sum[8] += ((r.i - calc) / r.sig).powi(2);
        sum[2] += dif;
        sum[3] += obsf;
        sum[4] += z * z;
        sum[5] += wt * r.i * r.i;
        let k = ((10. / (high * m.cell.d(r.h))) as usize).min(9);
        let b = &mut bins[k];
        b[0] += 1.;
        b[1] += obsf;
        b[2] += calc.sqrt();
        b[3] += dif;
        b[4] += z * z;
    }
    residuals.sort_by(|a, b| b.1.abs().total_cmp(&a.1.abs()));
    let outliers = residuals
        .into_iter()
        .take(100)
        .map(|(idx, z)| {
            let (r, f) = &rows[idx];
            json!({"hkl":r.h,"i":r.i,"sigma":r.sig,"ic":f.norm_sqr()*scale,"d":m.cell.d(r.h),"z":z})
        })
        .collect();
    let bins=bins.iter().enumerate().filter(|(_,v)|v[0]>0.).map(|(k,x)|json!({"d_min":10./(high*(k+1)as f64),"n":x[0],"fo":x[1]/x[0],"fc":x[2]/x[0],"r1":x[3]/x[1].max(1e-20),"chi":x[4]/x[0]})).collect();
    let dof = m
        .metrics
        .parameters
        .and_then(|p| rows.len().checked_sub(p))
        .filter(|d| *d > 0);
    Ok(Factors {
        scale,
        wr2_gt: (sum[7] > 0.).then(|| (sum[6] / sum[7]).sqrt()),
        sigma_rmse: (sum[8] / rows.len() as f64).sqrt(),
        chi_squared: sum[4],
        r1: (sum[1] > 0.).then(|| sum[0] / sum[1]),
        r1_all: sum[2] / sum[3],
        wr2: (sum[4] / sum[5]).sqrt(),
        n: rows.len(),
        observed: obs,
        gof: dof.map(|n| (sum[4] / n as f64).sqrt()),
        rows,
        outliers,
        bins,
        treatment: if m.tsc.is_some() {
            "Tabulated atomic scattering factors".into()
        } else {
            "Independent-atom model".into()
        },
        separated: None,
        extinction_corrected: None,
        detwinned: false,
    })
}
pub fn fcf(m: &Model, f: &Factors) -> String {
    crate::io::fcf::list6(m, f)
}
pub fn powder(
    m: &Model,
    wavelength: f64,
    lo: f64,
    hi: f64,
    step: f64,
    width: f64,
) -> Result<Value> {
    ensure!(
        lo >= 0.
            && hi > lo
            && hi < 180.
            && step >= 0.0001
            && wavelength >= 0.001
            && width > 0.
            && width <= 5.,
        "衍射角、波长或步长无效"
    );
    let d = wavelength / (2. * (0.5 * hi).to_radians().sin());
    let q = reflections::sphere(m, d, true, 4_000_000)?;
    let mut sample = m.clone();
    sample.wavelength = wavelength;
    let sc = Scatter::new(&sample)?;
    let mut peaks = vec![];
    let mut curve = vec![0.; ((hi - lo) / step).ceil() as usize + 1];
    let mut strongest: f64 = 0.;
    for h in q {
        let dist = m.cell.d(h);
        let theta = (wavelength / (2. * dist)).min(1.).asin();
        let pos = theta.to_degrees() * 2.;
        if pos < lo || pos > hi {
            continue;
        }
        let eq: HashSet<_> = m
            .ops
            .iter()
            .flat_map(|o| {
                let x = o.reciprocal(h);
                [x, x.map(|a| -a)]
            })
            .collect();
        let polarization = if m.probe() == Probe::Xray {
            1. + (2. * theta).cos().powi(2)
        } else {
            1.
        };
        let lp = polarization / (theta.sin().powi(2) * theta.cos());
        if let Some(t) = &m.tsc {
            t.check(m, h)?;
            t.check(m, h.map(i32::wrapping_neg))?
        }
        let area =
            0.5 * (sc.fc(h).norm_sqr() + sc.fc(h.map(|x| -x)).norm_sqr()) * (eq.len() as f64) * lp;
        strongest = strongest.max(area);
        let from = ((pos - lo - width * 4.) / step).max(0.) as usize;
        let to = (((pos - lo + width * 4.) / step).ceil() as usize).min(curve.len() - 1);
        for (i, y) in curve.iter_mut().enumerate().take(to + 1).skip(from) {
            let x = lo + i as f64 * step - pos;
            *y += area * (-4. * 2f64.ln() * (x / width).powi(2)).exp();
        }
        peaks.push((pos, h, dist, area, eq.len()));
    }
    let max = curve.iter().copied().fold(0., f64::max);
    ensure!(max > 0., "选定角度范围内没有衍射峰");
    for y in &mut curve {
        *y = 100. * *y / max
    }
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let table=peaks.into_iter().map(|(pos,h,d,i,n)|json!({"two_theta":pos,"hkl":h,"d":d,"intensity":100.*i/strongest,"mult":n})).collect::<Vec<_>>();
    Ok(
        json!({"lo":lo,"hi":hi,"step":step,"fwhm":width,"wavelength":wavelength,"profile":curve,"peaks":table}),
    )
}
pub fn wilson(m: &Model, data: &Data) -> Result<Value> {
    let rows = data.usable(m);
    ensure!(rows.len() >= 10, "Wilson 拟合至少需要 10 条反射");
    let mut bins = [[0.; 3]; 16];
    let mut e4 = 0.;
    let mut e2 = 0.;
    let d = rows
        .iter()
        .map(|r| m.cell.d(r.h))
        .fold(f64::INFINITY, f64::min);
    let comp = m
        .counts()
        .iter()
        .map(|(e, n)| Ok((Factor::new(m, e, None)?, *n)))
        .collect::<Result<Vec<_>>>()?;
    let mut data = vec![];
    for r in &rows {
        if m.is_absent(r.h) {
            continue;
        }
        let x = 0.25 / m.cell.d(r.h).powi(2);
        let sf = comp
            .iter()
            .map(|(f, n)| n * f.at(x).norm_sqr())
            .sum::<f64>();
        if sf <= 0. {
            continue;
        }
        let id = ((x * 4. * d * d * 16.) as usize).min(15);
        let eps = m
            .ops
            .iter()
            .filter(|o| o.reciprocal(r.h) == r.h)
            .count()
            .max(1) as f64;
        let y = r.i / (sf * eps);
        data.push((id, y));
        let b = &mut bins[id];
        b[0] += 1.;
        b[1] += x;
        b[2] += y;
    }
    let xy = bins
        .iter()
        .filter(|b| b[0] > 1. && b[2] > 0.)
        .map(|b| [b[1] / b[0], (b[2] / b[0]).ln()])
        .collect::<Vec<_>>();
    let n = xy.len() as f64;
    let sx = xy.iter().map(|t| t[0]).sum::<f64>();
    let sy = xy.iter().map(|t| t[1]).sum::<f64>();
    let sxx = xy.iter().map(|t| t[0] * t[0]).sum::<f64>();
    let sxy = xy.iter().map(|t| t[0] * t[1]).sum::<f64>();
    if n * sxx - sx * sx < 1e-14 {
        bail!("分辨率区间不足，无法求 Wilson 斜率")
    }
    let slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
    let mut count = 0;
    for (id, y) in data {
        let b = bins[id];
        if b[2] > 0. {
            let u = y * b[0] / b[2];
            e4 += u * u;
            e2 += (u - 1.).abs();
            count += 1
        }
    }
    Ok(
        json!({"s2_ln":xy,"b":-slope/2.,"scale":((sy-slope*sx)/n).exp(),"mean_abs_e2_minus_1":e2/count as f64,"mean_e4":e4/count as f64}),
    )
}

pub fn powder_range(wavelength: f64, d_min: f64) -> f64 {
    2. * (0.5 * wavelength / d_min).min(0.999999).asin().to_degrees()
}
/// Resolution-limited profile with an angle-dependent Gaussian width.
pub fn graphpd(m: &Model, step: f64) -> Result<Value> {
    ensure!(
        (0.0001..=10.).contains(&step),
        "2θ 步长范围为 0.0001 至 10°"
    );
    let lambda = m.wavelength;
    let limit = 0.7_f64.max(lambda * 0.5000005);
    let indexes = reflections::sphere(m, limit, false, 4_000_000)?;
    let sc = Scatter::new(m)?;
    let mut peaks = vec![];
    let mut hi = 0_f64;
    let mut first = 180_f64;
    for h in indexes {
        let d = m.cell.d(h);
        let theta = (lambda / (2. * d)).asin();
        if !theta.is_finite() || theta.sin() <= 0. {
            continue;
        }
        let pos = 2. * theta.to_degrees();
        let pol = if m.probe() == Probe::Xray {
            1. + (2. * theta).cos().powi(2)
        } else {
            1.
        };
        if let Some(t) = &m.tsc {
            t.check(m, h)?
        }
        let area = sc.fc(h).norm_sqr() * pol / (theta.sin().powi(2) * theta.cos());
        peaks.push((pos, h, d, area));
        hi = hi.max(pos);
        first = first.min(pos);
    }
    ensure!(hi > 0., "模型没有可用衍射峰");
    let sigma0 = 1. / 80. + (hi - first) / 800.;
    let mut profile = vec![0.; (hi / step).ceil() as usize + 1];
    let mut table = vec![];
    peaks.sort_by(|a, b| a.0.total_cmp(&b.0));
    let strongest = peaks.iter().map(|x| x.3).fold(0.0_f64, f64::max);
    ensure!(strongest > 0., "结构因子全为零");
    for (pos, h, d, area) in peaks {
        let sigma = sigma0 * (1. + pos / 140.);
        let a = ((pos - 7. * sigma) / step).max(0.).floor() as usize;
        let b = (((pos + 7. * sigma) / step).ceil() as usize + 1).min(profile.len());
        for (k, y) in profile[a..b].iter_mut().enumerate() {
            let t = ((a + k) as f64 * step - pos) / sigma;
            *y += area * (-0.5 * t * t).exp() / sigma;
        }
        table.push(
            json!({"two_theta":pos,"hkl":h,"d":d,"intensity":100.*area/strongest,"sigma":sigma}),
        );
    }
    let max = profile.iter().copied().fold(0., f64::max);
    ensure!(max > 0., "步长过大，未采样到峰");
    for v in &mut profile {
        *v *= 100. / max
    }
    Ok(
        json!({"lo":0.,"hi":hi,"step":step,"fwhm":2.354820045*sigma0,"wavelength":lambda,"profile":profile,"peaks":table,"width_model":"angle_dependent","d_min":limit}),
    )
}

/// Fit indicators stay on the scale of the observed (possibly overlapped)
/// intensities. The Fourier coefficients use a single-domain estimate instead.
impl Factors {
    pub fn exchange_terms(&self, list: u64) -> &[(Reflection, C)] {
        if list == 4 {
            self.extinction_corrected.as_deref().unwrap_or(&self.rows)
        } else if self.detwinned {
            self.terms()
        } else {
            &self.rows
        }
    }
    pub fn terms(&self) -> &[(Reflection, C)] {
        self.separated.as_deref().unwrap_or(&self.rows)
    }
    pub fn into_terms(self) -> Vec<(Reflection, C)> {
        self.separated.unwrap_or(self.rows)
    }
}
pub fn corrections(m: &Model) -> Vec<String> {
    m.cards
        .iter()
        .map(|s| crate::io::shelx::key(s))
        .filter(|k| matches!(k.as_str(), "EXTI" | "SWAT" | "ABIN"))
        .chain(m.tsc.as_ref().map(|_| "TSC".to_owned()))
        .collect()
}
pub fn evaluate(m: &Model, data: &Data, merged: bool, fab: Option<&str>) -> Result<Factors> {
    use crate::io::shelx;
    use crate::native::{
        observations::{Kernel, Observations},
        params::Point,
    };
    let controls = corrections(m);
    let card = |k: &str| m.cards.iter().any(|l| shelx::key(l) == k);
    let twin = data.format == 5 || card("TWIN");
    if !twin && controls.is_empty() {
        return eval(m, data, merged);
    }
    ensure!(
        !twin || card("BASF"),
        "拆分重叠强度和计算拟合指标前需给出 BASF"
    );
    let mut model = m.clone();
    model.atoms.retain(|a| !a.is_q());
    let setup = Observations::new(&model, data, &json!({"same_phase":true,"merge":merged}))?;
    let kernel = Kernel::new(&model, fab)?;
    let mut work = kernel.work(0);
    let p = Point::new(&model, setup.fractions.clone());
    let mut totals = Vec::with_capacity(setup.data.len());
    // LIST 3 and 6 keep measured Fo² and put EXTI on the complex Fc.
    // LIST 4 places EXTI on Fo² and its standard uncertainty instead.
    // Fourier terms additionally remove the bulk solvent attenuation.
    if !twin {
        let mut fourier = Vec::with_capacity(setup.data.len());
        let mut exti_rows = if p.exti != 0. {
            Some(Vec::with_capacity(setup.data.len()))
        } else {
            None
        };
        for obs in &setup.data {
            let mut row = obs.row;
            let fc = kernel.factor(&mut work, &p, row.h, None);
            let (damped, correction) = kernel.corrections(&p, row.h, fc);
            let calculated = damped / correction.sqrt();
            ensure!(calculated.norm_sqr().is_finite(), "无效的计算强度");
            totals.push((row, calculated));
            let ratio = fc.norm_sqr() / calculated.norm_sqr();
            if ratio.is_finite() && ratio > 0. {
                let mut r = row;
                r.i *= ratio;
                r.sig *= ratio;
                fourier.push((r, fc));
            }
            if let Some(rows) = exti_rows.as_mut() {
                row.i *= correction;
                row.sig *= correction;
                rows.push((row, damped));
            }
        }
        let mut f = compare(m, totals)?;
        if p.exti != 0. || p.swat[0] != 0. {
            f.separated = Some(fourier)
        }
        f.extinction_corrected = exti_rows;
        if !controls.is_empty() {
            f.treatment += &format!(" Corrections: {}.", controls.join(", "))
        }
        return Ok(f);
    }
    // Each observation enters the fit exactly once. For a map choose the
    // principal domain if present, otherwise use the strongest available
    // component. Do not duplicate the uncertainty of overlapped observations.
    let mut split = Vec::with_capacity(setup.data.len());
    let mut cache = HashMap::new();
    for obs in &setup.data {
        let calc = kernel.predict(&mut work, &p, obs, None);
        ensure!(calc >= 0. && calc.is_finite(), "无效的计算强度");
        totals.push((obs.row, C::new(calc.sqrt(), 0.)));
        if calc < 1e-20 {
            continue;
        }
        let mut best = None;
        for &(j, h) in &obs.components {
            if p.fractions[j] <= 1e-12 || m.is_absent(h) {
                continue;
            }
            let f = *cache
                .entry(h)
                .or_insert_with(|| kernel.factor(&mut work, &p, h, None));
            let weight = f.norm_sqr() * p.fractions[j];
            if weight <= 1e-20 {
                continue;
            }
            if best.as_ref().is_none_or(|&(a, _, _)| a < weight) || j == 0 {
                best = Some((weight, h, f))
            }
            if j == 0 {
                break;
            }
        }
        if let Some((_, h, f)) = best {
            let ratio = f.norm_sqr() / calc;
            let mut r = Reflection::new(h, obs.row.i * ratio, obs.row.sig * ratio);
            r.source_row = obs.row.source_row;
            if r.valid() && r.sig > 0. {
                split.push(r)
            }
        }
    }
    let mut f = compare(m, totals)?;
    let mut coeff = if merged {
        reflections::merge(&model, &split, false).rows
    } else {
        split
    };
    ensure!(!coeff.is_empty(), "当前模型无法分配单畴观测值");
    f.separated = Some(
        coeff
            .drain(..)
            .map(|r| {
                let a = *cache
                    .entry(r.h)
                    .or_insert_with(|| kernel.factor(&mut work, &p, r.h, None));
                (r, a)
            })
            .collect(),
    );
    f.detwinned = true;
    f.treatment = "Model-proportional detwinning. Sigma propagates observed intensity only.".into();
    if !controls.is_empty() {
        f.treatment += &format!(" Corrections: {}.", controls.join(", "))
    }
    Ok(f)
}
