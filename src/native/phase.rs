//! Dual-space phasing from a cell, symmetry operators, cell contents and HKLs.
//! No atom coordinates, FVAR, phases or model residuals enter the phase search.
use crate::{
    crystal::*,
    density::{self, Grid},
    io::shelx,
    reflections::{self, Data, Reflection},
    scattering,
};
use anyhow::{Context, Result, ensure};
use rustfft::num_complex::Complex64 as C;
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
    fs::File,
    io::Write,
    sync::atomic::{AtomicBool, Ordering},
};

#[path = "peaks.rs"]
mod peaks;

#[derive(Clone)]
pub struct Composition {
    pub elements: Vec<(String, usize)>,
    pub n: usize,
}
impl Composition {
    pub fn from_unit(m: &Model, o: &Value) -> Result<Self> {
        let mut amounts = BTreeMap::<String, usize>::new();
        if let Some(arr) = o["elements"].as_array() {
            for x in arr {
                let el = strict_symbol(x.as_str().context("元素列表应当为符号数组")?)?;
                if el != "H" && el != "D" {
                    *amounts.entry(el).or_default() += 1
                }
            }
        } else {
            ensure!(
                !m.unit.is_empty() && m.sfac.len() == m.unit.len(),
                "求解需要晶胞非氢原子组成，请设置 SFAC 和 UNIT"
            );
            for (el, &k) in m.sfac.iter().zip(&m.unit) {
                if el == "H" || el == "D" || k < 0.1 {
                    continue;
                }
                ensure!(
                    k <= 3000. && (k - k.round()).abs() < 0.1,
                    "请为 {el} 设置晶胞整数原子数"
                );
                *amounts.entry(el.clone()).or_default() += k.round() as usize;
            }
        }
        let mut elements = amounts.into_iter().collect::<Vec<_>>();
        ensure!(
            elements.iter().all(|(k, _)| ELEMENTS.contains_key(k)),
            "未知求解元素"
        );
        elements.sort_by_key(|(k, _)| std::cmp::Reverse(ELEMENTS[k].z));
        let n = elements.iter().map(|t| t.1).sum();
        ensure!((1..=3000).contains(&n), "请设定有效的非氢原子组成");
        Ok(Self { elements, n })
    }
    fn strong(&self) -> bool {
        let first = ELEMENTS[&self.elements[0].0].z as f64;
        let sum = self
            .elements
            .iter()
            .map(|(e, n)| (ELEMENTS[e].z as f64).powi(2) * (*n as f64))
            .sum::<f64>();
        first >= 14. && first * first / sum > 0.045
    }
}
pub(crate) struct Rng(pub(crate) u64);
impl Rng {
    pub(crate) fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut v = self.0;
        v = (v ^ (v >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        v = (v ^ (v >> 27)).wrapping_mul(0x94d049bb133111eb);
        ((v ^ (v >> 31)) >> 11) as f64 / (1u64 << 53) as f64
    }
    fn phase(&mut self) -> C {
        C::from_polar(1., TAU * self.uniform())
    }
}
fn unit(z: C) -> C {
    if z.norm_sqr() < 1e-25 {
        C::new(1., 0.)
    } else {
        z / z.norm()
    }
}
struct Term {
    index: usize,
    shift: C,
    conjugate: bool,
}
struct Star {
    row: Reflection,
    e: f64,
    fo: f64,
    terms: Vec<Term>,
    centric: Option<C>,
}
impl Star {
    fn project(&self, z: C) -> C {
        if let Some(phi) = self.centric {
            if (z * phi.conj()).re < 0. { -phi } else { phi }
        } else {
            unit(z)
        }
    }
    fn scatter(&self, buf: &mut [C], v: C) {
        for t in &self.terms {
            let x = v * t.shift;
            buf[t.index] = if t.conjugate { x.conj() } else { x }
        }
    }
    fn average(&self, buf: &[C]) -> C {
        self.terms
            .iter()
            .map(|t| {
                let x = buf[t.index];
                (if t.conjugate { x.conj() } else { x }) * t.shift.conj()
            })
            .sum::<C>()
            / (self.terms.len() as f64)
    }
}
struct Fourier {
    stars: Vec<Star>,
    dims: [usize; 3],
    n: usize,
    resolution: f64,
}
impl Fourier {
    fn new(m: &Model, obs: &[Reflection], step: f64) -> Result<Self> {
        let hkls = obs.iter().map(|r| r.h).collect::<Vec<_>>();
        let dims = density::dims_for(m, &hkls, step)?;
        let resolution = obs
            .iter()
            .map(|r| m.cell.d(r.h))
            .fold(f64::INFINITY, f64::min);
        let mut stars = Vec::with_capacity(obs.len());
        let smax = 1. / resolution.powi(2);
        let nbin = (obs.len() / 150).clamp(4, 36);
        let mut bins = vec![(0., 0.); nbin];
        let bin = |r: &Reflection| {
            ((m.cell.reciprocal(r.h).norm_squared() / smax * nbin as f64) as usize).min(nbin - 1)
        };
        for r in obs {
            let b = &mut bins[bin(r)];
            b.0 += r.i;
            b.1 += 1.
        }
        let mean = bins.iter().map(|b| b.0).sum::<f64>() / obs.len() as f64;
        ensure!(mean > 0., "需要正的平均衍射强度");
        let envelope = (0..nbin)
            .map(|j| {
                let mut wi = 0.;
                let mut w = 0.;
                for (i, (v, n)) in bins.iter().enumerate() {
                    let a = (-0.72 * (i as f64 - j as f64).powi(2)).exp();
                    wi += v * a;
                    w += n * a
                }
                (wi / w.max(1e-9)).max(0.0005 * mean)
            })
            .collect::<Vec<_>>();
        for r in obs {
            let mut terms = vec![];
            let mut centric = None;
            let mut seen = BTreeSet::new();
            for op in &m.ops {
                let k = op.reciprocal(r.h);
                let phase = TAU * v(r.h).dot(&op.t);
                if k == r.h.map(|x| -x) {
                    centric = Some(C::from_polar(1., phase * 0.5))
                }
                for (h, c) in [(k, false), (k.map(|x| -x), true)] {
                    let index = density::idx(dims, h);
                    if seen.insert(index) {
                        terms.push(Term {
                            index,
                            shift: C::from_polar(1., -phase),
                            conjugate: c,
                        })
                    }
                }
            }
            let fo = r.i.max(0.).sqrt();
            let e = fo / envelope[bin(r)].sqrt();
            stars.push(Star {
                row: *r,
                e: e.min(6.),
                fo: fo / mean.sqrt(),
                terms,
                centric,
            });
        }
        Ok(Self {
            stars,
            dims,
            n: density::size(dims)?,
            resolution,
        })
    }
    fn map(&self, amplitudes: impl IntoIterator<Item = C>) -> Result<Grid> {
        let mut data = vec![C::default(); self.n];
        for (star, v) in self.stars.iter().zip(amplitudes) {
            star.scatter(&mut data, v)
        }
        density::fft3(&mut data, self.dims, false);
        Grid::new(
            "trial-density",
            self.dims,
            data.iter().map(|x| x.re as f32).collect(),
        )
    }
    fn patterson(&self, model: &Model, limit: usize) -> Result<Vec<V>> {
        let Some(inv) = model
            .ops
            .iter()
            .find(|x| (x.r + M::identity()).norm() < 1e-6)
        else {
            return Ok(vec![]);
        };
        let mut data = vec![C::default(); self.n];
        for star in &self.stars {
            for t in &star.terms {
                data[t.index] = C::new(star.e * star.fo, 0.)
            }
        }
        density::fft3(&mut data, self.dims, false);
        let grid = Grid::new(
            "sharpened-patterson",
            self.dims,
            data.iter().map(|x| x.re as f32).collect(),
        )?;
        let mut pat = model.clone();
        pat.ops.iter_mut().for_each(|o| o.t = V::zeros());
        let mut result = vec![];
        for peak in grid.extrema(&pat, limit * 3 + 5, 0.65) {
            if peak.value <= 0. || model.cell.closest(peak.p).2 < 1.0 {
                continue;
            }
            let p = wrap((peak.p + inv.t) * 0.5);
            let mult = model.mult(p);
            if mult == 1 && model.ops.len() > 2 {
                continue;
            }
            result.push(p);
            if result.len() >= limit {
                break;
            }
        }
        Ok(result)
    }
    fn phases(&self, m: &Model) -> Result<Vec<C>> {
        let sc = scattering::Scatter::new(m)?;
        Ok(self
            .stars
            .iter()
            .map(|s| s.project(sc.fc(s.row.h)))
            .collect())
    }

    fn iterate(
        &self,
        mut phase: Vec<C>,
        rng: &mut Rng,
        method: &str,
        n: usize,
        cut: f64,
        blend: f64,
        cancel: &AtomicBool,
    ) -> Result<(Vec<C>, f64, usize)> {
        let mut buf = vec![C::default(); self.n];
        let mut best = phase.clone();
        let mut score = f64::NEG_INFINITY;
        let mut best_it = 0;
        let mut fzero = 0.;
        let amp = self
            .stars
            .iter()
            .map(|s| {
                if blend == 0. {
                    s.e
                } else {
                    s.e.min(5.).powf(1. - blend) * s.fo.powf(blend)
                }
            })
            .collect::<Vec<_>>();
        let e_total = self
            .stars
            .iter()
            .zip(&amp)
            .map(|(s, x)| x * x * s.terms.len() as f64)
            .sum::<f64>();
        let sigma = e_total.sqrt();
        let norm = 1. / self.n as f64;
        let mut last = vec![C::default(); phase.len()];
        for it in 0..n {
            ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
            buf.fill(C::default());
            buf[0] = C::new(fzero, 0.);
            for ((h, &x), &a) in self.stars.iter().zip(&phase).zip(&amp) {
                h.scatter(&mut buf, a * x)
            }
            density::fft3(&mut buf, self.dims, false);
            let mut pos3 = 0.;
            let mut high = 0.;
            let mut count = 0;
            let atomic = method == "atomic_projection" || (method == "hybrid" && it % 43 == 42);
            let threshold = cut * sigma;
            for x in &mut buf {
                let v = x.re;
                let y = v / sigma;
                if y > 0. {
                    pos3 += y * y * y
                }
                if v > threshold {
                    high += y * y;
                    count += 1
                }
                x.re = if atomic {
                    if y > cut.max(1.6) { v } else { 0. }
                } else if v < threshold {
                    -v
                } else {
                    v
                };
                x.im = 0.;
            }
            let q = pos3 / (self.n as f64) + 0.15 * high / (self.n as f64);
            if q > score && it >= 2 {
                best = phase.clone();
                score = q;
                best_it = it
            }
            if it > best_it + 45 && score > 2.45 && blend == 0. {
                break;
            }
            density::fft3(&mut buf, self.dims, true);
            let zero = buf[0].re * norm;
            fzero = if atomic {
                0.
            } else {
                zero.clamp(-0.5 * sigma, 0.65 * sigma)
            };
            let mut delta = 0.;
            for (k, (h, old)) in self.stars.iter().zip(&mut phase).enumerate() {
                let raw = h.average(&buf) * norm;
                let trial = if atomic {
                    raw
                } else if method == "hybrid" {
                    raw + 0.15 * (raw - last[k])
                } else {
                    raw
                };
                let mut next = h.project(trial);
                if h.e < 0.28 && !atomic && it % 2 == 0 && h.centric.is_none() {
                    next = C::new(-next.im, next.re)
                }
                if it > 0 && it % 27 == 0 && q < 1.6 && blend == 0. && rng.uniform() < 0.07 {
                    next = h.project(rng.phase())
                }
                delta += (*old - next).norm_sqr() * h.e * h.e;
                *old = next;
                last[k] = raw;
            }
            if count == 0 || it > 12 && delta < 1e-6 * e_total {
                break;
            }
        }
        Ok((best, score, best_it + 1))
    }
}

fn special(m: &Model, point: V, tol: f64) -> V {
    let mut q = point;
    for _ in 0..3 {
        let mut delta = V::zeros();
        let mut n = 0;
        for op in &m.ops {
            let (_, d, l) = m.cell.closest(op.apply(q) - q);
            if l < tol {
                delta += m.cell.inv * d;
                n += 1;
            }
        }
        q += delta / n.max(1) as f64;
    }
    wrap(q)
}
fn assemble(base: &Model, g: &Grid, c: &Composition, limit: f64) -> Result<Model> {
    let mut m = base.clone();
    let mut remaining = c.elements.clone();
    let ntypes = c.elements.len();
    let n = c.n.div_ceil(m.ops.len());
    let mut candidates = g.extrema(&m, n * 2 + 12, 0.86);
    candidates.retain(|x| x.value > 0.);
    let mut assigned = 0;
    for a in &m.atoms {
        let mult = m.mult(a.p);
        let rest = &mut remaining
            .iter_mut()
            .find(|(el, _)| *el == a.el)
            .context("未知的重原子")?
            .1;
        ensure!(*rest >= mult, "特殊位置的重原子数超过给定组成");
        *rest -= mult;
        assigned += mult;
    }
    for candidate in candidates {
        let p = special(&m, candidate.p, 0.6);
        let orbit = m.orbit(p);
        if orbit.iter().any(|(i, q)| {
            orbit
                .iter()
                .any(|(j, r)| i < j && m.cell.closest(q - r).2 < 0.93)
        }) {
            continue;
        }
        if m.atoms
            .iter()
            .any(|a| orbit.iter().any(|(_, q)| m.cell.closest(q - a.p).2 < 0.96))
        {
            continue;
        }
        let mult = orbit.len();
        let mut j = 0;
        while j < ntypes
            && (remaining[j].1 < mult || (mult < m.ops.len() && remaining[j].1 % m.ops.len() == 0))
        {
            j += 1
        }
        if j == ntypes {
            continue;
        }
        let (el, rest) = &mut remaining[j];
        let mut atom = Atom::new(&m.new_label(el), el, p);
        atom.u = 0.025;
        m.atoms.push(atom);
        *rest -= mult;
        assigned += mult;
        if assigned as f64 >= c.n as f64 * limit {
            break;
        }
    }
    ensure!(!m.atoms.is_empty(), "当前相位没有产生独立峰");
    Ok(m)
}
fn score(m: &Model, f: &Fourier) -> Result<(f64, Vec<C>)> {
    let sc = scattering::Scatter::new(m)?;
    let mut calculated = vec![];
    let mut x = 0.;
    let mut y = 0.;
    for star in &f.stars {
        let fc = sc.fc(star.row.h);
        let abs = fc.norm();
        x += abs * star.fo;
        y += abs * abs;
        calculated.push(fc);
    }
    let k = x / y.max(1e-10);
    let mut sum = 0.;
    let mut norm = 0.;
    for (star, fc) in f.stars.iter().zip(calculated.iter_mut()) {
        *fc *= k;
        if star.row.i <= 2. * star.row.sig {
            continue;
        }
        sum += (star.fo - fc.norm()).abs();
        norm += star.fo
    }
    Ok((sum / norm.max(1e-10), calculated))
}
fn occupied(m: &Model) -> f64 {
    m.atoms.iter().map(|a| m.mult(a.p) as f64 * a.occ).sum()
}
fn recycle(
    base: &Model,
    c: &Composition,
    grid: &Fourier,
    initial: &[C],
    cycles: usize,
    mixed: bool,
    cancel: &AtomicBool,
) -> Result<(f64, Model, usize)> {
    let mut phase = initial.to_vec();
    let mut best = 1e6;
    let mut model = base.clone();
    let mut index = 0;
    let mut previous: Option<Vec<C>> = None;
    for cycle in 0..cycles {
        ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
        let map = grid.map(
            phase
                .iter()
                .zip(&grid.stars)
                .enumerate()
                .map(|(i, (&p, s))| {
                    let coeff = if let Some(fc) = &previous {
                        let v = fc[i].norm();
                        let fom = (v / (0.22 + v)).sqrt();
                        let normal = if s.fo > 0.02 {
                            (s.e / s.fo).sqrt()
                        } else {
                            0.5
                        };
                        let omit = if cycle % 3 == 1 { 0.2 } else { 0.55 };
                        fom * ((1. + omit) * s.fo - omit * v) * normal
                    } else {
                        (0.6 * s.fo + 0.4 * s.e) * p.norm()
                    };
                    s.project(p) * coeff
                }),
        )?;
        let partial = cycle < 3 && cycles > 4;
        let limit = if partial {
            [0.48, 0.70, 0.9][cycle]
        } else {
            1.
        };
        let current = if mixed {
            peaks::assign(base, &map, c)?
        } else {
            assemble(base, &map, c, limit)?
        };
        let (r, fc) = score(&current, grid)?;
        let total = occupied(&current);
        let rank = r
            + 0.32 * (1. - total / c.n as f64)
            + if mixed {
                0.0006 * current.atoms.iter().filter(|a| a.occ < 0.99).count() as f64
            } else {
                0.
            };
        if rank < best {
            model = current;
            best = rank;
            index = cycle
        }
        for ((ph, s), z) in phase.iter_mut().zip(&grid.stars).zip(&fc) {
            *ph = s.project(*z)
        }
        previous = Some(fc);
        if cycle > index + 3 || best < 0.12 && cycle > 4 {
            break;
        }
    }
    Ok((best, model, index + 1))
}
pub struct Candidate {
    pub trial: usize,
    pub method: String,
    pub rank: f64,
    pub r1: f64,
    pub model: Model,
    pub trace: Value,
}
pub struct Search {
    pub candidates: Vec<Candidate>,
    pub details: Value,
}
pub fn blank(m: &Model) -> Model {
    let mut a = Model::new(&m.title, m.cell.clone(), m.ops.clone());
    a.wavelength = m.wavelength;
    a.z = m.z;
    a.sfac = m.sfac.clone();
    a.unit = m.unit.clone();
    if a.unit.is_empty() && !m.atoms.is_empty() {
        let mut known = m.clone();
        known.fix_unit();
        a.sfac = known.sfac;
        a.unit = known.unit;
    }
    a.cards = m
        .cards
        .iter()
        .filter(|l| {
            matches!(
                shelx::key(l).as_str(),
                "DISP" | "TEMP" | "SIZE" | "SHEL" | "MERG"
            )
        })
        .cloned()
        .collect();
    a.extra = m
        .extra
        .iter()
        .filter(|l| matches!(shelx::key(l).as_str(), "SFAC" | "ZERR"))
        .cloned()
        .collect();
    a.omit = m.omit.clone();
    m.probe().set(&mut a);
    a
}
pub fn search(
    input: &Model,
    d: &Data,
    o: &Value,
    cancel: &AtomicBool,
    mut log: Option<&mut File>,
) -> Result<Search> {
    ensure!(d.format == 4, "相位搜索需要单晶或已分离畴的 HKLF 4");
    let mut m = blank(input);
    if let Some(name) = o["spacegroup"].as_str() {
        let g = group(name).context("未知求解空间群")?;
        m.group = g.xhm.clone();
        m.ops = group_ops(g)
    }
    let comp = Composition::from_unit(&m, o)?;
    let mut obs = reflections::merge(&m, &d.usable(&m), true).rows;
    obs.retain(|r| !m.is_absent(r.h));
    ensure!(
        obs.len() > comp.n.div_ceil(m.ops.len()) * 3,
        "独立反射不足以支持当前组成"
    );
    let seed = o["seed"].as_u64().unwrap_or(1729);
    let mixed_cap = if peaks::eligible(&m, &comp) && o["mixed"] != false && m.centrosymmetric() {
        96
    } else {
        24
    };
    let trials = o["trials"].as_u64().unwrap_or(mixed_cap).clamp(1, 128) as usize;
    let adaptive = o["adaptive"]
        .as_bool()
        .unwrap_or(o["trials"].is_null() && trials > 6);
    let iterations = o["iterations"].as_u64().unwrap_or(220).clamp(4, 5000) as usize;
    let recycle_n = o["recycle"].as_u64().unwrap_or(10).clamp(1, 60) as usize;
    let algorithm = o["algorithm"].as_str().unwrap_or("hybrid");
    ensure!(
        matches!(
            algorithm,
            "hybrid" | "charge_flip" | "atomic_projection" | "patterson" | "mixed"
        ),
        "未知相位方法"
    );
    if algorithm == "mixed" {
        ensure!(
            peaks::eligible(&m, &comp),
            "混合占位搜索需要不超过 56 个独立非氢位置、至多 5 种轻元素（Z ≤ 17）"
        )
    }
    let peak_step = o["step"].as_f64().unwrap_or(0.22);
    let fine = Fourier::new(&m, &obs, peak_step)?;
    let grid = Fourier::new(&m, &obs, (fine.resolution * 0.38).clamp(0.19, 0.45))?;
    let use_pat = algorithm == "patterson" || algorithm == "hybrid" && comp.strong();
    let mut pat = if use_pat {
        fine.patterson(&m, trials.max(8))?
            .into_iter()
            .map(|p| vec![p])
            .collect()
    } else {
        vec![]
    };
    let heavy_count = comp.elements[0].1;
    if use_pat
        && heavy_count <= m.ops.len()
        && let Some(inv) = m.ops.iter().find(|op| (op.r + M::identity()).norm() < 1e-6)
    {
        let mut sites = vec![];
        for i in 0..8 {
            let p = wrap(
                (inv.t + V::new((i & 1) as f64, ((i >> 1) & 1) as f64, ((i >> 2) & 1) as f64))
                    * 0.5,
            );
            let orbit = m.orbit(p);
            if (orbit.len() == heavy_count || 2 * orbit.len() == heavy_count)
                && !sites
                    .iter()
                    .any(|q: &V| orbit.iter().any(|(_, v)| (v - q).norm() < 1e-5))
            {
                sites.push(p)
            }
        }
        let mut candidates = vec![];
        for (i, &p) in sites.iter().enumerate() {
            if m.mult(p) == heavy_count {
                candidates.push(vec![p])
            }
            for &q in &sites[..i] {
                if m.mult(p) + m.mult(q) == heavy_count {
                    candidates.push(vec![p, q])
                }
            }
        }
        // Exact inversion-centred alternatives can distinguish a pair of
        // half-multiplicity sites from a single general-position orbit.
        let mut scores = vec![];
        for sites in candidates {
            let mut trial = m.clone();
            for (i, &p) in sites.iter().enumerate() {
                let mut a = Atom::new(&format!("X{}", i + 1), &comp.elements[0].0, p);
                a.u = 0.023;
                trial.atoms.push(a);
            }
            scores.push((score(&trial, &fine)?.0, sites));
        }
        scores.sort_by(|a, b| a.0.total_cmp(&b.0));
        let mut extra = scores
            .into_iter()
            .take(2)
            .map(|(_, p)| p)
            .collect::<Vec<_>>();
        if !extra.is_empty() {
            // Keep the first vector hypotheses for general heavy sites.
            if heavy_count == m.ops.len() && m.ops.len() == 2 {
                extra.clear()
            }
            extra.extend(pat);
            pat = extra;
        }
    }
    let n_pat = if algorithm == "patterson" {
        pat.len().min(trials)
    } else {
        pat.len().min(trials.div_ceil(2).min(5))
    };
    ensure!(
        algorithm != "patterson" || n_pat > 0,
        "当前晶体未找到中心对称重原子向量，请选择混合相位"
    );
    let trials = if algorithm == "patterson" {
        n_pat
    } else {
        trials
    };
    // Every trial owns a reproducible substream independent of scheduling.
    let mixed_after = if comp.elements.iter().any(|(_, n)| n % m.ops.len() != 0) {
        6
    } else {
        24
    };
    let attempt = |trial: usize| -> Result<Candidate> {
        ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
        let offset = (trial.saturating_sub(n_pat) * grid.stars.len()) as u64;
        let mut rng = Rng(seed.wrapping_add(offset.wrapping_mul(0x9e3779b97f4a7c15)));
        let mixed = algorithm == "mixed"
            || algorithm == "hybrid"
                && trial >= n_pat + mixed_after
                && peaks::eligible(&m, &comp)
                && o["mixed"] != false;
        let method = if mixed {
            "mixed"
        } else if trial < n_pat {
            "patterson"
        } else if algorithm == "hybrid" && (trial - n_pat) % 4 < 2 {
            "charge_flip"
        } else {
            algorithm
        };
        let mut pat_pos = None;
        let mut base = m.clone();
        let (phase, merit, step) = if trial < n_pat {
            let mut initial = m.clone();
            let sites = &pat[trial];
            pat_pos = Some(sites);
            for (i, &p) in sites.iter().enumerate() {
                let el = &comp.elements[0].0;
                let mut a = Atom::new(&format!("{}{n}", el, n = i + 1), el, p);
                a.u = 0.023;
                initial.atoms.push(a)
            }
            let mut ph = fine.phases(&initial)?;
            if sites.len() > 1 {
                base = initial;
                let sc = scattering::Scatter::new(&base)?;
                for (s, p) in fine.stars.iter().zip(&mut ph) {
                    if sc.fc(s.row.h).norm() < 1e-5 {
                        *p = s.project(rng.phase())
                    }
                }
            }
            (ph, None, 0)
        } else {
            let phases = grid.stars.iter().map(|s| s.project(rng.phase())).collect();
            let cut = o["threshold"].as_f64().unwrap_or(if mixed {
                [1.1, 1.05, 1.12, 1.2, 1.08, 1.15][trial % 6]
            } else {
                [1.08, 1.17, 1.23, 1.12, 1.27, 1.18, 1.1, 0.96][(trial - n_pat) % 8]
            });
            let blend = if mixed {
                o["blend"]
                    .as_f64()
                    .unwrap_or([0.2, 0.3, 0.15, 0.1, 0.25][trial % 5])
                    .clamp(0., 1.)
            } else {
                0.
            };
            let (p, q, n) =
                grid.iterate(phases, &mut rng, method, iterations, cut, blend, cancel)?;
            (p, Some(q), n)
        };
        let result = recycle(&base, &comp, &fine, &phase, recycle_n, mixed, cancel);
        let (rank, mut model, cycle) =
            if mixed && algorithm == "hybrid" && result.as_ref().map_or(true, |t| t.0 >= 0.28) {
                match (
                    result,
                    recycle(&base, &comp, &fine, &phase, recycle_n, false, cancel),
                ) {
                    (Ok(a), Ok(b)) => {
                        if a.0 < b.0 {
                            a
                        } else {
                            b
                        }
                    }
                    (Err(_), b) => b?,
                    (a, _) => a?,
                }
            } else {
                result?
            };
        let r1 = score(&model, &fine)?.0;
        let missing = (comp.n as f64 - occupied(&model)).max(0.).ceil() as usize;
        let half = model.atoms.iter().filter(|a| a.occ < 0.99).count();
        let mut trace = json!({"trial":trial+1,"method":method,"density_skewness_score":merit,"best_step":step,"seed_site":pat_pos,
            "best_recycle":cycle,"partial_sites":half,"amplitude_r1":r1,"score":rank,"sites":model.atoms.len(),"missing":missing});
        if o["inspect_peaks"] == true {
            let map = fine.map(
                phase
                    .iter()
                    .zip(&fine.stars)
                    .map(|(p, s)| s.project(*p) * (0.6 * s.fo + 0.4 * s.e)),
            )?;
            trace["initial_peaks"] = json!(
                map.extrema(&m, comp.n.div_ceil(m.ops.len()) * 4 + 12, 0.55)
                    .into_iter()
                    .filter(|p| p.value > 0.)
                    .map(|p| json!({"sigma":p.value/map.sigma,"xyz":p.p,
                "mult":m.mult(special(&m,p.p,0.6))}))
                    .collect::<Vec<_>>()
            );
        }
        let mut state = crate::edit::State::new(model, None);
        crate::edit::transform::run(&mut state, "compaq", &[])?;
        model = state.model;
        model.validate()?;
        Ok(Candidate {
            trial: trial + 1,
            method: method.to_string(),
            rank,
            r1,
            model,
            trace,
        })
    };
    let available = std::thread::available_parallelism()
        .map(usize::from)
        .unwrap_or(1);
    let memory_limited = 512 * 1024 * 1024 / (fine.n * 40 + grid.n * 32 + grid.stars.len() * 96);
    let workers = o["workers"].as_u64().unwrap_or(3).clamp(1, 8) as usize;
    let workers = workers
        .min(available)
        .min(trials)
        .min(memory_limited.max(1));
    let mut candidates = vec![];
    let mut attempts = vec![];
    for batch in (0..trials).step_by(workers) {
        ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
        let results = std::thread::scope(|scope| {
            let attempt = &attempt;
            let handles = (batch..(batch + workers).min(trials))
                .map(|trial| scope.spawn(move || attempt(trial)))
                .collect::<Vec<_>>();
            handles
                .into_iter()
                .map(|h| {
                    h.join()
                        .unwrap_or_else(|_| Err(anyhow::anyhow!("相位计算异常")))
                })
                .collect::<Vec<_>>()
        });
        for (i, result) in results.into_iter().enumerate() {
            let trace = match result {
                Ok(c) => {
                    let t = c.trace.clone();
                    candidates.push(c);
                    t
                }
                Err(e) => json!({"trial":batch+i+1,"error":e.to_string()}),
            };
            if let Some(l) = log.as_deref_mut() {
                writeln!(l, "{trace}")?;
                l.flush()?
            }
            attempts.push(trace);
        }
        if adaptive
            && attempts.len() >= 6
            && candidates.iter().any(|c| {
                c.rank < 0.205
                    || c.rank < 0.267
                        && c.trace["partial_sites"].as_u64().unwrap_or_default() > 1
                        && c.trace["missing"] == 0
            })
        {
            break;
        }
    }
    ensure!(!cancel.load(Ordering::Relaxed), "求解已取消");
    ensure!(
        !candidates.is_empty(),
        "全部相位搜索未能定位峰，请检查空间群和组成"
    );
    candidates.sort_by(|a, b| a.rank.total_cmp(&b.rank));
    let keep = o["keep"].as_u64().unwrap_or(3).max(1) as usize;
    candidates.truncate(keep);
    let details = json!({"seed":seed,"workers":workers,"n_unique":obs.len(),"resolution":grid.resolution,"grid":grid.dims,"peak_grid":fine.dims,"elements":comp.elements,
        "n_atoms_cell":comp.n,"iterations":iterations,"trials":attempts.len(),"max_trials":trials,"adaptive":adaptive,"algorithm":algorithm,"method":"dual_space","attempts":attempts,"spacegroup":m.group});
    Ok(Search {
        candidates,
        details,
    })
}
