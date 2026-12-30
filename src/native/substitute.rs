//! Compare site substitutions at common coordinates. Profile the isotropic
//! shift of the displacement tensor and overall scale, including for the
//! current atom type, to avoid hiding substitutions in Ueq. Frozen weights
//! and the same split are used for every trial. An HKLF 5 group contributes
//! a single residual. Do not pre-detwin the observations for element tests.
use super::{
    observations::{Kernel, Observations},
    params::Point,
};
use crate::{
    crystal::*,
    edit::{State, edit_atoms},
    radiation::Factor,
    reflections, scattering,
    weighting::Scheme,
};
use anyhow::{Result, ensure};
use rustfft::num_complex::Complex64 as C;
use std::{
    collections::{BTreeMap, BTreeSet},
    f64::consts::TAU,
};

struct Component {
    h: H,
    recip: V,
    s2: f64,
    fc: C,
    fraction: f64,
    bulk: f64,
    ext: f64,
}
impl Component {
    fn intensity(&self, fc: C) -> f64 {
        let raw = fc.norm_sqr() * self.bulk;
        self.fraction * raw / (1. + raw * self.ext).max(1e-8).sqrt()
    }
}
/// Profile an independent intensity scale in each observation set.
#[derive(Default, Copy, Clone)]
struct Normal {
    ls: LS,
    xd: f64,
    yd: f64,
    dd: f64,
}
impl Normal {
    fn add(&mut self, y: f64, x: f64, d: f64, w: f64) {
        self.ls.add(y, x, w);
        self.xd += w * x * d;
        self.yd += w * y * d;
        self.dd += w * d * d
    }
    fn reduced(self) -> (f64, f64) {
        let xx = self.ls.xx.max(1e-30);
        let k = self.ls.yx.max(0.) / xx;
        (
            k * (self.yd - k * self.xd),
            k * k * (self.dd - self.xd * self.xd / xx),
        )
    }
}
#[derive(Default)]
pub struct Trial {
    pub gain: [f64; 2],
    pub du: f64,
}
struct Row {
    first: usize,
    end: usize,
    half: usize,
    i: f64,
    w: f64,
}
/// For testing a light-atom model, allow the background to adjust as well.
/// Nitrogen provides a common smooth scattering curve between C and F.
/// Fit its scale and displacement as nuisance parameters. Restore the
/// chemical occupancies for the discrete element trials below.
pub fn relax(s: &State, sites: &[usize]) -> Result<Option<State>> {
    let m = &s.model;
    if m.probe() != crate::radiation::Probe::Xray
        || m.nonstandard_sfac()
        || sites.len() > 120
        || m.atoms.len() > 250
        || s.data()?.rows.len() > 80000
    {
        return Ok(None);
    }
    let mut probe = m.clone();
    let mut n = 0;
    for &i in sites {
        let a = &mut probe.atoms[i];
        if !(6..=9).contains(&a.z())
            || a.occ < 0.75
            || a.occ > 1.03
            || a.u_link.is_some()
            || a.sof.is_some_and(|v| v.abs() >= 20.)
            || m.metadata.contains_key(&format!("atype.lock.{}", a.key()))
        {
            continue;
        }
        a.el = "N".into();
        a.fixed[3] = false;
        a.sof = None;
        if !a.fixed[4] && a.u_code.iter().all(Option::is_none) {
            let u = a.u_cart(&probe.cell);
            let t = u.symmetric_eigen();
            let fixed = t.eigenvectors
                * M::from_diagonal(&t.eigenvalues.map(|v| v.clamp(0.009, 0.055)))
                * t.eigenvectors.transpose();
            a.u = fixed.trace() / 3.;
            if a.aniso.is_some() {
                a.aniso = Some(probe.cell.cif_u(fixed))
            }
        }
        probe
            .metadata
            .remove(&format!("dispersion.atom.{}", a.key()));
        n += 1;
    }
    if n == 0 {
        return Ok(None);
    }
    let opts = serde_json::json!({"cycles":6,"wght":[0.07,0.08],"same_phase":true,"fit_fractions":false,"rotors":false});
    let cancel = std::sync::atomic::AtomicBool::new(false);
    let fit = super::ls::refine(
        &probe,
        s.data()?,
        &opts,
        s.fab.as_deref().map(String::as_str),
        &cancel,
        None,
    )?;
    let mut state = s.clone();
    let mut atoms = fit.model.atoms.into_iter();
    for a in state.model.atoms.iter_mut().filter(|a| !a.is_q()) {
        let Some(site) = atoms.next() else {
            return Ok(None);
        };
        if site.key() != a.key() || site.occ < 1e-5 {
            return Ok(None);
        }
        *a = site;
    }
    state.model.metadata = fit.model.metadata;
    state.model.cards = fit.model.cards;
    Ok(Some(state))
}

pub struct Scorer {
    row: Vec<Row>,
    terms: Vec<Component>,
    factors: BTreeMap<String, Vec<C>>,
    base: [f64; 2],
    pub count: [usize; 2],
    pub r1: Option<f64>,
}
#[derive(Default, Copy, Clone)]
struct LS {
    yy: f64,
    yx: f64,
    xx: f64,
}
impl LS {
    fn add(&mut self, y: f64, x: f64, w: f64) {
        self.xx += w * x * x;
        self.yx += w * x * y;
        self.yy += w * y * y
    }
    fn loss(&self) -> f64 {
        (self.yy - self.yx.max(0.).powi(2) / self.xx.max(1e-30)).max(0.)
    }
}
impl Scorer {
    pub fn new(s: &State, elements: &BTreeSet<String>, sites: usize) -> Result<Self> {
        let d = s.data()?;
        let fab = s.fab.as_deref().map(String::as_str);
        let mut clean = s.clone();
        let peaks = clean
            .model
            .atoms
            .iter()
            .enumerate()
            .filter_map(|(i, a)| a.is_q().then_some(i))
            .collect::<Vec<_>>();
        if !peaks.is_empty() {
            edit_atoms::remove(&mut clean, &peaks)
        }
        let m = &clean.model;
        let obs = Observations::new(m, d, &serde_json::json!({"same_phase":true}))?;
        let n = obs.data.iter().map(|r| r.components.len()).sum::<usize>();
        ensure!(
            n.saturating_mul(elements.len())
                .saturating_mul(sites.max(1))
                < 250_000_000
                && n < 1500000,
            "反射与试探位点组合过多，请选中较少的位点"
        );
        let kernel = Kernel::new(m, fab)?;
        let mut work = kernel.work(0);
        let p = Point::new(m, obs.fractions.clone());
        let baseline = scattering::evaluate(m, d, true, fab)?;
        let weight = Scheme::active(m)?;
        let mut terms = Vec::with_capacity(n);
        let mut row = vec![];
        let mut sums = [LS::default(); 2];
        let mut count = [0; 2];
        for r in &obs.data {
            let first = terms.len();
            let mut expected = 0.;
            for &(domain, h) in &r.components {
                let recip = m.cell.reciprocal(h);
                let s2 = recip.norm_squared() * 0.25;
                let bulk = (1. - p.swat[0] * (-2. * TAU * TAU * s2 * p.swat[1]).exp()).powi(2);
                let sin = m.wavelength * s2.sqrt();
                let ext = if sin >= 1. {
                    0.
                } else {
                    0.001 * p.exti * m.wavelength.powi(3)
                        / (2. * sin * (1. - sin * sin).sqrt()).max(1e-6)
                };
                let fc = kernel.factor(&mut work, &p, h, None);
                let term = Component {
                    h,
                    recip,
                    s2,
                    fc,
                    fraction: p.fractions[domain],
                    bulk,
                    ext,
                };
                expected += term.intensity(fc);
                terms.push(term)
            }
            let w = weight.weight(&m.cell, &r.row, baseline.scale * expected);
            let [h, k, l] = reflections::canonical(&m.ops, r.row.h, true).map(|x| x as i64);
            // A reproducible, nearly even split that keeps Friedel mates
            // and symmetry equivalents together.
            let half = (h * 83 + k * 191 + l * 277).rem_euclid(101) as usize % 2;
            count[half] += 1;
            sums[half].add(r.row.i, expected, w);
            row.push(Row {
                first,
                end: terms.len(),
                half,
                i: r.row.i,
                w,
            });
        }
        let mut factors = BTreeMap::new();
        for el in elements {
            let factor = Factor::new(m, el, None)?;
            factors.insert(el.clone(), terms.iter().map(|x| factor.at(x.s2)).collect());
        }
        ensure!(count.iter().all(|&n| n >= 8), "两组反射各需要至少 8 条观测");
        Ok(Self {
            terms,
            row,
            factors,
            base: sums.map(|x| x.loss()),
            count,
            r1: baseline.r1,
        })
    }
    fn profile(&self, basis: &[(C, C)], lo: f64, hi: f64) -> Trial {
        let mut du = 0.0f64.clamp(lo, hi);
        let mut best = Trial {
            gain: [f64::NEG_INFINITY; 2],
            du,
        };
        let mut best_loss = f64::INFINITY;
        for _ in 0..9 {
            let mut normal = [Normal::default(); 2];
            for r in &self.row {
                let mut intensity = 0.;
                let mut gradient = 0.;
                for j in r.first..r.end {
                    let term = &self.terms[j];
                    let b = -2. * TAU * TAU * term.s2;
                    let u = basis[j].1 * (b * du).clamp(-90., 30.).exp();
                    let fc = basis[j].0 + u;
                    let raw = term.bulk * fc.norm_sqr();
                    let den = (1. + term.ext * raw).max(1e-8);
                    let coeff = term.fraction / den.sqrt();
                    intensity += coeff * raw;
                    gradient += coeff * term.bulk * b * (fc.conj() * u).re * (1. + 1. / den);
                }
                normal[r.half].add(r.i, intensity, gradient, r.w)
            }
            let loss = normal.map(|v| v.ls.loss());
            let sum = loss.iter().sum::<f64>();
            if sum > best_loss {
                du = 0.5 * (du + best.du);
                continue;
            }
            best_loss = sum;
            let gain = std::array::from_fn(|k| {
                (self.base[k] - loss[k]) / (self.base[k] / self.count[k] as f64).max(1.)
            });
            best = Trial { du, gain };
            let [(a, b), (c, d)] = normal.map(|v| v.reduced());
            let next = (du + ((a + c) / (b + d).max(1e-30)).clamp(-0.035, 0.035)).clamp(lo, hi);
            if (du - next).abs() < 1e-6 {
                break;
            }
            du = next;
        }
        best
    }
    pub fn scores(
        &self,
        m: &Model,
        a: &Atom,
        background: &Model,
        index: usize,
        options: &BTreeSet<String>,
    ) -> Result<BTreeMap<String, Trial>> {
        let site = &background.atoms[index];
        let key = |m: &Model, a: &Atom| {
            Factor::new(
                m,
                &a.el,
                m.metadata
                    .get(&format!("dispersion.atom.{}", a.key()))
                    .map(String::as_str),
            )
        };
        let current = key(m, a)?;
        let source = key(background, site)?;
        let orbit = m
            .orbit(site.p)
            .into_iter()
            .map(|(i, p)| {
                let rot = m.cell.a * m.ops[i].r * m.cell.inv;
                (p, rot * site.u_cart(&m.cell) * rot.transpose())
            })
            .collect::<Vec<_>>();
        let mut basis = Vec::with_capacity(self.terms.len());
        for term in &self.terms {
            let q = term.recip;
            let h = v(term.h);
            let u = orbit
                .iter()
                .map(|(p, t)| {
                    let dw = (-0.5 * TAU * TAU * q.dot(&(t * q))).clamp(-90., 30.).exp();
                    C::from_polar(dw, TAU * h.dot(p))
                })
                .sum::<C>();
            basis.push((term.fc - u * site.occ * source.at(term.s2), u * a.occ))
        }
        let mut result = BTreeMap::new();
        let shared = m
            .cards
            .iter()
            .filter(|q| matches!(crate::io::shelx::key(q).as_str(), "EADP" | "RADP"))
            .any(|q| {
                q.contains(['>', '<', '$'])
                    || q.split_whitespace().skip(1).any(|name| {
                        name.eq_ignore_ascii_case(&a.label) || name.eq_ignore_ascii_case(&a.key())
                    })
            });
        let held =
            shared || a.fixed[4] || a.u_code.iter().any(Option::is_some) || a.u_link.is_some();
        let (lo, hi) = if held {
            (0., 0.)
        } else {
            (
                (0.0005 - site.u_cart(&m.cell).symmetric_eigen().eigenvalues.min())
                    .clamp(-0.12, 0.15),
                0.15,
            )
        };
        for name in std::iter::once(&a.el).chain(options.iter().filter(|&v| v != &a.el)) {
            let f = self.factors.get(name);
            let product = basis
                .iter()
                .enumerate()
                .map(|(j, &(v, b))| {
                    let form = if name == &a.el {
                        current.at(self.terms[j].s2)
                    } else {
                        f.unwrap()[j]
                    };
                    (v, b * form)
                })
                .collect::<Vec<_>>();
            let mut trial = self.profile(&product, lo, hi);
            if !held {
                let min_u = a.u_cart(&m.cell).symmetric_eigen().eigenvalues.min();
                trial.du = (site.u + trial.du - a.u).max(0.0005 - min_u);
            }
            result.insert(name.clone(), trial);
        }
        let initial = result[&a.el].gain;
        for t in result.values_mut() {
            for (d, v) in t.gain.iter_mut().zip(initial) {
                *d -= v
            }
        }
        Ok(result)
    }
}
