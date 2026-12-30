//! Diffraction-only space-group evidence. Keep measured absences separate
//! from indices missing in the file and separate Laue symmetry from chirality.
use crate::{
    crystal::*,
    reflections::{self, Data, Reflection},
};
use anyhow::{Context, Result, ensure};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap},
    sync::atomic::{AtomicBool, Ordering},
};

type Rot = [i32; 9];
fn integer(m: M) -> Rot {
    std::array::from_fn(|i| m[(i / 3, i % 3)].round() as i32)
}
fn act(a: &Rot, [h, k, l]: H) -> H {
    std::array::from_fn(|i| a[i * 3] * h + a[i * 3 + 1] * k + a[i * 3 + 2] * l)
}
fn neg(h: H) -> H {
    h.map(|x| -x)
}
fn half(h: H) -> H {
    h.max(neg(h))
}
fn canonical(rots: &[Rot], h: H) -> H {
    rots.iter().map(|r| half(act(r, h))).max().unwrap_or(h)
}

pub fn strain(basis: M, op: M) -> f64 {
    let cart = basis * op * basis.try_inverse().unwrap();
    let error = cart.transpose() * cart - M::identity();
    error.abs().max()
}
pub fn metric(c: &Cell, ops: &[Op]) -> f64 {
    ops.iter().map(|o| strain(c.a, o.r)).fold(0., f64::max)
}
#[derive(Default, Clone)]
struct Moments {
    pairs: usize,
    r: Option<f64>,
    unique: usize,
    n: usize,
    e: Option<f64>,
    e4: Option<f64>,
    large: Option<f64>,
}
/// Normalise by equal-population shells of |s|. E statistics use general
/// reflections only, so special zones and epsilon factors do not bias them.
fn normalise(mut rows: Vec<(f64, f64)>, mut out: Moments) -> Moments {
    if rows.len() < 48 {
        return out;
    }
    rows.sort_by(|a, b| a.0.total_cmp(&b.0));
    let width = rows.len().div_ceil((rows.len() / 120).clamp(1, 50));
    let (mut total, mut fourth, mut over) = (0., 0., 0.);
    for s in rows.chunks(width) {
        if s.len() < 20 {
            continue;
        }
        let mean = s.iter().map(|x| x.1.max(0.)).sum::<f64>() / s.len() as f64;
        if mean <= 1e-12 {
            continue;
        }
        for &(_, i) in s {
            let z = i.max(0.) / mean;
            total += (z - 1.).abs();
            fourth += z * z;
            if z > 4. {
                over += 1.
            }
            out.n += 1;
        }
    }
    if out.n > 0 {
        let n = out.n as f64;
        out.e = Some(total / n);
        out.e4 = Some(fourth / n);
        out.large = Some(over / n)
    }
    out
}
fn laue(c: &Cell, rows: &[Reflection], ro: &[Rot], lat: &[H]) -> Moments {
    let mut map = BTreeMap::<H, (f64, f64, usize)>::new();
    for r in rows {
        if lattice_absent(lat, r.h) {
            continue;
        }
        let h = canonical(ro, r.h);
        let entry = map.entry(h).or_default();
        entry.0 += r.i;
        entry.1 += r.i.abs();
        entry.2 += 1;
    }
    let mut m = Moments {
        unique: map.len(),
        ..Default::default()
    };
    let (mut num, mut den) = (0., 0.);
    for r in rows {
        if lattice_absent(lat, r.h) {
            continue;
        }
        let (sum, _, n) = map[&canonical(ro, r.h)];
        if n > 1 {
            num += (r.i - sum / n as f64).abs();
            den += r.i.abs()
        }
    }
    if den > 0. {
        m.r = Some(num / den)
    }
    let mut norm = vec![];
    for (h, (sum, _, n)) in map {
        m.pairs += n - 1;
        if ro.iter().filter(|r| half(act(r, h)) == h).count() == 1 {
            norm.push((c.reciprocal(h).norm_squared(), sum / n as f64));
        }
    }
    normalise(norm, m)
}
fn fraction(t: V) -> H {
    (24. * t).map(|x| x.round() as i32).into()
}
fn non_integral(h: H, t: H) -> bool {
    (h[0] * t[0] + h[1] * t[1] + h[2] * t[2]) % 24 != 0
}
fn lattice_absent(lat: &[H], h: H) -> bool {
    lat.iter().any(|&t| non_integral(h, t))
}
fn absent(screw: &[(Rot, H)], h: H) -> bool {
    screw
        .iter()
        .any(|(r, t)| act(r, h) == h && non_integral(h, *t))
}
#[derive(Default)]
struct Absence {
    measured: usize,
    strong: usize,
    above: usize,
    sum: f64,
    intensity: f64,
    max: f64,
    h: H,
    missing: usize,
    total: usize,
}
impl Absence {
    fn obs(&mut self, r: &Reflection) {
        let z = r.i / r.sig;
        self.measured += 1;
        self.sum += z;
        self.intensity += r.i;
        if z > 3. {
            self.strong += 1
        }
        if z > 5. {
            self.above += 1
        }
        if z > self.max {
            self.max = z;
            self.h = r.h
        }
    }
    fn summary(&self) -> Value {
        json!({"tested":self.measured,"violations_3sigma":self.strong,"violations_5sigma":self.above,"missing":self.missing,"possible":self.total,
          "mean_intensity":(self.measured>0).then(||self.intensity/self.measured as f64),"mean_i_sigma":(self.measured>0).then(||self.sum/self.measured as f64),"max_i_sigma":(self.max>0.).then_some(self.max),"max_hkl":(self.max>0.).then_some(self.h)})
    }
    fn evidence(&self, coverage: f64, mean: f64) -> f64 {
        let mut value = 0.;
        let n = self.measured as f64;
        if self.measured > 0 {
            let f = self.strong as f64 / n;
            let ratio = (self.intensity / n).max(0.) / mean.max(1e-12);
            let quality =
                1. - (1.8 * f + 3.0 * ratio.min(1.) + 0.12 * (self.sum / n - 0.8).max(0.)).min(3.);
            value += quality * n.ln_1p();
            value -= (self.above as f64 / n).sqrt() * 1.2
                + (self.max - 5.).clamp(0., 20.) * 0.10 / n.sqrt();
        }
        if self.total >= 3 && coverage > 0.4 {
            let excess = (self.missing as f64 / self.total as f64 - (1. - coverage)) / coverage;
            if excess > 0.5 {
                value += (excess - 0.5) * 1.2 * (self.total as f64).ln_1p().min(5.)
            }
        }
        value
    }
}
fn reduced_test(c: &Cell, rows: &[Reflection]) -> Vec<H> {
    let mut lengths = rows
        .iter()
        .map(|r| c.reciprocal(r.h).norm())
        .collect::<Vec<_>>();
    lengths.sort_by(f64::total_cmp);
    let qmax = lengths[(lengths.len() - 1) * 9 / 10].min((18000. / c.volume).cbrt());
    let qmin = lengths[0] * (1. - 1e-6);
    let [a, b, d] = [0, 1, 2].map(|i| (qmax * c.params[i]).floor().min(150.) as i32);
    if (2 * a + 1) * (2 * b + 1) * (2 * d + 1) > 900000 {
        return vec![];
    }
    let mut list = vec![];
    for h in 0..=a {
        for k in -b..=b {
            for l in -d..=d {
                let index = [h, k, l];
                if half(index) != index || index == [0; 3] {
                    continue;
                }
                if (qmin..=qmax).contains(&c.reciprocal(index).norm()) {
                    list.push(index)
                }
            }
        }
    }
    list
}
pub fn rank(m: &Model, d: &Data, o: &Value, cancel: &AtomicBool) -> Result<Value> {
    ensure!(d.format != 5, "HKLF 5 请先分离独立畴后作消光检验");
    let strain_limit = o["tolerance"].as_f64().unwrap_or(0.008);
    ensure!(
        (0.00000001..=0.2).contains(&strain_limit),
        "度量容差超出范围"
    );
    let select = o["groups"]
        .as_array()
        .map(|values| {
            values
                .iter()
                .map(|s| {
                    Ok(group(s.as_str().context("需要空间群符号")?)
                        .context("未知空间群")?
                        .xhm
                        .clone())
                })
                .collect::<Result<BTreeSet<_>>>()
        })
        .transpose()?
        .unwrap_or_default();
    let used = d.usable(m);
    ensure!(!used.is_empty(), "没有有效衍射记录");
    let p1 = Model::new("P1", m.cell.clone(), vec![Op::identity()]);
    let unique = reflections::merge(&p1, &used, false).rows;
    let friedel = reflections::merge(&p1, &unique, true);
    let rows = &friedel.rows;
    let mean = rows.iter().map(|q| q.i.max(0.)).sum::<f64>() / rows.len() as f64;
    let sphere = reduced_test(&m.cell, rows);
    let mut cache = HashMap::new();
    let mut scores = vec![];
    let mut excluded = vec![];
    for g in GROUPS.iter() {
        if cancel.load(Ordering::Relaxed) {
            anyhow::bail!("计算已取消")
        }
        if !select.is_empty() && !select.contains(&g.xhm) {
            continue;
        }
        let ops = group_ops(g);
        let error = metric(&m.cell, &ops);
        if error > strain_limit {
            if !select.is_empty() {
                excluded.push(json!({"group":g.xhm,"metric_error":error}))
            }
            continue;
        }
        let inv = ops.iter().any(|x| x.r == -M::identity());
        let ro = ops
            .iter()
            .map(|x| {
                let r = integer(x.r.transpose());
                r.max(r.map(|v| -v))
            })
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect::<Vec<_>>();
        let mut lat = vec![];
        let mut screw = vec![];
        for op in &ops {
            let t = fraction(op.t);
            if t == [0; 3] {
                continue;
            }
            if op.r == M::identity() {
                lat.push(t)
            } else if (op.r - M::identity()).determinant().abs() < 1e-8 {
                screw.push((integer(op.r.transpose()), t))
            }
        }
        lat.sort();
        lat.dedup();
        let (mom, all, observed, coverage) =
            cache.entry((ro.clone(), lat.clone())).or_insert_with(|| {
                let mom = laue(&m.cell, rows, &ro, &lat);
                let all = sphere
                    .iter()
                    .copied()
                    .filter(|&h| h == canonical(&ro, h))
                    .collect::<Vec<_>>();
                let measured = rows
                    .iter()
                    .map(|r| canonical(&ro, r.h))
                    .collect::<BTreeSet<_>>();
                let coverage = all.iter().filter(|q| measured.contains(*q)).count() as f64
                    / all.len().max(1) as f64;
                (mom, all, measured, coverage)
            });
        let (mut lattice, mut glide) = (Absence::default(), Absence::default());
        let mut axial: BTreeMap<H, Absence> = BTreeMap::new();
        let mut other = Absence::default();
        for r in rows {
            if lattice_absent(&lat, r.h) {
                lattice.obs(r)
            } else if absent(&screw, r.h) {
                glide.obs(r);
                if r.h.iter().filter(|&&x| x == 0).count() == 2 {
                    axial
                        .entry(r.h.map(|x| x.signum().abs()))
                        .or_default()
                        .obs(r)
                } else {
                    other.obs(r)
                }
            }
        }
        let (mut allowed, mut found) = (0, 0);
        for &h in all.iter() {
            let seen = observed.contains(&h);
            let which = if lattice_absent(&lat, h) {
                &mut lattice
            } else if absent(&screw, h) {
                &mut glide
            } else {
                allowed += 1;
                if seen {
                    found += 1
                }
                continue;
            };
            which.total += 1;
            if !seen {
                which.missing += 1
            }
        }
        let measured = found as f64 / (allowed.max(1) as f64);
        let mut score = -2. * error / strain_limit;
        let axis_score = axial
            .values()
            .map(|q| q.evidence(measured, mean))
            .sum::<f64>();
        score += lattice.evidence(*coverage, mean) + other.evidence(measured, mean) + axis_score;
        if glide.missing > 0 {
            score += Absence {
                missing: glide.missing,
                total: glide.total,
                ..Default::default()
            }
            .evidence(measured, mean)
        }
        let support = mom.pairs as f64 / (mom.pairs as f64 + 20.);
        let similarity = mom.r.map_or(0., |r| ((0.15 - r) * 12.).clamp(-8., 1.));
        score += support * similarity * 2. * (ro.len() as f64).log2();
        // When the input is already merged an asymmetric wedge carries
        // coverage evidence, not an empirical R value.
        if measured > 0.8 && mom.pairs < 20 {
            score += 0.4 * (ro.len() as f64).log2() * (measured - 0.8) / 0.2;
        }
        if let Some(e) = mom.e {
            score -= ((e.clamp(0.70, 1.) - if inv { 0.968 } else { 0.736 }).abs() / 0.14).min(2.)
                * (mom.n as f64 / 800.).min(1.)
        }
        let nbad = lattice.strong + glide.strong;
        let tested = lattice.measured + glide.measured;
        scores.push((score,g.reference,json!({"group":g.xhm,"number":g.no,"point_group":g.point,
            "system":g.system,"centric":inv,"score":score,"metric_error":error,"equivalent_pairs":mom.pairs,"r_sym":mom.r,"unique":mom.unique,
            "tested":tested,"violations":nbad,"low_angle_coverage":measured,"centering":lattice.summary(),"glide_screw":glide.summary(),
            "mean_abs_e2_minus_1":mom.e,"e4":mom.e4,"e_gt_2":mom.large,"general":mom.n})))
    }
    scores.sort_by(|a, b| b.0.total_cmp(&a.0).then(b.1.cmp(&a.1)));
    let total = scores.len();
    let limit = o["limit"].as_u64().unwrap_or(600).clamp(1, 1000) as usize;
    let top = scores.first().map_or(0., |x| x.0);
    let tied = scores
        .iter()
        .take_while(|x| top - x.0 < 1e-6)
        .map(|x| x.2["group"].clone())
        .collect::<Vec<_>>();
    let groups = scores
        .into_iter()
        .take(limit)
        .map(|x| x.2)
        .collect::<Vec<_>>();
    Ok(
        json!({"groups":groups,"tested_settings":total,"metric_rejected":excluded,
        "tolerance":strain_limit,"equal_score":tied,"observations":used.len(),"p1":unique.len(),"friedel":rows.len(),"friedel_r":friedel.rint,
        "score_method":"Metric strain, measured extinction exceptions, missing-index enrichment, Laue agreement, shell-normalized E. Larger is better. Not a posterior probability."}),
    )
}

/// Expand extinction exceptions back to the original row numbers and
/// acquisition batches. The grouping matches the one used by rank().
pub fn exceptions(m: &Model, d: &Data, name: &str, threshold: f64) -> Result<Value> {
    ensure!(d.format != 5, "需要独立反射数据");
    let g = group(name).context("未找到空间群")?;
    let model = Model::new("test", m.cell.clone(), group_ops(g));
    let p1 = Model::new("P1", m.cell.clone(), vec![Op::identity()]);
    let subset = d
        .usable(m)
        .into_iter()
        .filter(|r| model.is_absent(r.h))
        .collect::<Vec<_>>();
    let merged = reflections::merge(&p1, &subset, true).rows;
    let mut stats = merged
        .iter()
        .filter(|r| r.i >= threshold * r.sig)
        .copied()
        .collect::<Vec<_>>();
    stats.sort_by(|a, b| (b.i / b.sig).total_cmp(&(a.i / a.sig)));
    let mut raw = BTreeMap::<H, Vec<Value>>::new();
    let used = subset
        .iter()
        .map(|r| (r.h, r.batch, r.i.to_bits(), r.sig.to_bits()))
        .collect::<BTreeSet<_>>();
    let keys = stats.iter().map(|v| v.h).collect::<BTreeSet<_>>();
    for (i, r) in d.rows.iter().enumerate() {
        if !r.excluded
            && keys.contains(&half(r.h))
            && used.contains(&(r.h, r.batch, r.i.to_bits(), r.sig.to_bits()))
        {
            raw.entry(half(r.h)).or_default().push(
                json!({"row":i+1,"batch":r.batch,"hkl":r.h,"i":r.i,"sigma":r.sig,"z":r.i/r.sig}),
            );
        }
    }
    let mut rows = vec![];
    for q in stats {
        let mut op = vec![];
        for item in &model.ops {
            let x = item.t.dot(&v(q.h));
            if item.reciprocal(q.h) == q.h && (x - x.round()).abs() > 1e-6 {
                op.push(item.xyz());
            }
        }
        let observations = raw.remove(&q.h).unwrap_or_default();
        rows.push(
            json!({"hkl":q.h,"i":q.i,"sigma":q.sig,"z":q.i/q.sig,"d":m.cell.d(q.h),
            "multiplicity":observations.len(),"op":op,"observations":observations}),
        )
    }
    Ok(json!({"group":g.xhm,"tested":merged.len(),"threshold":threshold,"violations":rows}))
}
