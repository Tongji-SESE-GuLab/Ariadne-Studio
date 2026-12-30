//! Resolution-shell diagnostics on the exact orbit groups assembled by merge_by.
//! A group contributes once, even if it crosses a boundary at round-off level.
use super::{H, Reflection, Value, json};
use std::collections::BTreeSet;

pub(crate) fn index(limit: f64, d: f64) -> usize {
    (((limit / d).powi(3) * 10. + 1e-10).floor() as usize).min(9)
}

#[derive(Default)]
struct Correlation {
    pairs: usize,
    x: f64,
    y: f64,
    xx: f64,
    yy: f64,
    xy: f64,
}
impl Correlation {
    fn add(&mut self, x: f64, y: f64) {
        self.pairs += 1;
        let dx = x - self.x;
        let dy = y - self.y;
        self.x += dx / self.pairs as f64;
        self.y += dy / self.pairs as f64;
        self.xy += dx * (y - self.y);
        self.xx += dx * (x - self.x);
        self.yy += dy * (y - self.y);
    }
    fn value(&self) -> Option<f64> {
        (self.pairs >= 3 && self.xx > 0. && self.yy > 0.)
            .then(|| (self.xy / (self.xx.sqrt() * self.yy.sqrt())).clamp(-1., 1.))
    }
}

/// A repeatable random half-set split, independent of HKL file ordering.
/// Sort before shuffling so batch and collection direction cannot define a half.
/// Each half uses the arithmetic mean of its raw observations.
fn halves(h: H, r: &[&Reflection]) -> [f64; 2] {
    let mut seed = 0x63060301u64;
    for k in h {
        seed = seed.wrapping_mul(1_000_003).wrapping_add(k as u32 as u64)
    }
    let mut values = r.iter().map(|q| q.i).collect::<Vec<_>>();
    values.sort_unstable_by(f64::total_cmp);
    for i in (1..values.len()).rev() {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        values.swap(i, ((seed >> 32) as usize) % (i + 1));
    }
    let (a, b) = values.split_at(values.len() / 2);
    let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
    let pair = [mean(a), mean(b)];
    if seed & (1 << 52) == 0 {
        pair
    } else {
        [pair[1], pair[0]]
    }
}
#[derive(Default)]
struct Bin {
    measured: usize,
    unique: usize,
    gt: usize,
    intensity: f64,
    sigma: f64,
    ios: f64,
    den: f64,
    dev: f64,
    meas: f64,
    pim: f64,
    cc: Correlation,
    possible: usize,
    found: usize,
}
impl Bin {
    fn add(
        &mut self,
        n: usize,
        merged: &Reflection,
        residual: f64,
        den: f64,
        halves: Option<[f64; 2]>,
    ) {
        self.unique += 1;
        self.measured += n;
        self.intensity += merged.i;
        self.sigma += merged.sig;
        self.ios += merged.i / merged.sig;
        if merged.i > 2. * merged.sig {
            self.gt += 1
        }
        if let Some([x, y]) = halves {
            self.dev += residual;
            self.den += den;
            self.meas += residual * (n as f64 / (n - 1) as f64).sqrt();
            self.pim += residual / ((n - 1) as f64).sqrt();
            self.cc.add(x, y);
        }
    }
    fn write(&self, row: &mut Value) {
        let ratio = |x: f64, d: f64| (d > 0.).then(|| x / d);
        row["merge_count"] = json!(self.measured);
        row["unique"] = json!(self.unique);
        row["unique_gt"] = json!(self.gt);
        row["merged_i_sigma"] = json!(ratio(self.ios, self.unique as f64));
        row["multiple"] = json!(self.cc.pairs);
        row["cc_half"] = json!(self.cc.value());
        row["r_int"] = json!(ratio(self.dev, self.den));
        row["r_meas"] = json!(ratio(self.meas, self.den));
        row["r_pim"] = json!(ratio(self.pim, self.den));
        row["r_sigma"] = json!(ratio(self.sigma, self.intensity));
        row["redundancy"] = json!(ratio(self.measured as f64, self.unique as f64));
        if self.possible > 0 {
            row["laue_counts"] = json!([self.found, self.possible]);
            row["laue_completeness"] = json!(self.found as f64 / self.possible as f64);
        }
    }
}

struct Contribution {
    first: H,
    n: usize,
    deviation: f64,
    d: f64,
    low: f64,
    high: f64,
    mean: f64,
}
pub(super) struct Shells {
    limit: f64,
    bins: [Bin; 10],
    total: Bin,
    worst: Vec<Contribution>,
}
impl Shells {
    pub fn new(limit: f64) -> Self {
        Self {
            limit,
            bins: Default::default(),
            total: Bin::default(),
            worst: vec![],
        }
    }
    pub fn coverage(&mut self, cell: &super::Cell, all: &BTreeSet<H>, seen: &BTreeSet<H>) {
        for &h in all {
            let k = index(self.limit, cell.d(h));
            self.bins[k].possible += 1;
            if seen.contains(&h) {
                self.bins[k].found += 1
            }
        }
    }
    pub fn observe(
        &mut self,
        r: &[&Reflection],
        d: f64,
        merged: &Reflection,
        mean: f64,
        residual: f64,
        den: f64,
    ) {
        let n = r.len();
        let split = (n > 1).then(|| halves(merged.h, r));
        self.bins[index(self.limit, d)].add(n, merged, residual, den, split);
        self.total.add(n, merged, residual, den, split);
        if residual > 0.
            && (self.worst.len() < 12 || self.worst.last().is_some_and(|x| x.deviation < residual))
        {
            let low = r.iter().map(|x| x.i).fold(f64::INFINITY, f64::min);
            let high = r.iter().map(|x| x.i).fold(f64::NEG_INFINITY, f64::max);
            let entry = Contribution {
                first: r[0].h,
                n,
                deviation: residual,
                d,
                low,
                high,
                mean,
            };
            let next = self.worst.partition_point(|x| x.deviation >= residual);
            self.worst.insert(next, entry);
            self.worst.truncate(12);
        }
    }
    pub fn write(&self, stats: &mut Value) {
        for (k, b) in self.bins.iter().enumerate() {
            let row = &mut stats["shells"][k];
            b.write(row);
            row["d_max"] = json!((k > 0).then(|| self.limit / (0.1 * k as f64).cbrt()));
        }
        stats["cc_half"] = json!(self.total.cc.value());
        stats["merged_i_sigma"] =
            json!((self.total.unique > 0).then(|| self.total.ios / self.total.unique as f64));
        stats["merge_count"] = json!(self.total.measured);
        stats["rint_groups"] = json!(
            self.worst
                .iter()
                .map(|x| json!({
                    "hkl":x.first,"d":x.d,"n":x.n,"mean":x.mean,"low":x.low,"high":x.high,
                    "deviation":x.deviation,"share":x.deviation/self.total.dev
                }))
                .collect::<Vec<_>>()
        );
    }
}
