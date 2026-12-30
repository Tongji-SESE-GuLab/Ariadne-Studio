//! Probe-swept cavities and solvent structure factors.
//! References: van der Sluis & Spek (1990), Acta Cryst. A46, 194–201,
//! Spek (2015), Acta Cryst. C71, 9–18. All transforms use +2πihx for F(h).
pub mod record;
use crate::{
    crystal::*,
    density::{self, Grid, fft3, idx, size},
    reflections::Data,
    scattering,
};
use anyhow::{Context, Result, ensure};
pub use record::{Record, active};
use rustfft::num_complex::Complex64 as C;
use serde_json::json;
use std::{collections::BTreeMap, f64::consts::TAU, fmt::Write};

// The smtbx solvent mask uses different C, N and O radii from a
// general-purpose contact analysis. Keep the two radius conventions distinct.
static RADII: std::sync::LazyLock<BTreeMap<String, f64>> = std::sync::LazyLock::new(|| {
    serde_json::from_str(include_str!("../assets/mask_radii.json")).unwrap()
});
fn mask_radius(a: &Atom) -> f64 {
    RADII.get(&a.el).copied().unwrap_or_else(|| a.vdw())
}
fn radii(m: &Model) -> BTreeMap<String, f64> {
    m.atoms
        .iter()
        .filter(|a| !a.is_q())
        .map(|a| (a.el.clone(), mask_radius(a)))
        .collect()
}

fn symmetry_grid(m: &Model, mut dims: [usize; 3]) -> Result<[usize; 3]> {
    let mut divisors = [1; 3];
    for i in 0..3 {
        divisors[i] = (1..=120)
            .find(|&n| {
                m.ops.iter().all(|o| {
                    let d = o.t[i] * n as f64;
                    (d - d.round()).abs() < 1e-6
                })
            })
            .context("无法为平移分量选择相容的周期网格")?;
    }
    for _ in 0..3 {
        for o in &m.ops {
            for i in 0..3 {
                for j in i + 1..3 {
                    if o.r[(i, j)].abs() > 1e-7 || o.r[(j, i)].abs() > 1e-7 {
                        dims[i] = dims[i].max(dims[j]);
                        dims[j] = dims[i];
                        let n = (1..=120)
                            .find(|n| n % divisors[i] == 0 && n % divisors[j] == 0)
                            .context("无相容网格")?;
                        divisors[i] = n;
                        divisors[j] = n;
                    }
                }
            }
        }
    }
    for i in 0..3 {
        dims[i] = (dims[i]..=2048)
            .find(|&n| {
                if n % divisors[i] != 0 {
                    return false;
                }
                let mut t = n / divisors[i];
                for b in [2, 3, 5] {
                    while t % b == 0 {
                        t /= b
                    }
                }
                t == 1
            })
            .context("溶剂网格过密，请增大步长")?;
    }
    size(dims)?;
    Ok(dims)
}

/// Exact discrete dilation by a Cartesian ball even for skew cells.
/// Encode runs along a and add the corresponding intervals on every
/// neighbouring line. Wrapped intervals use a periodic difference array.
pub fn swept(m: &Model, d: [usize; 3], probe: f64, shrink: f64) -> Result<Vec<bool>> {
    ensure!(
        (0.0..=probe).contains(&shrink),
        "回缩半径须在 0 和探针半径之间"
    );
    let clear = density::clearance(m, probe, d, mask_radius)?;
    if shrink == 0. {
        return Ok(clear.into_iter().map(|v| v >= 0.).collect());
    }
    let [a, b, c] = d;
    let step = m.cell.a * M::from_diagonal(&V::from(d.map(|n| 1. / n as f64)));
    let bound = [0, 1, 2].map(|i| (shrink * m.cell.inv.row(i).norm() * d[i] as f64).ceil() as i32);
    ensure!(
        (bound[1] as i64 * 2 + 1) * (bound[2] as i64 * 2 + 1) < 2_000_000,
        "晶胞过度倾斜，回缩半径过大"
    );
    let mut ball = vec![];
    for z in -bound[2]..=bound[2] {
        for y in -bound[1]..=bound[1] {
            let p = step.column(1) * y as f64 + step.column(2) * z as f64;
            let span = shrink * shrink - p.y * p.y - p.z * p.z;
            if span < -1e-12 {
                continue;
            }
            let half = span.max(0.).sqrt() / step[(0, 0)];
            let center = -p.x / step[(0, 0)];
            let lo = (center - half - 1e-9).ceil() as i32;
            let hi = (center + half + 1e-9).floor() as i32;
            if lo <= hi {
                ball.push((y, z, lo, hi))
            }
        }
    }
    let mut diff = vec![0i32; (a + 1) * b * c];
    let mut work = 0usize;
    for z in 0..c {
        for y in 0..b {
            let row = (z * b + y) * a;
            let mut x = 0;
            while x < a {
                if clear[row + x] < 0. {
                    x += 1;
                    continue;
                }
                let first = x;
                while x < a && clear[row + x] >= 0. {
                    x += 1
                }
                work += ball.len();
                ensure!(work <= 300_000_000, "请增大溶剂网格步长");
                for &(dy, dz, lo, hi) in &ball {
                    let j = (y as i32 + dy).rem_euclid(b as i32) as usize;
                    let k = (z as i32 + dz).rem_euclid(c as i32) as usize;
                    let offset = (j + b * k) * (a + 1);
                    let l = (first as i32 + lo).rem_euclid(a as i32) as usize;
                    let r = l + (x - first) + (hi - lo) as usize;
                    if r >= l + a {
                        diff[offset] += 1;
                        diff[offset + a] -= 1
                    } else if r <= a {
                        diff[offset + l] += 1;
                        diff[offset + r] -= 1
                    } else {
                        diff[offset + l] += 1;
                        diff[offset + a] -= 1;
                        diff[offset] += 1;
                        diff[offset + r - a] -= 1
                    }
                }
            }
        }
    }
    let mut result = Vec::with_capacity(a * b * c);
    for line in diff.chunks_exact(a + 1) {
        let mut count = 0;
        for &delta in &line[..a] {
            count += delta;
            result.push(count > 0)
        }
    }
    Ok(result)
}

pub fn geometry(m: &Model, step: f64, probe: f64, shrink: f64) -> Result<Grid> {
    let d = symmetry_grid(m, density::dims_for(m, &[], step)?)?;
    let solvent = swept(m, d, probe, shrink)?;
    let mut info = density::regions(m, d, |j| solvent[j], None)?;
    info["probe"] = json!(probe);
    info["shrink"] = json!(shrink);
    info["step"] = json!(step);
    info["radii"] = json!(radii(m));
    info["units"] = json!("binary");
    info["method"] = json!("probe-swept volume");
    let mut grid = Grid::new(
        "void",
        d,
        solvent.iter().map(|&b| if b { 1. } else { -1. }).collect(),
    )?;
    grid.info = info;
    Ok(grid)
}

/// Sample the rolling-probe support directly on the density grid. This
/// avoids moving the boundary of a binary mask by interpolation.
pub fn integrate(m: &Model, rho: &Grid, probe: f64, shrink: f64) -> Result<serde_json::Value> {
    ensure!(
        m.probe() == crate::radiation::Probe::Xray,
        "空隙电子积分需要 X 射线数据"
    );
    ensure!(
        matches!(rho.kind.as_str(), "difference" | "fcf" | "ccp4"),
        "请先计算差值图"
    );
    let d = rho.dims;
    let inside = swept(m, d, probe, shrink)?;
    let mut data = density::regions(m, d, |j| inside[j], Some(rho))?;
    data["source"] = json!(rho.kind);
    data["probe"] = json!(probe);
    data["shrink"] = json!(shrink);
    data["radii"] = json!(radii(m));
    data["support"] = json!("swept");
    data["units"] = json!("e");
    data["voxel_volume"] = json!(m.cell.volume / rho.values.len() as f64);
    Ok(data)
}

struct Term {
    h: H,
    index: usize,
    fo: f64,
    fc: C,
    fs: C,
}
fn fit(rows: &[Term], eps: f64) -> (f64, f64) {
    let mut observed = 0.;
    let mut predicted = 0.;
    for r in rows {
        observed += r.fo;
        predicted += (r.fc + r.fs * eps).norm()
    }
    let scale = observed / predicted.max(1e-15);
    let residual = rows
        .iter()
        .map(|r| (r.fo - scale * (r.fc + r.fs * eps).norm()).abs())
        .sum::<f64>()
        / observed.max(1e-15);
    (scale, residual)
}
fn factors(m: &Model, data: &Data) -> Result<scattering::Factors> {
    let mut host = m.clone();
    host.cards.retain(|c| crate::io::shelx::key(c) != "ABIN");
    scattering::evaluate(&host, data, true, None)
}
pub fn compute(
    m: &Model,
    data: &Data,
    step: f64,
    probe: f64,
    shrink: f64,
    cycles: usize,
) -> Result<(Grid, String)> {
    ensure!((1..=50).contains(&cycles), "迭代次数应为 1 到 50");
    ensure!(
        m.probe() == crate::radiation::Probe::Xray,
        "电子计数掩膜需要 X 射线衍射数据"
    );
    let f = factors(m, data)?;
    let d = symmetry_grid(
        m,
        density::dims_for(
            m,
            &f.terms().iter().map(|r| r.0.h).collect::<Vec<_>>(),
            step,
        )?,
    )?;
    let solvent = swept(m, d, probe, shrink)?;
    let n = size(d)?;
    let allowed = solvent.iter().filter(|b| **b).count();
    ensure!(allowed > 0, "此探针下没有可用孔隙");
    ensure!(allowed < n, "需要骨架原子确定溶剂掩膜");
    let volume = m.cell.volume;
    let dv = volume / n as f64;
    let mut rows = f
        .terms()
        .iter()
        .map(|(obs, fc)| Term {
            h: obs.h,
            index: idx(d, obs.h),
            fo: obs.i.max(0.).sqrt(),
            fc: *fc,
            fs: C::default(),
        })
        .collect::<Vec<_>>();
    let mut grid = vec![0.; n];
    let mut fft = vec![C::default(); n];
    let mut counts = vec![0u32; n];
    let mut trace = vec![];
    let (mut scale, unmasked_r1) = fit(&rows, 0.);
    let mut eps = 1.;
    ensure!(scale > 0. && scale.is_finite(), "无法确定振幅比例因子");
    for cycle in 1..=cycles {
        fft.fill(C::default());
        counts.fill(0);
        for r in &rows {
            // Estimate the phase from the combined model. For unmeasured
            // coefficients, retain the previous density rather than adding
            // fictitious observations.
            let model = r.fc + r.fs * eps;
            let delta = C::from_polar(r.fo / scale, model.arg()) - r.fc - r.fs;
            for op in &m.ops {
                let t = op.reciprocal(r.h);
                let val = delta * C::from_polar(1., -TAU * v(r.h).dot(&op.t));
                let j = idx(d, t);
                let k = idx(d, t.map(|x| -x));
                fft[j] += val;
                fft[k] += val.conj();
                counts[j] += 1;
                counts[k] += 1
            }
        }
        for (x, &b) in fft.iter_mut().zip(&counts) {
            if b != 0 {
                *x /= b as f64
            }
        }
        fft3(&mut fft, d, false);
        // Restore the unobserved zero-frequency coefficient using the
        // zero-density constraint outside the solvent support.
        let zero = fft
            .iter()
            .zip(&solvent)
            .filter_map(|(x, &s)| s.then_some(x.re))
            .sum::<f64>()
            / (n - allowed) as f64;
        let mut electrons = 0.;
        for j in 0..n {
            if solvent[j] {
                grid[j] += (fft[j].re + zero) / volume
            }
            fft[j] = C::new(grid[j] * dv, 0.);
            electrons += fft[j].re;
        }
        fft3(&mut fft, d, true);
        for row in &mut rows {
            row.fs = fft[row.index]
        }
        let (base_scale, residual) = fit(&rows, 1.);
        // A larger phase-update coefficient can resolve a sign flip on
        // weak centric reflections. The actual mask amplitudes stay unscaled.
        let mut best = (residual, 1., base_scale);
        for i in 1..=5 {
            let factor = 1. + i as f64 / 5.;
            let (s, r) = fit(&rows, factor);
            if r < best.0 {
                best = (r, factor, s)
            }
        }
        eps = best.1;
        scale = best.2;
        trace.push(json!({"cycle":cycle,"electrons":electrons,"r1_all":residual,"scale":base_scale,"phase_factor":eps}));
    }
    let mut out = Grid::new("mask", d, grid.into_iter().map(|x| x as f32).collect())?;
    let mut report = density::regions(m, d, |j| solvent[j], Some(&out))?;
    report["support"] = json!("swept");
    report["probe"] = json!(probe);
    report["step"] = json!(step);
    report["shrink"] = json!(shrink);
    report["radii"] = json!(radii(m));
    report["source"] = json!("mask");
    report["units"] = json!("e");
    report["iterations"] = json!(trace);
    report["voxel_volume"] = json!(dv);
    report["initial_r1_all"] = json!(unmasked_r1);
    out.info = json!({"iterations":trace,"method":"phase recycling on probe-swept solvent support","units":"e/Å³","integral":report,
        "electrons":report["electrons"],"void":{"volume":report["volume"],"fraction":report["fraction"],"probe":probe,
        "step":step,"shrink":shrink,"component_count":report["component_count"],"components":report["components"]}});
    let mut partial = BTreeMap::new();
    for r in &rows {
        partial.insert(r.h, r.fs);
    }
    let mut fab = String::new();
    for ([h, k, l], x) in partial {
        writeln!(fab, "{h} {k} {l} {:.6} {:.6}", x.re, x.im)?
    }
    fab.push_str("0 0 0 0.0 0.0\n");
    Ok((out, fab))
}
