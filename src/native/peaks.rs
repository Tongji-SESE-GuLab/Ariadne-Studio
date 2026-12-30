//! Joint peak, multiplicity, element and occupancy assignment for a small ASU.
//! Fit the strength of the maxima under the exact UNIT budget in the whole
//! cell. A half site costs half its orbit, even on a special position.
use super::{Composition, Grid, special};
use crate::crystal::*;
use anyhow::{Result, ensure};

struct Spot {
    p: V,
    height: f64,
    mult: usize,
    overlap: bool,
}

fn gcd(mut a: usize, mut b: usize) -> usize {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}

pub(super) fn eligible(m: &Model, c: &Composition) -> bool {
    let n = c.n.div_ceil(m.ops.len());
    n <= 56 && c.elements.len() <= 5 && c.elements.iter().all(|(el, _)| ELEMENTS[el].z <= 17)
}

pub(super) fn assign(base: &Model, g: &Grid, c: &Composition) -> Result<Model> {
    let mut m = base.clone();
    ensure!(
        base.atoms.is_empty() && eligible(base, c),
        "组成超出峰分配范围"
    );
    let n = c.n.div_ceil(m.ops.len());
    let mut spots: Vec<Spot> = vec![];
    for candidate in g.extrema(&m, n * 2 + 8, 0.54) {
        if candidate.value < 1.85 * g.sigma {
            continue;
        }
        let p = special(&m, candidate.p, 0.45);
        let orbit = m.orbit(p);
        if spots
            .iter()
            .any(|s| orbit.iter().any(|(_, q)| m.cell.closest(q - s.p).2 < 0.55))
        {
            continue;
        }
        let overlap = orbit.iter().any(|(i, q)| {
            orbit
                .iter()
                .any(|(j, r)| i < j && m.cell.closest(q - r).2 < 1.04)
        });
        spots.push(Spot {
            p,
            height: candidate.value / g.sigma,
            mult: orbit.len(),
            overlap,
        });
    }
    ensure!(!spots.is_empty(), "未找到候选密度峰");
    // Mixed-radix state. Count in half-atom units to avoid rounding an odd
    // multiplicity. Each dimension is divided by the common increment.
    let common = spots.iter().map(|s| s.mult).reduce(gcd).unwrap();
    let mut stride = 1;
    let mut axes = vec![];
    for (el, num) in &c.elements {
        let step = gcd(common, num * 2);
        let extent = num * 2 / step + 1;
        axes.push((stride, extent, step, ELEMENTS[el].z as f64));
        stride *= extent;
        ensure!(stride <= 65_536, "组合数超过精确分配范围");
    }
    let mut back = vec![0u8; stride * spots.len()];
    let mut cost = vec![f64::INFINITY; stride];
    let mut best = vec![0; spots.len()];
    let mut factor = spots.iter().take(3).map(|s| s.height).sum::<f64>()
        / (3.min(spots.len()) as f64 * axes[0].3);
    for _ in 0..3 {
        cost.fill(f64::INFINITY);
        cost[0] = 0.;
        back.fill(0);
        for (k, s) in spots.iter().enumerate() {
            let z0 = s.height / factor;
            // An unused peak accounts for a residual of z0². Store only the
            // cost increment, traversing in reverse so each peak is used once.
            for t in (0..stride).rev() {
                let old = cost[t];
                if !old.is_finite() {
                    continue;
                }
                for (j, &(base, extent, step, z)) in axes.iter().enumerate() {
                    for half in 1..=if s.overlap { 1 } else { 2 } {
                        let count = s.mult * half / step;
                        if (t / base) % extent + count >= extent {
                            continue;
                        }
                        let end = t + count * base;
                        let strength = z * half as f64 * 0.5;
                        let penalty = if half == 1 { 0.027 * z * z } else { 0. };
                        let next =
                            old + s.mult as f64 * (strength * (strength - 2. * z0) + penalty);
                        if next < cost[end] {
                            cost[end] = next;
                            back[k * stride + end] = (j * 2 + half) as u8;
                        }
                    }
                }
            }
        }
        let deficit = |t: usize| {
            axes.iter()
                .map(|(base, len, step, z)| {
                    (len - 1 - t / base % len) as f64 * (*step as f64) * 0.5 * z * z
                })
                .sum::<f64>()
        };
        let mut t = cost
            .iter()
            .enumerate()
            .filter(|(_, v)| v.is_finite())
            .map(|(i, v)| (i, *v + deficit(i)))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap()
            .0;
        let mut a = 0.;
        let mut b = 0.;
        for k in (0..spots.len()).rev() {
            let v = back[k * stride + t] as usize;
            best[k] = v;
            if v > 0 {
                let s = &spots[k];
                let (base, _, step, z) = axes[(v - 1) / 2];
                let half = (v - 1) % 2 + 1;
                let strength = z * half as f64 * 0.5;
                a += s.mult as f64 * strength * s.height;
                b += s.mult as f64 * strength * strength;
                t -= s.mult * half / step * base;
            }
        }
        ensure!(b > 0., "没有符合组成的峰");
        if (a / b - factor).abs() < 1e-4 {
            break;
        }
        factor = a / b;
    }
    for (s, v) in spots.into_iter().zip(best) {
        if v == 0 {
            continue;
        }
        let el = &c.elements[(v - 1) / 2].0;
        let mut atom = Atom::new(&m.new_label(el), el, s.p);
        atom.occ = if v % 2 == 1 { 0.5 } else { 1. };
        atom.u = 0.04;
        m.atoms.push(atom);
    }
    Ok(m)
}
