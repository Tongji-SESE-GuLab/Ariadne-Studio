//! Periodic real-space maps, indexed with x fastest. Signed coefficients are
//! symmetrised in reciprocal space before imposing Hermitian symmetry.
use crate::{
    crystal::*,
    geometry::unit_sites,
    reflections::{Data, merge},
    scattering,
};
use anyhow::{Result, bail, ensure};
use rustfft::{FftPlanner, num_complex::Complex64 as C};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{collections::VecDeque, f64::consts::TAU};
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Peak {
    pub p: V,
    pub value: f64,
    pub rank: usize,
}
#[derive(Clone, Debug, Serialize)]
pub struct Grid {
    pub kind: String,
    pub dims: [usize; 3],
    pub min: f64,
    pub max: f64,
    pub mean: f64,
    pub sigma: f64,
    pub peaks: Vec<Peak>,
    pub scale: Option<f64>,
    pub info: Value,
    #[serde(skip)]
    pub values: Vec<f32>,
}
pub fn size(d: [usize; 3]) -> Result<usize> {
    ensure!(d.iter().all(|&n| (2..=2048).contains(&n)), "网格范围无效");
    let n = d.iter().product();
    ensure!(n <= 12_000_000, "网格超过 1200 万点，请降低精度");
    Ok(n)
}
pub fn idx(d: [usize; 3], h: H) -> usize {
    let [x, y, z] = [0, 1, 2].map(|i| h[i].rem_euclid(d[i] as i32) as usize);
    (z * d[1] + y) * d[0] + x
}
pub fn coord(d: [usize; 3], n: usize) -> H {
    [
        (n % d[0]) as i32,
        ((n / d[0]) % d[1]) as i32,
        (n / (d[0] * d[1])) as i32,
    ]
}
pub fn frac(d: [usize; 3], n: usize) -> V {
    v(coord(d, n)).component_div(&V::from(d.map(|x| x as f64)))
}
pub fn fft3(f: &mut [C], dims: [usize; 3], inverse: bool) {
    let mut planner = FftPlanner::new();
    let [x, y, z] = dims;
    for (axis, len) in dims.into_iter().enumerate() {
        let fft = if inverse {
            planner.plan_fft_inverse(len)
        } else {
            planner.plan_fft_forward(len)
        };
        let mut scratch = vec![C::default(); fft.get_inplace_scratch_len()];
        if axis == 0 {
            fft.process_with_scratch(f, &mut scratch);
            continue;
        }
        let mut buf = vec![C::default(); len];
        let step = if axis == 1 { x } else { x * y };
        for plane in 0..if axis == 1 { z } else { 1 } {
            for i in 0..step {
                let off = plane * x * y + i;
                for j in 0..len {
                    buf[j] = f[off + j * step]
                }
                fft.process_with_scratch(&mut buf, &mut scratch);
                for j in 0..len {
                    f[off + j * step] = buf[j]
                }
            }
        }
    }
}
pub fn dims_for(m: &Model, hkl: &[H], step: f64) -> Result<[usize; 3]> {
    ensure!((0.08..=2.).contains(&step), "网格步长须在 0.08 到 2 Å 之间");
    let mut d = [0, 1, 2].map(|k| (m.cell.params[k] / step).ceil().max(8.) as usize);
    for h in hkl {
        for o in &m.ops {
            let k = o.reciprocal(*h);
            for j in 0..3 {
                d[j] = d[j].max(2 * k[j].unsigned_abs() as usize + 2)
            }
        }
    }
    for x in &mut d {
        while *x <= 2048 && !smooth(*x) {
            *x += 1
        }
    }
    size(d)?;
    Ok(d)
}
fn smooth(mut n: usize) -> bool {
    for x in [2, 3, 5] {
        while n % x == 0 {
            n /= x
        }
    }
    n == 1
}
impl Grid {
    pub fn new(kind: &str, dims: [usize; 3], values: Vec<f32>) -> Result<Self> {
        ensure!(
            size(dims)? == values.len() && values.iter().all(|x| x.is_finite()),
            "网格大小或数值无效"
        );
        let count = values.len() as f64;
        let min = values.iter().copied().fold(f32::INFINITY, f32::min) as f64;
        let max = values.iter().copied().fold(f32::NEG_INFINITY, f32::max) as f64;
        let mean = values.iter().map(|x| *x as f64).sum::<f64>() / count;
        let sigma = (values
            .iter()
            .map(|x| (*x as f64 - mean).powi(2))
            .sum::<f64>()
            / count)
            .sqrt();
        Ok(Self {
            kind: kind.into(),
            dims,
            min,
            max,
            mean,
            sigma,
            peaks: vec![],
            scale: None,
            info: Value::Null,
            values,
        })
    }
    pub fn sample(&self, p: V) -> f64 {
        let u = p.component_mul(&V::from(self.dims.map(|x| x as f64)));
        let a = u.map(|x| x.floor());
        let q = u - a;
        let mut result = 0.;
        for i in 0..8 {
            let mut wt = 1.;
            let h = [0, 1, 2].map(|j| {
                let k = (i >> j) & 1;
                wt *= if k == 1 { q[j] } else { 1. - q[j] };
                a[j] as i32 + k
            });
            result += wt * self.values[idx(self.dims, h)] as f64
        }
        result
    }
    pub fn extrema(&self, m: &Model, count: usize, separation: f64) -> Vec<Peak> {
        let d = self.dims;
        let mut peaks = vec![];
        for (n, &val) in self.values.iter().enumerate() {
            let y = val as f64 - self.mean;
            if y.abs() < 1.0 * self.sigma || y == 0. {
                continue;
            }
            let [x, y0, z] = coord(d, n);
            let sign = y.signum();
            let mut local = true;
            'check: for k in z - 1..=z + 1 {
                for j in y0 - 1..=y0 + 1 {
                    for i in x - 1..=x + 1 {
                        if (self.values[idx(d, [i, j, k])] - val) as f64 * sign > 0. {
                            local = false;
                            break 'check;
                        }
                    }
                }
            }
            if local {
                let mut p = frac(d, n);
                let mut value = val as f64;
                for ax in 0..3 {
                    let mut h = [x, y0, z];
                    h[ax] -= 1;
                    let a = self.values[idx(d, h)] as f64;
                    h[ax] += 2;
                    let c = self.values[idx(d, h)] as f64;
                    let den = a + c - 2. * val as f64;
                    if den.abs() > 1e-9 {
                        let offset = ((a - c) / (2. * den)).clamp(-0.5, 0.5);
                        p[ax] += offset / d[ax] as f64;
                        value += 0.25 * (c - a) * offset
                    }
                }
                peaks.push(Peak {
                    p: wrap(p),
                    value,
                    rank: 0,
                })
            }
        }
        peaks.sort_by(|a, b| b.value.abs().total_cmp(&a.value.abs()));
        let mut out: Vec<Peak> = vec![];
        let mut counts = [0usize; 2];
        for mut a in peaks.into_iter().take(10000) {
            let sign = (a.value < 0.) as usize;
            if counts[sign] >= count {
                continue;
            }
            if out.iter().any(|b| {
                a.value * b.value > 0.
                    && m.ops
                        .iter()
                        .any(|o| m.cell.closest(o.apply(a.p) - b.p).2 < separation)
            }) {
                continue;
            }
            counts[sign] += 1;
            a.rank = counts[sign];
            out.push(a);
            if counts.iter().all(|x| *x == count) {
                break;
            }
        }
        out
    }
    pub fn ccp4(&self, m: &Model) -> Vec<u8> {
        let mut head = [0i32; 256];
        for j in 0..3 {
            head[j] = self.dims[j] as i32;
            head[j + 7] = head[j];
            head[j + 16] = j as i32 + 1
        }
        head[3] = 2;
        for (j, v) in m.cell.params.iter().enumerate() {
            head[10 + j] = (*v as f32).to_bits() as i32
        }
        for (j, x) in [self.min, self.max, self.mean].iter().enumerate() {
            head[19 + j] = (*x as f32).to_bits() as i32
        }
        head[22] = match_group(&m.ops).map(|x| x.no as i32).unwrap_or(1);
        head[52] = i32::from_le_bytes(*b"MAP ");
        head[53] = 0x4144;
        head[54] = (self.sigma as f32).to_bits() as i32;
        head[55] = 1;
        let mut out = head
            .iter()
            .flat_map(|k| k.to_le_bytes())
            .collect::<Vec<_>>();
        let label = format!("Ariadne Studio {}", self.kind);
        let n = label.len().min(79);
        out[224..224 + n].copy_from_slice(&label.as_bytes()[..n]);
        out.extend(self.values.iter().flat_map(|v| v.to_le_bytes()));
        out
    }
    pub fn from_ccp4(m: &Model, raw: &[u8]) -> Result<Self> {
        ensure!(
            raw.len() >= 1024 && &raw[208..212] == b"MAP ",
            "需要 CCP4/MRC 文件"
        );
        let int = |k: usize| i32::from_le_bytes(raw[k * 4..k * 4 + 4].try_into().unwrap());
        ensure!(int(3) == 2 && int(23) >= 0, "只支持小端模式 2 浮点网格");
        let dims = [7, 8, 9].map(|k| int(k) as usize);
        let n = size(dims)?;
        let axes = [16, 17, 18].map(|k| int(k).wrapping_sub(1) as usize);
        let mut check = axes;
        check.sort();
        ensure!(check == [0, 1, 2], "CCP4 轴顺序无效");
        let shape = [0, 1, 2].map(|i| int(i) as usize);
        ensure!(
            axes.iter().enumerate().all(|(i, &a)| dims[a] == shape[i]),
            "需要覆盖完整晶胞的地图"
        );
        for k in 0..6 {
            let p = f32::from_bits(int(k + 10) as u32) as f64;
            ensure!((p - m.cell.params[k]).abs() < 0.02, "地图晶胞与结构不一致")
        }
        let offset = 1024 + int(23) as usize;
        ensure!(raw.len() >= offset + n * 4, "CCP4 文件截断");
        let mut values = vec![0.; n];
        for k in 0..n {
            let c = coord(shape, k);
            let mut p = [0; 3];
            for a in 0..3 {
                p[axes[a]] = c[a].wrapping_add(int(4 + a))
            }
            values[idx(dims, p)] =
                f32::from_le_bytes(raw[offset + k * 4..offset + k * 4 + 4].try_into().unwrap());
        }
        Self::new("ccp4", dims, values)
    }
}
pub fn fourier(m: &Model, data: &Data, kind: &str, step: f64) -> Result<Grid> {
    synthesis(m, data, kind, step, None)
}
pub fn synthesis(m: &Model, data: &Data, kind: &str, step: f64, fab: Option<&str>) -> Result<Grid> {
    let mut treatment = None;
    let kind = match kind {
        "diff" | "fo-fc" | "dif" => "difference",
        "pat" => "patterson",
        "2fofc" => "2fo-fc",
        s => s,
    };
    let (rows, scale, origin) = if kind == "patterson" {
        ensure!(
            data.format != 5,
            "Patterson 图请先用 hklsplit 或 detwin 选择单畴反射"
        );
        let r = merge(m, &data.usable(m), true);
        (
            r.rows
                .into_iter()
                .map(|r| (r, C::new(1., 0.)))
                .collect::<Vec<_>>(),
            1.,
            "observed",
        )
    } else if kind == "fcf" || kind == "fcf-fo" || kind == "fcf-2fo" {
        let r = data
            .rows
            .iter()
            .filter(|r| r.fc.is_some() && r.phase.is_some() && !r.excluded)
            .map(|r| {
                (
                    *r,
                    C::from_polar(r.fc.unwrap(), r.phase.unwrap().to_radians()),
                )
            })
            .collect();
        (r, 1., "FCF")
    } else {
        let f = scattering::evaluate(m, data, true, fab)?;
        let scale = f.scale;
        treatment = Some(f.treatment.clone());
        (f.into_terms(), scale, "model")
    };
    ensure!(!rows.is_empty(), "需要有相位和 Fc 的反射数据");
    let d = dims_for(m, &rows.iter().map(|r| r.0.h).collect::<Vec<_>>(), step)?;
    let n = size(d)?;
    let mut fft = vec![C::default(); n];
    let mut counts = vec![0u32; n];
    for (r, fc) in &rows {
        let fo = (r.i.max(0.) / scale).sqrt();
        let amp = match kind {
            "fo" | "fcf-fo" => fo,
            "fc" => fc.norm(),
            "2fo-fc" | "fcf-2fo" => 2. * fo - fc.norm(),
            "difference" | "fcf" => fo - fc.norm(),
            "patterson" => r.i,
            _ => bail!("未知的傅里叶图 {kind}"),
        };
        let sf = C::from_polar(amp, fc.arg());
        for o in &m.ops {
            let k = o.reciprocal(r.h);
            let z = if kind == "patterson" {
                sf
            } else {
                sf * C::from_polar(1., -TAU * v(r.h).dot(&o.t))
            };
            for (h, f) in [(k, z), (k.map(|x| -x), z.conj())] {
                let j = idx(d, h);
                fft[j] += f;
                counts[j] += 1;
            }
        }
    }
    let unique = counts.iter().filter(|n| **n > 0).count();
    for (f, k) in fft.iter_mut().zip(counts) {
        if k > 0 {
            *f /= k as f64
        }
    }
    fft3(&mut fft, d, false);
    let mut grid = Grid::new(
        kind,
        d,
        fft.into_iter()
            .map(|x| (x.re / m.cell.volume) as f32)
            .collect(),
    )?;
    grid.peaks = grid.extrema(m, 24, 0.55);
    grid.scale = Some(scale);
    grid.info = json!({"source":origin,"step":step,"treatment":treatment,"reflections":rows.len(),"fourier_terms":unique,"units":if kind=="patterson"{"I/Å³"}else{m.probe().units()}});
    Ok(grid)
}
/// Signed clearance to the union of inflated van der Waals spheres.
/// Flood-fill periodic components while tracking winding vectors.
pub fn voids(m: &Model, probe: f64, step: f64) -> Result<Grid> {
    ensure!(
        (0.0..=5.).contains(&probe) && (0.08..=2.).contains(&step),
        "探针或网格步长无效"
    );
    let d = [0, 1, 2].map(|k| (m.cell.params[k] / step).ceil().max(4.) as usize);
    let values = clearance(m, probe, d, Atom::vdw)?;
    let mut info = regions(m, d, |j| values[j] >= 0., None)?;
    info["probe"] = json!(probe);
    info["step"] = json!(step);
    info["units"] = json!("Å");
    info["clip"] = json!(1.);
    let mut g = Grid::new("void", d, values)?;
    g.info = info;
    Ok(g)
}
pub(crate) fn clearance(
    m: &Model,
    probe: f64,
    d: [usize; 3],
    radius: impl Fn(&Atom) -> f64,
) -> Result<Vec<f32>> {
    ensure!((0.0..=5.).contains(&probe), "探针半径须在 0 到 5 Å 之间");
    let n = size(d)?;
    let mut values = vec![1f32; n];
    let dim = V::from(d.map(|i| i as f64));
    let sites = unit_sites(m);
    ensure!(!sites.is_empty(), "需要原子模型");
    let mut budget = 0u64;
    for a in sites {
        let x = &m.atoms[a.site];
        if x.occ <= 0. {
            continue;
        }
        let rad = radius(x) + probe;
        let b = V::from_fn(|k, _| m.cell.inv.row(k).norm() * (rad + 1.));
        let lo = (a.frac - b).component_mul(&dim).map(|x| x.floor() as i32);
        let hi = (a.frac + b).component_mul(&dim).map(|x| x.ceil() as i32);
        budget = budget.saturating_add(
            (hi - lo + Vector3i::repeat(1))
                .iter()
                .map(|&x| x as u64)
                .product::<u64>(),
        );
        ensure!(budget < 350_000_000, "孔隙网格过密，请增加步长");
        for i in lo.x..=hi.x {
            for j in lo.y..=hi.y {
                for k in lo.z..=hi.z {
                    let p = [i, j, k];
                    let t = idx(d, p);
                    let delta = m.cell.a * (v(p).component_div(&dim) - a.frac);
                    values[t] = values[t].min((delta.norm() - rad) as f32);
                }
            }
        }
    }
    Ok(values)
}
#[derive(Default)]
struct Region {
    count: usize,
    axes: [bool; 3],
    dimension: usize,
    point: usize,
    sum: V,
    pos: f64,
    neg: f64,
    max: Option<(usize, f64)>,
    min: Option<(usize, f64)>,
}
pub(crate) fn regions(
    m: &Model,
    d: [usize; 3],
    inside: impl Fn(usize) -> bool,
    rho: Option<&Grid>,
) -> Result<Value> {
    let n = size(d)?;
    let voxel = m.cell.volume / n as f64;
    let mut components = vec![];
    let mut visit = vec![None::<H>; n];
    let mut free = 0usize;
    let mut positive = 0.;
    let mut negative = 0.;
    for i in 0..n {
        if visit[i].is_some() || !inside(i) {
            continue;
        }
        let mut q = VecDeque::from([i]);
        let mut r = Region {
            point: i,
            ..Default::default()
        };
        let mut basis = vec![];
        visit[i] = Some(coord(d, i));
        while let Some(j) = q.pop_front() {
            r.count += 1;
            let current = visit[j].unwrap();
            r.sum += v(current);
            if let Some(grid) = rho {
                let value = grid.values[j] as f64;
                r.pos += value.max(0.) * voxel;
                r.neg += value.min(0.) * voxel;
                if r.max.is_none_or(|(_, v)| v < value) {
                    r.max = Some((j, value))
                }
                if r.min.is_none_or(|(_, v)| v > value) {
                    r.min = Some((j, value))
                }
            }
            for k in 0..3 {
                for s in [-1, 1] {
                    let mut dest = current;
                    dest[k] += s;
                    let l = idx(d, dest);
                    if !inside(l) {
                        continue;
                    }
                    if let Some(old) = visit[l] {
                        let w =
                            std::array::from_fn::<_, 3, _>(|a| (old[a] - dest[a]) / d[a] as i32);
                        for a in 0..3 {
                            if w[a] != 0 {
                                r.axes[a] = true
                            }
                        }
                        if w != [0; 3] && basis.len() < 3 {
                            let mut x = v(w);
                            for b in &basis {
                                x -= x.dot(b) * b
                            }
                            if x.norm() > 1e-6 {
                                basis.push(x.normalize())
                            }
                        }
                    } else {
                        visit[l] = Some(dest);
                        q.push_back(l)
                    }
                }
            }
        }
        free += r.count;
        positive += r.pos;
        negative += r.neg;
        r.dimension = basis.len();
        ensure!(
            components.len() < 500000,
            "网格含过多孤立小区域，请核对探针半径与步长"
        );
        components.push(r);
    }
    components.sort_by_key(|x| std::cmp::Reverse(x.count));
    let rows=components.iter().take(if rho.is_some(){2000}else{200}).enumerate().map(|(i,r)|{
        let mut data=json!({"region":i+1,"points":r.count,"volume":r.count as f64*voxel,"axes":r.axes,"dimension":r.dimension,"point":frac(d,r.point)});
        if r.dimension==0{data["centroid"]=json!(wrap(r.sum.component_div(&V::from(d.map(|v|v as f64)))/r.count as f64))}
        if let (Some((imax,hi)),Some((imin,lo)))=(r.max,r.min){
            data["electrons"]=json!(r.pos+r.neg);data["positive"]=json!(r.pos);data["negative"]=json!(r.neg);
            data["peak"]=json!(hi);data["hole"]=json!(lo);data["peak_frac"]=json!(frac(d,imax));data["hole_frac"]=json!(frac(d,imin));
        }
        data
    }).collect::<Vec<_>>();
    let mut info = json!({"fraction":free as f64/n as f64,"volume":free as f64*voxel,"component_count":components.len(),"components":rows});
    if rho.is_some() {
        info["electrons"] = json!(positive + negative);
        info["positive"] = json!(positive);
        info["negative"] = json!(negative);
        info["kind"] = json!("void-electrons");
        info["dims"] = json!(d);
    }
    Ok(info)
}
/// Integrate on the Fourier grid itself to avoid interpolation of narrow extrema.
/// The same sampled mask is used for the iterative solvent correction.
pub fn integrated(m: &Model, void: &Grid, rho: &Grid) -> Result<Value> {
    ensure!(
        void.kind == "void" && m.probe() == crate::radiation::Probe::Xray,
        "空隙电子积分需要 X 射线数据及空隙网格"
    );
    ensure!(
        matches!(rho.kind.as_str(), "difference" | "fcf" | "mask" | "ccp4"),
        "请先计算差值图或溶剂掩膜"
    );
    let d = rho.dims;
    let inside = (0..size(d)?)
        .map(|j| void.sample(frac(d, j)) > 0.)
        .collect::<Vec<_>>();
    let mut data = regions(m, d, |i| inside[i], Some(rho))?;
    data["support"] = json!("center");
    data["source"] = json!(rho.kind);
    data["probe"] = void.info["probe"].clone();
    data["step"] = void.info["step"].clone();
    data["units"] = json!("e");
    data["voxel_volume"] = json!(m.cell.volume / rho.values.len() as f64);
    Ok(data)
}
type Vector3i = nalgebra::Vector3<i32>;
pub fn mask(
    m: &Model,
    data: &Data,
    step: f64,
    probe: f64,
    cycles: usize,
) -> Result<(Grid, String)> {
    crate::solvent::compute(m, data, step, probe, probe, cycles)
}
