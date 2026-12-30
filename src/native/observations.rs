//! Intensity observations may refer to one or several reciprocal indices.
//! A signed HKLF 5 group has one observation, one sigma and one residual.
use super::params::{Point, Vars};
use crate::{
    crystal::*,
    io::shelx,
    reflections::{self, Data, Reflection},
};
use anyhow::{Context, Result, ensure};
use rustfft::num_complex::Complex64 as C;
use serde_json::Value;
use std::{
    collections::{BTreeMap, HashMap},
    f64::consts::TAU,
};

#[derive(Clone)]
pub struct Observation {
    pub row: Reflection,
    pub components: Vec<(usize, H)>,
}
pub struct Observations {
    pub data: Vec<Observation>,
    pub fractions: Vec<f64>,
    pub laws: Vec<M>,
}
pub fn laws(m: &Model, o: &Value) -> Result<Vec<M>> {
    let mut laws = vec![M::identity()];
    if let Some(raw) = o["twin_laws"].as_array() {
        for matrix in raw {
            let a: [[f64; 3]; 3] = serde_json::from_value(matrix.clone())?;
            laws.push(M::from_fn(|i, j| a[i][j]))
        }
    } else if o["controls"] != false
        && let Some(l) = m.cards.iter().find(|q| shelx::key(q) == "TWIN")
    {
        let fields = l.split_whitespace().skip(1).collect::<Vec<_>>();
        let op = if fields.is_empty() {
            -M::identity()
        } else {
            ensure!(fields.len() >= 9, "TWIN 需要九个元素");
            M::from_row_slice(&values(&fields[..9])?)
        };
        let n = fields.get(9).map_or(Ok(2), |x| x.parse::<i32>())?;
        let count = n.unsigned_abs() as usize;
        ensure!(
            (2..=32).contains(&count) && (n > 0 || count % 2 == 0),
            "TWIN 畴数应为 2 至 32，反演复合畴需要负偶数"
        );
        let repeat = if n < 0 { count / 2 } else { count };
        for i in 1..repeat {
            laws.push(laws[i - 1] * op)
        }
        if n < 0 {
            for i in 0..repeat {
                laws.push(-laws[i])
            }
        }
    }
    let g = m.cell.inv * m.cell.inv.transpose();
    for (j, r) in laws.iter().enumerate().skip(1) {
        ensure!(
            r.iter()
                .all(|x| x.abs() <= 100. && (x - x.round()).abs() < 1e-6)
                && (r.determinant().abs() - 1.).abs() < 1e-6,
            "畴 {} 的矩阵不满足整格变换，请导入 HKLF 5",
            j + 1
        );
        ensure!(
            (r.transpose() * g * r - g).norm() < g.norm() * 0.02,
            "第 {} 个孪晶矩阵与晶格度量不符",
            j + 1
        );
        ensure!(
            !laws[..j].iter().any(|prev| (prev - r).norm() < 1e-6),
            "孪晶操作重复"
        );
    }
    Ok(laws)
}
pub fn fractions(m: &Model, o: &Value, count: usize) -> Result<Vec<f64>> {
    let fractions: Vec<f64> = if o["fractions"].is_array() {
        serde_json::from_value(o["fractions"].clone())?
    } else if count > 1
        && o["controls"] != false
        && let Some(line) = m.cards.iter().find(|q| shelx::key(q) == "BASF")
    {
        let c = values(&line.split_whitespace().skip(1).collect::<Vec<_>>())?;
        let mut saved = vec![1. - c.iter().sum::<f64>()];
        saved.extend(c);
        saved
    } else {
        vec![1. / count as f64; count]
    };
    ensure!(
        fractions.len() == count
            && fractions.iter().all(|&x| x >= 0.)
            && (fractions.iter().sum::<f64>() - 1.).abs() < 1e-6,
        "{} 个畴的分数之和应为 1",
        count
    );
    Ok(fractions)
}
impl Observations {
    pub fn new(m: &Model, d: &Data, o: &Value) -> Result<Self> {
        let mut data = vec![];
        let mut laws = vec![];
        let mut count = 0;
        if d.format == 5 {
            ensure!(
                o["same_phase"] == true,
                "联合精修需要确认各衍射畴为同一物相"
            );
            let mut group = vec![];
            let mut excluded = false;
            for r in &d.rows {
                let j = r.batch.unsigned_abs() as usize;
                ensure!((1..=128).contains(&j), "HKLF 5 的分量号必须在 ±1 至 ±128");
                group.push((j - 1, r.h));
                count = count.max(j);
                excluded |= r.excluded || m.omit.contains(&r.h);
                if r.batch > 0 {
                    if !excluded && r.sig > 0. {
                        data.push(Observation {
                            row: *r,
                            components: std::mem::take(&mut group),
                        })
                    }
                    group.clear();
                    excluded = false
                }
            }
            ensure!(group.is_empty(), "HKLF 5 观测组不完整")
        } else {
            laws = self::laws(m, o)?;
            count = laws.len();
            let shelx = reflections::shelx_merge(m, o)?;
            let obs = d.fit_rows(m, shelx, count == 1 && o["merge"] != false);
            for row in obs {
                let components = laws
                    .iter()
                    .enumerate()
                    .map(|(i, r)| (i, (r * v(row.h)).map(|x| x.round() as i32).into()))
                    .collect::<Vec<_>>();
                if components.iter().all(|(_, h)| m.is_absent(*h)) {
                    continue;
                }
                data.push(Observation { row, components })
            }
        }
        ensure!(count > 0 && !data.is_empty(), "没有可用的衍射观测");
        let fractions = fractions(m, o, count)?;
        if let Some(tab) = &m.tsc {
            ensure!(tab.compatible(m), "晶胞或位点已变化，请更新散射表");
            for row in &data {
                for &(_, h) in &row.components {
                    tab.check(m, h)?
                }
            }
        }
        Ok(Self {
            data,
            fractions,
            laws,
        })
    }
}
/// SHELXL reads free-format .fab; some export programs concatenate
/// three I4 and two F8, F10 or F12 fields. Keep the leading padding.
fn fab_record(line: &str) -> Option<(H, C)> {
    let parse = |s: &str| number(&s.trim().replace(['D', 'd'], "E")).ok();
    let read = |xs: &[&str]| -> Option<(H, C)> {
        let h: H = [
            xs.first()?.trim().parse().ok()?,
            xs.get(1)?.trim().parse().ok()?,
            xs.get(2)?.trim().parse().ok()?,
        ];
        if h == [0; 3] {
            return Some((h, C::default()));
        }
        Some((h, C::new(parse(xs.get(3)?)?, parse(xs.get(4)?)?)))
    };
    let raw = line.split(['!', '#']).next()?.trim_end();
    let tokens = raw.split_whitespace().collect::<Vec<_>>();
    if let Some(rec) = read(&tokens) {
        return Some(rec);
    }
    if !raw.is_ascii() || raw.len() <= 12 {
        return None;
    }
    let (h, rest) = raw.split_at(12);
    let mut fields = vec![&h[..4], &h[4..8], &h[8..]];
    fields.extend(rest.split_whitespace());
    if let Some(rec) = read(&fields) {
        return Some(rec);
    }
    if !matches!(rest.len(), 16 | 18 | 20 | 22 | 24 | 26 | 28 | 30 | 32) {
        return None;
    }
    fields.truncate(3);
    let (a, b) = rest.split_at(rest.len() / 2);
    fields.extend([a, b]);
    read(&fields)
}
fn fab_visit(source: &str, mut add: impl FnMut(H, C) -> Result<()>) -> Result<()> {
    let mut count = 0;
    for (i, line) in source.trim_start_matches('\u{feff}').lines().enumerate() {
        let q = line.trim();
        if q.is_empty()
            || q.starts_with(['#', '!'])
            || q.starts_with("REM ")
            || q.starts_with("TITL ")
        {
            continue;
        }
        if count > 0
            && (q.eq_ignore_ascii_case("END") || q.to_ascii_lowercase().starts_with("data_"))
        {
            break;
        }
        let (h, f) = fab_record(line).with_context(|| format!("无法解析 FAB 第 {} 行", i + 1))?;
        if h == [0; 3] {
            break;
        }
        ensure!(
            h.iter().all(|x| x.unsigned_abs() < 1_000_000),
            "FAB 第 {} 行指标过大",
            i + 1
        );
        add(h, f)?;
        count += 1;
    }
    ensure!(count > 0, "FAB 缺少非零指标的结构因子");
    Ok(())
}
/// Change fractional coordinates x' = K⁻ᵀ x + d. Transform only the supplied
/// records, so a round trip does not multiply the size of a symmetry ASU.
/// For an inversion alone keeping h and conjugating F yields the same list.
pub(crate) fn transform_fab(source: &str, k: M, d: V, conjugate: bool) -> Result<String> {
    use std::fmt::Write;
    let mut out = String::with_capacity(source.len());
    fab_visit(source, |h, f| {
        let q = k * v(h);
        ensure!(
            q.iter()
                .all(|x| (x - x.round()).abs() < 1e-6 && x.abs() < 1_000_000.),
            "换轴后的 FAB 含非整数或过大指标"
        );
        let [a, b, c]: H = q.map(|x| x.round() as i32).into();
        let z = if conjugate { f.conj() } else { f } * C::from_polar(1., TAU * q.dot(&d));
        writeln!(out, "{a} {b} {c} {:.13e} {:.13e}", z.re, z.im)?;
        Ok(())
    })?;
    out.push_str("0 0 0 0.0 0.0\n");
    Ok(out)
}
pub(crate) fn solvent(m: &Model, source: &str) -> Result<HashMap<H, C>> {
    let mut coeff = HashMap::new();
    fab_visit(source, |h, f| {
        for op in &m.ops {
            let k = op.reciprocal(h);
            let fc = f * C::from_polar(1., -TAU * crate::crystal::v(h).dot(&op.t));
            coeff.insert(k, fc);
            coeff.insert(k.map(|x| -x), fc.conj());
        }
        Ok(())
    })?;
    Ok(coeff)
}
struct AtomFactor {
    species: usize,
    ops: Vec<usize>,
    column: Option<(usize, C)>,
    normalization: f64,
}
pub struct Kernel<'a> {
    pub model: &'a Model,
    factors: Vec<crate::radiation::Factor>,
    atoms: Vec<AtomFactor>,
    solvent: HashMap<H, C>,
}
impl<'a> Kernel<'a> {
    pub fn new(m: &'a Model, fab: Option<&str>) -> Result<Self> {
        let mut atoms = vec![];
        let mut factors = vec![];
        let mut map = BTreeMap::new();
        let solvent = if let Some(card) = m.cards.iter().find(|l| shelx::key(l) == "ABIN") {
            let params = values(&card.split_whitespace().skip(1).collect::<Vec<_>>())?;
            ensure!(
                params.iter().all(|x| *x == 0.),
                "含自由变量的 ABIN 请选择 SHELXL"
            );
            solvent(m, fab.context("ABIN 指令需要配套的 FAB 文件")?)?
        } else {
            HashMap::new()
        };
        for a in &m.atoms {
            let key = (
                a.el.clone(),
                m.metadata
                    .get(&format!("dispersion.atom.{}", a.key()))
                    .cloned(),
            );
            let species = if let Some(&j) = map.get(&key) {
                j
            } else {
                let j = factors.len();
                factors.push(crate::radiation::Factor::new(m, &a.el, key.1.as_deref())?);
                map.insert(key, j);
                j
            };
            let column = m.tsc.as_ref().map(|t| t.column(m, a)).transpose()?;
            let orbit = m.orbit(a.p);
            let (ops, normalization) = if column.is_some() {
                // Special positions require averaging over the site group.
                (
                    (0..m.ops.len()).collect(),
                    orbit.len() as f64 / m.ops.len() as f64,
                )
            } else {
                (orbit.into_iter().map(|x| x.0).collect(), 1.)
            };
            atoms.push(AtomFactor {
                species,
                ops,
                column,
                normalization,
            });
        }
        ensure!(!atoms.is_empty(), "精修需要起始原子位置");
        Ok(Self {
            model: m,
            factors,
            atoms,
            solvent,
        })
    }
    pub fn work(&self, n: usize) -> Workspace {
        Workspace {
            table: vec![(0, false); self.model.ops.len()],
            df: vec![C::default(); n],
            f: vec![C::default(); self.factors.len()],
            qr: vec![(V::zeros(), V::zeros(), 0.); self.model.ops.len()],
        }
    }
    pub fn factor(&self, w: &mut Workspace, p: &Point, h: H, var: Option<&Vars>) -> C {
        if var.is_some() {
            w.df.fill(C::default())
        }
        let k = v(h);
        let inv = self.model.cell.inv.transpose();
        let q = inv * k;
        for (x, op) in w.qr.iter_mut().zip(&self.model.ops) {
            let kf = op.r.transpose() * k;
            *x = (kf, inv * kf, TAU * k.dot(&op.t))
        }
        if let Some(tab) = &self.model.tsc {
            for (row, (kf, _, _)) in w.table.iter_mut().zip(&w.qr) {
                let Some(source) = tab.row(kf.map(|v| v.round() as i32).into()) else {
                    return C::new(f64::NAN, f64::NAN);
                };
                *row = source;
            }
        }
        for (sf, coef) in w.f.iter_mut().zip(&self.factors) {
            *sf = coef.at(q.norm_squared() * 0.25)
        }
        let mut sum = self.solvent.get(&h).copied().unwrap_or_default();
        const DW: f64 = -0.5 * TAU * TAU;
        for (i, a) in self.atoms.iter().enumerate() {
            let f = w.f[a.species];
            let dp = p.positions[i];
            let u = p.thermal[i];
            let occ = p.occupancy[i];
            for &op in &a.ops {
                let (kf, qc, offset) = w.qr[op];
                let b = (DW * qc.dot(&(u * qc))).clamp(-90., 30.).exp();
                let form = if let (Some(tab), Some((column, disp))) = (&self.model.tsc, a.column) {
                    (tab.value(w.table[op], column) + disp) * a.normalization
                } else {
                    f
                };
                let amp = form * C::from_polar(b, TAU * kf.dot(&dp) + offset);
                let contribution = amp * occ;
                sum += contribution;
                if let Some(var) = var {
                    let s = &var.sites[i];
                    let ifc = C::new(-contribution.im, contribution.re) * TAU;
                    for (j, v) in &s.xyz {
                        w.df[*j] += ifc * kf.dot(v)
                    }
                    for (j, t) in &s.adp {
                        w.df[*j] += contribution * (DW * qc.dot(&(t * qc)))
                    }
                    for &(j, coeff) in &s.occ {
                        w.df[j] += amp * coeff
                    }
                }
            }
        }
        sum
    }
    /// SWAT attenuates the structure factor, then EXTI acts on its intensity.
    /// The second return value multiplies Fo² to undo primary extinction.
    pub fn corrections(&self, p: &Point, h: H, amplitude: C) -> (C, f64) {
        let bulk = if p.swat[0] == 0. {
            1.
        } else {
            let b = 0.5 * TAU * TAU * self.model.cell.reciprocal(h).norm_squared();
            1. - p.swat[0] * (-b * p.swat[1]).exp()
        };
        let damped = amplitude * bulk;
        let correction = if p.exti == 0. {
            1.
        } else {
            (1. + p.exti * self.extinction_coefficient(h) * damped.norm_sqr())
                .max(1e-8)
                .sqrt()
        };
        (damped, correction)
    }
    fn extinction_coefficient(&self, h: H) -> f64 {
        let wave = self.model.wavelength;
        let s = 0.5 * wave / self.model.cell.d(h);
        if s >= 1. {
            0.
        } else {
            0.001 * wave.powi(3) / (2. * s * (1. - s * s).sqrt()).max(1e-6)
        }
    }
    pub fn predict(
        &self,
        w: &mut Workspace,
        p: &Point,
        obs: &Observation,
        mut deriv: Option<(&Vars, &mut [f64])>,
    ) -> f64 {
        let mut total = 0.;
        for &(domain, h) in &obs.components {
            let f = self.factor(w, p, h, deriv.as_ref().map(|(vars, _)| *vars));
            let scale = p.k * p.fractions[domain];
            if deriv.is_none() {
                let (damped, correction) = self.corrections(p, h, f);
                total += scale * damped.norm_sqr() / correction;
                continue;
            }
            let (b, exp) =
                if p.swat[0] != 0. || deriv.as_ref().is_some_and(|(v, _)| v.swat.is_some()) {
                    let b = 0.5 * TAU * TAU * self.model.cell.reciprocal(h).norm_squared();
                    (b, (-b * p.swat[1]).exp())
                } else {
                    (0., 0.)
                };
            let bulk = 1. - p.swat[0] * exp;
            let f2 = f.norm_sqr() * bulk * bulk;
            let extinction =
                if p.exti != 0. || deriv.as_ref().is_some_and(|(v, _)| v.exti.is_some()) {
                    self.extinction_coefficient(h)
                } else {
                    0.
                };
            let v = p.exti * extinction * f2;
            let u = (1. + v).max(1e-8).sqrt();
            let y = f2 / u;
            total += scale * y;
            if let Some((var, dx)) = deriv.as_mut() {
                let factor = 2. * scale * (1. + 0.5 * v) / u.powi(3);
                for (v, c) in dx.iter_mut().zip(&w.df) {
                    *v += factor * bulk * bulk * (c.re * f.re + c.im * f.im)
                }
                if let Some([g, disp]) = var.swat {
                    let t = factor * f.norm_sqr() * bulk * exp;
                    dx[g] -= t;
                    dx[disp] += t * p.swat[0] * b;
                }
                if let Some(j) = var.exti {
                    dx[j] -= 0.5 * scale * extinction * y * y / u
                }
                for &(j, d) in &var.domains {
                    if d == domain {
                        dx[j] += p.k * y
                    } else if domain == 0 {
                        dx[j] -= p.k * y
                    }
                }
            }
        }
        if let Some((_, dx)) = deriv {
            dx[0] = total
        }
        total
    }
}
pub struct Workspace {
    table: Vec<(usize, bool)>,
    df: Vec<C>,
    f: Vec<C>,
    qr: Vec<(V, V, f64)>,
}

#[test]
fn fixed_and_free_fab() {
    let m = Model::new(
        "P1",
        Cell::new([7., 8., 9., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    let raw = "REM masking\n   1-234   6-12.3456-11.3345\n2 -2 3 1.11D+1 -1.3 ! notes\n0 0 0 0 0\ndata_summary\n_misc 3\n";
    let r = solvent(&m, raw).unwrap();
    assert_eq!(r.len(), 4);
    assert_eq!(r[&[-1, 234, -6]], C::new(-12.3456, 11.3345));
    assert_eq!(r[&[2, -2, 3]], C::new(11.1, -1.3));
    assert!(solvent(&m, "1 2 3 1 2\nwrong").is_err());
}
