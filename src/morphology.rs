//! Indexed macroscopic faces. The outward normal is A^-T h, while the fourth
//! CRS field is a distance from the crystal centre, independent of d_hkl.
use crate::{crystal::*, edit::Answer, io::instrument};
use anyhow::{Context, Result, bail, ensure};
use serde::Serialize;
use serde_json::json;
use std::collections::BTreeMap;

#[derive(Clone, Debug, Serialize)]
pub struct Facet {
    pub hkl: H,
    pub normal: V,
    pub offset: f64,
    pub spacing: f64,
    pub area: f64,
    pub center: V,
    pub vertices: Vec<V>,
}
#[derive(Debug, Serialize)]
pub struct Habit {
    pub faces: Vec<Facet>,
    pub area: f64,
    pub volume: f64,
    pub centroid: V,
    pub extent: V,
    pub inactive: Vec<H>,
}
fn gcd(mut n: u32, mut m: u32) -> u32 {
    while m > 0 {
        (n, m) = (m, n % m)
    }
    n
}
fn primitive(h: H) -> H {
    let g = h.iter().fold(0, |k, v| gcd(k, v.unsigned_abs())).max(1);
    h.map(|v| v / g as i32)
}
fn check(h: H, d: f64) -> Result<()> {
    ensure!(
        h != [0; 3]
            && h.iter().all(|v| v.unsigned_abs() < 1_000_000)
            && d.is_finite()
            && (1e-12..1e12).contains(&d),
        "晶面指数应为非零三元组，距离应为正"
    );
    Ok(())
}
pub fn reindex(m: &mut Model, k: M) -> Result<()> {
    let mut entries = instrument::faces(m)?;
    if entries.is_empty() {
        return Ok(());
    }
    for (h, d) in &mut entries {
        check(*h, *d)?;
        let q = k * v(*h);
        *h = (1..=48)
            .find_map(|n| {
                let t = q * n as f64;
                t.iter()
                    .all(|x| x.abs() < 1e6 && (x - x.round()).abs() < 1e-7)
                    .then(|| t.map(|x| x.round() as i32).into())
            })
            .context("晶面法向量无法换算为整数指数")?;
        check(*h, *d)?
    }
    m.metadata
        .insert("crs.faces".into(), serde_json::to_string(&entries)?);
    Ok(())
}
/// Sutherland-Hodgman clipping of the current polygon by a half-space.
fn clip(poly: &[V], normal: V, d: f64, eps: f64) -> Vec<V> {
    let mut out = Vec::with_capacity(poly.len() + 1);
    let Some(mut a) = poly.last().copied() else {
        return out;
    };
    let mut da = normal.dot(&a) - d;
    let mut add = |v: V| {
        if out.last().is_none_or(|p: &V| (v - p).norm() > eps) {
            out.push(v)
        }
    };
    for &b in poly {
        let db = normal.dot(&b) - d;
        if (da < -eps && db > eps) || (da > eps && db < -eps) {
            add(a + (b - a) * (da / (da - db)))
        }
        if db <= eps {
            add(b)
        }
        a = b;
        da = db;
    }
    if out.len() > 1 && (out[0] - out.last().unwrap()).norm() <= eps {
        out.pop();
    }
    out
}

pub fn build(m: &Model, raw: &[(H, f64)], sym: bool) -> Result<Habit> {
    ensure!(
        !raw.is_empty() && raw.len() <= 1024,
        "请给出 1–1024 条晶面记录，格式为 h k l 距离"
    );
    let mut planes = BTreeMap::<H, (H, f64)>::new();
    let mut inactive = vec![];
    for &(h, d) in raw {
        check(h, d)?;
        let mut insert = |index: H| -> Result<()> {
            check(index, d)?;
            let key = primitive(index);
            if let Some(&(old, dist)) = planes.get(&key) {
                if d >= dist {
                    if d > dist {
                        inactive.push(index)
                    }
                    return Ok(());
                }
                inactive.push(old)
            }
            planes.insert(key, (index, d));
            ensure!(planes.len() <= 1024, "对称展开后超过 1024 个独立方向");
            Ok(())
        };
        insert(h)?;
        if sym {
            for op in &m.ops {
                insert(op.reciprocal(h))?
            }
        }
    }
    let planes = planes
        .into_values()
        .map(|(h, d)| (h, d, m.cell.reciprocal(h).normalize()))
        .collect::<Vec<_>>();
    ensure!(
        planes.len() >= 4,
        "晶面未能围合。请补充相反方向的晶面，或用 -sym 展开等价面"
    );
    let scale = planes.iter().map(|q| q.1).fold(0., f64::max);
    let eps = scale * 1e-9;
    // The seed is expanded until no artificial edge remains. An unbounded
    // intersection must touch the seed on at least one non-redundant plane.
    let mut faces = vec![];
    let mut volume = 0.;
    let mut area = 0.;
    let mut center = V::zeros();
    let mut lo = V::zeros();
    let mut hi = V::zeros();
    for &(h, d, n) in &planes {
        let axis = if n.z.abs() < 0.75 { V::z() } else { V::x() };
        let u = n.cross(&axis).normalize();
        let w = n.cross(&u);
        let mut poly = Vec::new();
        for mult in [8., 1024., 1e6] {
            let r = scale * mult;
            let p = n * d;
            poly = vec![
                p - r * (u + w),
                p + r * (u - w),
                p + r * (u + w),
                p + r * (w - u),
            ];
            for &(h2, d2, n2) in &planes {
                if h2 == h {
                    continue;
                }
                poly = clip(&poly, n2, d2, eps);
                if poly.len() < 3 {
                    break;
                }
            }
            if poly.len() < 3
                || poly
                    .iter()
                    .all(|t| t.dot(&u).abs() < 0.99999 * r && t.dot(&w).abs() < 0.99999 * r)
            {
                break;
            }
            ensure!(
                mult < 1e6,
                "晶面未能围合，检查 ({}, {}, {}) 附近是否缺少侧面",
                h[0],
                h[1],
                h[2]
            );
        }
        if poly.len() < 3 {
            inactive.push(h);
            continue;
        }
        let mut sum = V::zeros();
        let mut size = 0.;
        for q in poly[1..].windows(2) {
            let a = (q[0] - poly[0]).cross(&(q[1] - poly[0])).dot(&n) * 0.5;
            if a > 0. {
                size += a;
                sum += (poly[0] + q[0] + q[1]) * (a / 3.)
            }
        }
        if size <= eps * eps {
            inactive.push(h);
            continue;
        }
        let centroid = sum / size;
        let vol = size * d / 3.;
        area += size;
        volume += vol;
        center += 0.75 * vol * centroid;
        for v in &poly {
            lo = lo.inf(v);
            hi = hi.sup(v)
        }
        faces.push(Facet {
            hkl: h,
            normal: n,
            offset: d,
            spacing: m.cell.d(h),
            area: size,
            center: centroid,
            vertices: poly,
        })
    }
    ensure!(
        faces.len() >= 4 && volume > 0.,
        "晶面无法围合有效的三维体积"
    );
    let balance = faces.iter().map(|f| f.normal * f.area).sum::<V>();
    ensure!(
        balance.norm() < area * 1e-6,
        "晶形表面未闭合，请核对晶面指数和距离"
    );
    Ok(Habit {
        faces,
        area,
        volume,
        centroid: center / volume,
        extent: hi - lo,
        inactive,
    })
}

fn radical(mut i: usize, b: usize) -> f64 {
    let mut r = 0.;
    let mut step = 1.;
    while i > 0 {
        step /= b as f64;
        r += (i % b) as f64 * step;
        i /= b
    }
    r
}

impl Habit {
    /// Volume-averaged exp(-mu*(path_in+path_out)) for a single pair of
    /// *propagation* vectors, in the orthogonal crystal frame.
    pub fn transmission(
        &self,
        incoming: V,
        outgoing: V,
        mu: f64,
        mm: f64,
        count: usize,
    ) -> Result<f64> {
        ensure!(
            mu.is_finite()
                && mu >= 0.
                && mm > 0.
                && mm.is_finite()
                && (128..=2_000_000).contains(&count),
            "需要 μ ≥ 0、正的毫米换算系数及 128–2000000 个积分点"
        );
        let normals = |dir: V| -> Result<Vec<_>> {
            let v = dir.try_normalize(1e-10).context("光线方向向量不能为零")?;
            Ok(self
                .faces
                .iter()
                .filter_map(|f| {
                    let dot = f.normal.dot(&v);
                    (dot > 1e-13).then(|| (f.normal, f.offset, 1. / dot))
                })
                .collect())
        };
        let from = normals(-incoming)?;
        let to = normals(outgoing)?;
        ensure!(
            (from.len() + to.len()).saturating_mul(count) <= 100_000_000,
            "晶面数量较多，请减少积分点"
        );
        let dist = |p: V, planes: &[(V, f64, f64)]| {
            planes
                .iter()
                .map(|(n, d, r)| (d - n.dot(&p)) * r)
                .fold(f64::INFINITY, f64::min)
                .max(0.)
        };
        let mut tetra = vec![];
        let mut total = 0.;
        for face in &self.faces {
            let a = face.vertices[0];
            for q in face.vertices[1..].windows(2) {
                let vol = a.dot(&q[0].cross(&q[1])).abs() / 6.;
                if vol > 0. {
                    total += vol;
                    tetra.push((total, a, q[0], q[1]))
                }
            }
        }
        ensure!(total > 0., "晶形为空");
        let mut sum = 0.;
        let mut k = 0;
        for i in 0..count {
            let pos = (i as f64 + 0.5) * total / count as f64;
            while k + 1 < tetra.len() && pos > tetra[k].0 {
                k += 1
            }
            let (_, a, b, c) = tetra[k];
            let mut r = [2, 3, 5].map(|b| radical(i + 1, b));
            r.sort_by(f64::total_cmp);
            let p = a * r[0] + b * (r[1] - r[0]) + c * (r[2] - r[1]);
            sum += (-mu * mm * (dist(p, &from) + dist(p, &to))).exp()
        }
        Ok(sum / count as f64)
    }
}

pub fn command(m: &mut Model, cmd: &str, words: &[&str]) -> Result<Answer> {
    let index = |args: &[&str]| -> Result<H> {
        let h = [args[0].parse()?, args[1].parse()?, args[2].parse()?];
        check(h, 1.)?;
        Ok(h)
    };
    if cmd == "faceangle" {
        ensure!(words.len() == 6, "faceangle h1 k1 l1 h2 k2 l2");
        let a = index(words)?;
        let b = index(&words[3..])?;
        let angle = m
            .cell
            .reciprocal(a)
            .angle(&m.cell.reciprocal(b))
            .to_degrees();
        return Ok(Answer::data(
            format!("晶面法向夹角 {angle:.4}°"),
            json!({"hkl_a":a,"hkl_b":b,"normal_angle":angle,"plane_angle":angle.min(180.-angle),"d_a":m.cell.d(a),"d_b":m.cell.d(b)}),
        ));
    }
    if words == ["clear"] {
        m.metadata.remove("crs.faces");
        m.metadata.remove("crs.mm");
        return Ok(Answer::say("已移除晶形记录").remember());
    }
    let mut sym = false;
    let mut save = false;
    let mut mm = None;
    let mut input = vec![];
    let mut rays = None;
    let mut mu = None;
    let mut count = 32768;
    for &w in words {
        match w {
            "-sym" => sym = true,
            "-save" => save = true,
            "-mm" => mm = Some(1.),
            _ if w.starts_with("-mm=") => mm = Some(number(&w[4..])?),
            _ if w.starts_with("-mu=") => mu = Some(number(&w[4..])?),
            _ if w.starts_with("-n=") => count = w[3..].parse::<usize>()?,
            _ if w.starts_with("-rays=") => {
                let t = w[6..].split(',').collect::<Vec<_>>();
                ensure!(t.len() == 6, "-rays=入射x,y,z,出射x,y,z");
                rays = Some((vector(&t[..3])?, vector(&t[3..])?))
            }
            _ if w.starts_with('-') && number(w).is_err() => bail!("未知晶形选项 {w}"),
            _ => input.push(w),
        }
    }
    let raw = if input.is_empty() {
        if mm.is_none() {
            mm = m.metadata.get("crs.mm").and_then(|x| number(x).ok())
        }
        instrument::faces(m)?
    } else {
        ensure!(input.len() % 4 == 0, "晶面应按 h k l 距离 分组输入");
        input
            .chunks_exact(4)
            .map(|q| Ok((index(q)?, number(q[3])?)))
            .collect::<Result<Vec<_>>>()?
    };
    ensure!(
        mm.is_none_or(|x| (1e-12..1e12).contains(&x)),
        "毫米换算系数应大于零"
    );
    let shape = build(m, &raw, sym)?;
    let mut data =
        json!({"kind":"habit","mm_per_unit":mm,"symmetry":sym,"shape":shape,"input":raw});
    if let Some((before, after)) = rays {
        let factor = mm.context("请用 -mm 或 -mm=系数 指定原始距离与毫米的换算关系")?;
        let mu = mu
            .or_else(|| crate::scattering::attenuation(m))
            .context("请用 -mu=数值 指定线性吸收系数（mm⁻¹）")?;
        ensure!(
            (256..=2_000_000).contains(&count),
            "积分点数应在 256–2000000 之间"
        );
        let a = shape.transmission(before, after, mu, factor, count / 2)?;
        let t = shape.transmission(before, after, mu, factor, count)?;
        data["transmission"] = json!({"value":t,"mu":mu,"samples":count,"delta":(t-a).abs(),"incoming":before.normalize(),"outgoing":after.normalize()});
    } else {
        ensure!(
            mu.is_none() && count == 32768,
            "请给出入射和出射光的传播方向 -rays=x,y,z,x,y,z"
        )
    }
    let answer = Answer::data(format!("晶形 · {} 个有效面", shape.faces.len()), data);
    Ok(if save {
        let entries = if sym {
            shape.faces.iter().map(|f| (f.hkl, f.offset)).collect()
        } else {
            raw
        };
        m.metadata
            .insert("crs.faces".into(), serde_json::to_string(&entries)?);
        if let Some(mm) = mm {
            m.metadata.insert("crs.mm".into(), mm.to_string());
        } else {
            m.metadata.remove("crs.mm");
        }
        answer.remember()
    } else {
        answer
    })
}
