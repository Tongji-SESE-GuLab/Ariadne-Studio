use super::{
    select::{ids, positions, required},
    *,
};
use crate::{geometry::*, scattering};
use std::f64::consts::PI;

pub fn validation(m: &Model) -> Result<Vec<Value>> {
    let mut issues = vec![];
    let mut push = |level: &str, code: &str, atoms: Vec<usize>, text: String| {
        issues.push(json!({"level":level,"code":code,"sites":atoms,"atoms":atoms.iter().map(|&i|m.atoms[i].key()).collect::<Vec<_>>().join(" "),"message":text}));
    };
    if m.atoms.is_empty() {
        push(
            "error",
            "MODEL.EMPTY",
            vec![],
            "没有结构位点，请先求解".into(),
        )
    }
    let metric = m.cell.a.transpose() * m.cell.a;
    if m.ops
        .iter()
        .any(|op| (op.r.transpose() * metric * op.r - metric).norm() > metric.norm() * 5e-4)
    {
        push(
            "error",
            "SG.METRIC",
            vec![],
            "晶胞度量与对称操作不相容".into(),
        )
    }
    let mut closed = true;
    'check: for a in &m.ops {
        for b in &m.ops {
            let c = a.compose(b);
            if !m.ops.iter().any(|q| q.eq_mod(&c)) {
                closed = false;
                break 'check;
            }
        }
    }
    if !closed {
        push("error", "SG.GROUP", vec![], "显式对称操作未闭合".into())
    }
    for (i, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
        let u = a.u_cart(&m.cell).symmetric_eigen().eigenvalues;
        if u.min() <= 0. {
            push(
                "error",
                "ADP.NPD",
                vec![i],
                format!("位移张量非正定，最小特征值 {:.5} Å²", u.min()),
            )
        } else if u.max() / u.min() > 9. {
            push(
                "warning",
                "ADP.RATIO",
                vec![i],
                format!("主轴均方根比 {:.2}", (u.max() / u.min()).sqrt()),
            )
        }
        if !a.is_h() && a.u > 0.2 {
            push(
                "warning",
                "ADP.LARGE",
                vec![i],
                format!("Ueq = {:.4} Å²", a.u),
            )
        }
        if !(0.000001..=1.001).contains(&a.occ) {
            push("error", "OCC.RANGE", vec![i], format!("占位 {:.4}", a.occ))
        }
        if a.aniso.is_some() {
            for o in &m.ops {
                if o.eq_mod(&Op::identity()) || m.cell.closest(o.apply(a.p) - a.p).2 > 0.002 {
                    continue;
                }
                let rot = m.cell.a * o.r * m.cell.inv;
                let u = a.u_cart(&m.cell);
                if (rot * u * rot.transpose() - u).norm() > 0.0001 {
                    push(
                        "warning",
                        "ADP.SITE",
                        vec![i],
                        "位移张量与特殊位置不符".into(),
                    );
                    break;
                }
            }
        }
    }
    let cell = unit_sites(m);
    if cell.len().saturating_mul(m.atoms.len()) < 50_000_000 {
        let mut seen = BTreeSet::new();
        for (i, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
            let mut bonded = 0;
            neighbors(m, &cell, a.p, 4., |b, d| {
                let j = b.site;
                let second = &m.atoms[j];
                if a.exclusive(second) {
                    return;
                }
                if bonded_to(m, i, &b, d) {
                    bonded += 1
                }
                if d < 0.68 * (a.cov() + second.cov()) && seen.insert(pair(i, j)) {
                    push(
                        "error",
                        "DIST.SHORT",
                        vec![i, j],
                        format!("短接触 {d:.3} Å，{} {:?}", m.ops[b.op].xyz(), b.shift),
                    )
                }
            });
            if a.is_h() && bonded == 0 {
                push(
                    "warning",
                    "H.ISOLATED",
                    vec![i],
                    "氢原子没有连接到重原子".into(),
                )
            }
            if a.el == "C" && bonded > 4 {
                push(
                    "warning",
                    "C.VALENCE",
                    vec![i],
                    format!("碳原子连接了 {bonded} 个位点"),
                )
            }
            for (j, b) in m.atoms[..i].iter().enumerate() {
                if !b.is_q()
                    && a.occ + b.occ > 1.001
                    && m.ops
                        .iter()
                        .any(|o| m.cell.closest(o.apply(b.p) - a.p).2 < 0.002)
                {
                    push(
                        "error",
                        "SITE.OVERLAP",
                        vec![j, i],
                        "位置重合且占位和超过 1".into(),
                    )
                }
            }
        }
    } else {
        push(
            "info",
            "CONTACT.SIZE",
            vec![],
            "当前模型较大，请选取片段检查短接触".into(),
        )
    }
    if !m.atoms.is_empty() {
        let counts = m.counts();
        for (i, e) in m.sfac.iter().enumerate() {
            if let Some(&u) = m.unit.get(i) {
                let c = counts.get(e).copied().unwrap_or(0.);
                if (u - c).abs() > 0.05 {
                    push(
                        "warning",
                        "UNIT.COUNT",
                        vec![],
                        format!("{e} 的 UNIT 为 {u}，位点加权合计 {c:.3}"),
                    )
                }
            }
        }
    }
    if let Some(r1) = m.metrics.r1
        && r1 > 0.1
    {
        push("warning", "FIT.R1", vec![], format!("R1 = {r1:.4}"))
    }
    if let Some(r) = m.metrics.shift
        && r.abs() > 0.05
    {
        push(
            "warning",
            "FIT.SHIFT",
            vec![],
            format!("最大位移与标准不确定度之比 {r:.3}"),
        )
    }
    if let Some(c) = m.metrics.completeness
        && c < 0.95
    {
        push(
            "warning",
            "HKL.COVERAGE",
            vec![],
            format!("完整度 {:.2}%", c * 100.),
        )
    }
    Ok(issues)
}
pub fn composition(m: &Model) -> Value {
    let mut mass = 0.;
    let mut total = 0.;
    let mut elements = vec![];
    let mut f000 = 0.;
    for (k, n) in m.counts() {
        if let Some(el) = ELEMENTS.get(&k) {
            let part_mass = n * el.mass / m.z;
            mass += part_mass;
            total += n;
            f000 += n * el.z as f64;
            elements.push(json!({"element":k,"n_cell":n,"n_formula":n/m.z,"mass":part_mass,"electron_count":n*el.z as f64}));
        }
    }
    for item in &mut elements {
        item["percent"] = json!(100. * item["mass"].as_f64().unwrap_or(0.) / mass.max(1e-12))
    }
    let mut re = f000;
    let mut im = 0.;
    for (k, n) in m.counts() {
        let [fp, fpp] = scattering::dispersion(m, &k);
        re += fp * n;
        im += fpp * n
    }
    if m.probe() != crate::radiation::Probe::Xray || m.nonstandard_sfac() {
        let forward = m
            .counts()
            .iter()
            .map(|(k, n)| {
                crate::radiation::Factor::new(m, k, None)
                    .ok()
                    .map(|f| f.at(0.) * *n)
            })
            .sum::<Option<rustfft::num_complex::Complex64>>();
        re = forward.map_or(f64::NAN, |v| v.re);
        im = forward.map_or(f64::NAN, |v| v.im);
        f000 = re.hypot(im);
    }
    let mu = (m.probe() == crate::radiation::Probe::Xray && im > 0.)
        .then(|| 2. * 2.8179403262e-5 * m.wavelength * im * 1e7 / m.cell.volume);
    json!({"formula":m.formula(),"mass":mass,"density":m.density(),"volume":m.cell.volume,"F000":f000,
        "probe":m.probe(),"F000_dispersion":re.hypot(im),"mu_photo_mm":mu,"mu_mm":scattering::attenuation(m),"total":total,"elements":elements})
}
fn molinfo(m: &Model, sel: &[usize], probe: f64) -> Result<Value> {
    ensure!(
        !sel.is_empty() && sel.len() <= 25000,
        "请选择 1 到 25000 个原子"
    );
    let mut area = 0.;
    let mut volume = 0.;
    let positions = sel
        .iter()
        .map(|&a| m.cell.a * m.atoms[a].p)
        .collect::<Vec<_>>();
    let c = centre(&positions)?;
    let mut radii = vec![];
    let mut mass = 0.;
    for &i in sel {
        radii.push(m.atoms[i].vdw() + probe);
        mass += m.atoms[i].elem().map_or(0., |e| e.mass) * m.atoms[i].occ
    }
    let n = 720;
    let mut shell = Vec::new();
    for i in 0..n {
        let z = 1. - 2. * (i as f64 + 0.5) / n as f64;
        let r = (1. - z * z).sqrt();
        let phi = i as f64 * PI * (3. - 5f64.sqrt());
        shell.push(V::new(r * phi.cos(), r * phi.sin(), z));
    }
    for (i, &p) in positions.iter().enumerate() {
        let r = radii[i];
        let da = 4. * PI * r * r / n as f64;
        let near = (0..positions.len())
            .filter(|&j| i != j && (positions[j] - p).norm() < r + radii[j])
            .collect::<Vec<_>>();
        for v in &shell {
            let q = p + r * v;
            if near
                .iter()
                .all(|&j| (positions[j] - q).norm_squared() >= radii[j].powi(2))
            {
                area += da;
                volume += da * v.dot(&(q - c)) / 3.
            }
        }
    }
    Ok(
        json!({"atoms":sel.len(),"volume_A3":volume,"area_A2":area,"mass":mass,"centre":c,"probe":probe,"samples_per_atom":n}),
    )
}
pub fn bang(m: &Model, selected: &[usize]) -> Result<Value> {
    let cell = unit_sites(m);
    let mut bonds = vec![];
    let mut angles = vec![];
    let propagate = crate::uncertainty::GeometrySu::new(m);
    let id = identity(m);
    ensure!(
        selected.len().saturating_mul(cell.len()) < 60_000_000,
        "请缩小选区"
    );
    for &i in selected {
        let a = &m.atoms[i];
        if a.is_q() {
            continue;
        }
        let mut adj = vec![];
        let pivot = Replica::new(m, i, id, [0; 3]);
        neighbors(m, &cell, a.p, 5.5, |b, d| {
            if bonded_to(m, i, &b, d) {
                if !b.primary || i < b.site || !selected.contains(&b.site) {
                    bonds.push(json!({"a":a.key(),"b":m.atoms[b.site].key(),"length":d,"su":propagate.measure(&[&pivot,&b]),"image":b.desc(m)}))
                }
                adj.push(b);
            }
        });
        for (k, b) in adj.iter().enumerate() {
            for c in &adj[..k] {
                if m.atoms[b.site].exclusive(&m.atoms[c.site]) {
                    continue;
                }
                if let Ok(ang) = angle(b.pos, m.cell.a * a.p, c.pos) {
                    angles.push(json!({"a":m.atoms[b.site].key(),"b":a.key(),"c":m.atoms[c.site].key(),"angle":ang,"su":propagate.measure(&[b,&pivot,c]),"image_a":b.desc(m),"image_c":c.desc(m)}))
                }
            }
        }
    }
    Ok(json!({"bonds":bonds,"angles":angles,"uncertainty":crate::uncertainty::method(m)}))
}
fn annotate(s: &mut State, label: &str, p: Value) -> Result<Answer> {
    ensure!(s.view.lines.len() < 5000, "标注过多");
    s.view.lines.push(p.clone());
    Ok(Answer::data(label, p))
}
pub fn run(s: &mut State, cmd: &str, args: &[&str]) -> Result<Answer> {
    let t = args
        .iter()
        .copied()
        .filter(|x| !x.starts_with('-') || number(x).is_ok())
        .collect::<Vec<_>>();
    let t = t.as_slice();
    let d0 = t.first().and_then(|x| number(x).ok());
    let rest = &t[d0.is_some() as usize..];
    let m = &s.model;
    let all = || {
        if t.is_empty() && s.selection.is_empty() {
            Ok((0..m.atoms.len()).collect::<Vec<_>>())
        } else {
            required(s, t)
        }
    };
    match cmd {
        "tolman" => Ok(Answer::data(
            "Tolman 锥角 · °",
            crate::steric::tolman(m, &ids(s, t)?, args)?,
        )),
        "vbur" | "buried" => Ok(Answer::data(
            "埋藏体积 · %",
            crate::steric::buried(m, &select::points(s, t)?, args)?,
        )),
        "tls" => {
            let mut sites = if t.is_empty() && !s.picked.is_empty() {
                s.picked.clone()
            } else {
                let id = identity(m);
                all()?
                    .into_iter()
                    .map(|i| Replica::new(m, i, id, [0; 3]))
                    .collect()
            };
            sites.retain(|r| m.atoms[r.site].aniso.is_some() && !m.atoms[r.site].is_q());
            let fit = crate::tls::fit(
                m,
                &sites,
                if args.contains(&"-frobenius") {
                    2f64.sqrt()
                } else {
                    2.
                },
            )?;
            let update = args.contains(&"-a");
            if update {
                crate::tls::apply(&mut s.model, &sites, &fit)?;
            }
            let msg = format!(
                "TLS · {} 个位点   R1 {:.2}%   R2′ {:.2}%",
                sites.len(),
                fit.stats["R1"].as_f64().unwrap_or_default() * 100.,
                fit.stats["R2"].as_f64().unwrap_or_default() * 100.
            );
            Ok(Answer {
                edit: update,
                ..Answer::data(msg, fit.stats)
            })
        }
        "info" | "atominfo" | "adpinfo" | "msdsview" => {
            let sel = all()?;
            let p = s.view.ellipsoid;
            let k = crate::adp::factor(p);
            let result = sel
                .iter()
                .filter(|&&i| !matches!(cmd, "adpinfo" | "msdsview") || !m.atoms[i].is_q())
                .map(|&i| crate::adp::describe(m, i, p, k))
                .collect::<Vec<_>>();
            Ok(Answer::data(format!("{} 个位点", result.len()), result))
        }
        "sginfo" | "lstsymm" => {
            let ops = if t.is_empty() {
                m.ops.clone()
            } else {
                group_ops(group(&t.join(" ")).context("空间群不存在")?)
            };
            Ok(Answer::data(format!("{} 个对称操作",ops.len()),ops.iter().enumerate().map(|(i,o)|json!({"id":i+1,"xyz":o.xyz(),"det":o.r.determinant(),"matrix":o.r,"translation":o.t})).collect::<Vec<_>>()))
        }
        "check" | "validate" | "analysemodel" => {
            let a = validation(m)?;
            Ok(Answer::data(format!("发现 {} 项需要检查", a.len()), a))
        }
        "molinfo" => {
            let sel = if t.is_empty() && s.selection.is_empty() {
                (0..m.atoms.len()).filter(|&i| !m.atoms[i].is_q()).collect()
            } else {
                required(s, t)?
            };
            Ok(Answer::data("分子体积与表面积", molinfo(m, &sel, 0.)?))
        }
        "calcmass" | "calcchn" => {
            use crate::chemistry::Formula;
            let f = if t.is_empty() {
                Formula::current(m, args.contains(&"-z"))?
            } else {
                Formula::parse(&t.join(""))?
            };
            let name = f.label();
            let value = if cmd == "calcmass" {
                f.spectrum(
                    args.iter()
                        .find_map(|s| s.strip_prefix("-min="))
                        .map(number)
                        .transpose()?
                        .unwrap_or(0.001),
                )?
            } else {
                f.chn()
            };
            Ok(Answer::data(name, value))
        }
        "fitchn" => Ok(Answer::data("元素分析拟合", crate::chemistry::fit_chn(t)?)),
        "calcvol" => Ok(Answer::data(
            "配位多面体",
            crate::polyhedron::volumes(m, &all()?, args.contains(&"-n"))?,
        )),
        "lowdin" => {
            let cell = if t.is_empty() {
                m.cell.clone()
            } else {
                ensure!(t.len() == 6, "lowdin [a b c α β γ]");
                Cell::new(values(t)?.try_into().unwrap())?
            };
            Ok(Answer::data(
                "Löwdin 对称正交化",
                crate::polyhedron::lowdin(&cell),
            ))
        }
        "d2cg" => {
            let plane = t.last().is_some_and(|v| v.eq_ignore_ascii_case("plane"));
            let mut points = select::points(s, if plane { &t[..t.len() - 1] } else { t })?;
            if points.len() == 1 {
                let last = s
                    .view
                    .tools
                    .iter()
                    .rev()
                    .find(|q| q["type"] == "plane")
                    .context("请指定形心原子，或先拟合一个平面")?;
                points.extend(
                    serde_json::from_value::<Vec<(usize, M, V)>>(last["sites"].clone())
                        .context("请重新拟合平面")?,
                );
            }
            ensure!(
                (2..=512).contains(&points.len()),
                "请选择一个原子和最多 511 个形心位点"
            );
            let xyz = points.iter().map(|q| m.cell.a * q.2).collect::<Vec<_>>();
            let su = crate::uncertainty::GeometrySu::new(m);
            let c = centre(&xyz[1..])?;
            let distance = (xyz[0] - c).norm();
            let e = su.scalar(&points, false, |q| {
                Some((q[0] - centre(&q[1..]).ok()?).norm())
            });
            let mut info = json!({"type":"measurement","points":[xyz[0],c],"value":distance,"distance":distance,"unit":"Å","su":e,"uncertainty":crate::uncertainty::method(m)});
            let mut msg = format!("到形心 {distance:.5} Å");
            info["label"] = json!(format!("{distance:.4} Å"));
            if xyz.len() >= 4
                && let Ok((_, n, _)) = axes(&xyz[1..], true)
            {
                let project = |q: &[V]| {
                    let (c, n, _) = axes(&q[1..], true).ok()?;
                    Some((q[0] - c).dot(&n).abs())
                };
                let projection = (xyz[0] - c).dot(&n);
                info["plane_distance"] = json!(projection.abs());
                info["plane_su"] = json!(su.scalar(&points, false, project));
                info["projection"] = json!(xyz[0] - projection * n);
                msg += &format!("   到平面 {:.5} Å", projection.abs());
            }
            annotate(s, &msg, info)
        }
        "formula" | "composition" | "stat" => Ok(Answer::data(m.formula(), composition(m))),
        "bang" | "geometry" => Ok(Answer::data("键长和键角", bang(m, &all()?)?)),
        "contact" | "contacts" | "envi" | "coordination" => {
            let mut v = ids(s, rest)?;
            if v.is_empty() && cmd == "coordination" {
                v = ids(s, &["$M"])?
            }
            if cmd == "envi" {
                ensure!(!v.is_empty(), "请选择一个中心原子");
                v.truncate(1)
            }
            let mut rows = contacts(
                m,
                &v,
                d0.unwrap_or(if cmd == "envi" { 2.7 } else { 3.5 }),
                cmd == "coordination",
            )?;
            if cmd == "envi" && !args.contains(&"-h") {
                rows.retain(|x| !m.atoms[x["target"].as_u64().unwrap() as usize].is_h())
            }
            Ok(Answer::data(format!("找到 {} 个近邻", rows.len()), rows))
        }
        "hbond" | "hbonds" | "htab" => super::hgroup::htab(s, cmd, args),
        "pipi" | "pisig" | "rings" => crate::packing_contacts::run(s, cmd, args),
        "dist" | "distance" | "measure" | "angle" | "torsion" | "dihedral" => {
            let pts = positions(s, t)?;
            let (x, u) = measure(&pts)?;
            if cmd != "measure" {
                let n = match cmd {
                    "dist" | "distance" => 2,
                    "angle" => 3,
                    _ => 4,
                };
                ensure!(pts.len() == n, "需要 {n} 个原子")
            }
            let propagate = crate::uncertainty::GeometrySu::new(m);
            let sources = select::points(s, t)?;
            let err = propagate.calculate(&sources);
            let val = crate::io::cif::with_su(
                x,
                err.unwrap_or(0.),
                if pts.len() > 2 { 2 } else { 4 },
                false,
            );
            let label = if pts.len() > 2 {
                format!("{val}°")
            } else {
                format!("{val} {u}")
            };
            let refs = sources
                .iter()
                .filter_map(|(i, r, p)| {
                    let op = Op {
                        r: *r,
                        t: p - r * m.atoms[*i].p,
                    };
                    let index = m.ops.iter().position(|q| q.eq_mod(&op))?;
                    let shift = (op.t - m.ops[index].t).map(|x| x.round() as i32);
                    Some(json!({"site":i,"op":index,"shift":shift}))
                })
                .collect::<Vec<_>>();
            annotate(
                s,
                &label,
                json!({"type":"measurement","points":pts,"references":refs,"sources":sources,"source_labels":sources.iter().map(|p|m.atoms[p.0].key()).collect::<Vec<_>>(),"value":x,"unit":u,"label":label,"su":err,"uncertainty":crate::uncertainty::method(m)}),
            )
        }
        "mpln" | "plane" | "line" => {
            let p = positions(s, t)?;
            let plane = cmd != "line";
            let (c, n, rms) = axes(&p, plane)?;
            let radius = p.iter().map(|v| (v - c).norm()).fold(0., f64::max) + 0.45;
            let info = json!({"type":if plane{"plane"}else{"line"},"center":c,"normal":n,"rms":rms,"radius":radius,"sites":select::points(s,t)?,
                "deviations":p.iter().map(|q|if plane{(q-c).dot(&n)}else{(q-c).cross(&n).norm()}).collect::<Vec<_>>()});
            s.view.tools.push(info.clone());
            Ok(Answer::data(format!("拟合偏差 RMS {rms:.5} Å"), info))
        }
        "scalen" => {
            let planes = s
                .view
                .tools
                .iter()
                .filter(|p| p["type"] == "plane")
                .collect::<Vec<_>>();
            ensure!(planes.len() >= 2, "请先拟合两个平面");
            let axis = |i: usize, k: &str| serde_json::from_value::<V>(planes[i][k].clone());
            let a = axis(planes.len() - 2, "center")?;
            let n = axis(planes.len() - 2, "normal")?;
            let b = axis(planes.len() - 1, "center")?;
            let h = axis(planes.len() - 1, "normal")?;
            ensure!(h.dot(&n).abs() > 1e-8, "法线与目标平面平行");
            let length = h.dot(&(b - a)) / h.dot(&n);
            let msg = format!("{:.4} Å", length.abs());
            annotate(
                s,
                &msg,
                json!({"type":"measurement","points":[a,a+length*n],"value":length.abs(),"label":msg,"angle":n.angle(&h).to_degrees()}),
            )
        }
        "cent" | "centroid" | "pim" => {
            let p = positions(s, t)?;
            let c = centre(&p)?;
            let f = m.cell.inv * c;
            let mut label = "Cg".to_owned();
            let mut changed = false;
            if cmd == "cent" || cmd == "pim" {
                label = m.new_label("Q");
                let mut a = Atom::new(&label, "Q", f);
                a.peak = Some(0.);
                s.model.atoms.push(a);
                s.view.peaks = true;
                changed = true;
            }
            let info = json!({"type":"centroid","center":c,"fractional":f,"label":label,"sites":select::points(s,t)?});
            s.view.tools.push(info.clone());
            let a = Answer::data(format!("形心 {label}"), info);
            Ok(if changed { a.remember() } else { a })
        }
        "hklstat" | "reflections" => Ok(Answer::data(
            "反射统计",
            s.data()?.stats(m, args.contains(&"-f"))?,
        )),
        "calcr" | "factors" => {
            let f = scattering::evaluate(
                m,
                s.data()?,
                !args.contains(&"-u"),
                s.fab.as_deref().map(String::as_str),
            )?;
            Ok(Answer::data(
                format!("R1 {:.5}   wR2 {:.5}", f.r1.unwrap_or(f.r1_all), f.wr2),
                f,
            ))
        }
        "wilson" => Ok(Answer::data(
            "Wilson 分析",
            scattering::wilson(m, s.data()?)?,
        )),
        "graphpd" => {
            let step = args
                .iter()
                .find_map(|s| s.strip_prefix("-r="))
                .map_or(Ok(0.1), number)?;
            Ok(Answer::data(
                "模型波长下的粉末衍射",
                scattering::graphpd(m, step)?,
            ))
        }
        "powder" | "pxrd" => {
            let v = values(t)?;
            ensure!(v.len() <= 5, "powder 波长 起始角 终止角 步长 半高宽");
            let f = |k: usize, d: f64| v.get(k).copied().unwrap_or(d);
            let wavelength = f(
                0,
                if m.probe() == crate::radiation::Probe::Xray {
                    1.54056
                } else {
                    m.wavelength
                },
            );
            let electron = m.probe() == crate::radiation::Probe::Electron;
            let hi = if electron {
                scattering::powder_range(wavelength, 0.7)
            } else {
                50.
            };
            Ok(Answer::data(
                "粉末衍射",
                scattering::powder(
                    m,
                    wavelength,
                    f(1, if electron { 0. } else { 3. }),
                    f(2, hi),
                    f(3, if electron { 0.001 } else { 0.02 }),
                    f(4, if electron { 0.006 } else { 0.12 }),
                )?,
            ))
        }
        _ => bail!("未知分析命令 {cmd}"),
    }
}
