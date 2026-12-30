//! The Olex-style function grammar shares the model and transaction log of
//! ordinary commands. Only named application functions can be evaluated.
use super::*;
use crate::{io::shelx, network, scattering};
use serde_json::{Value, json};
use std::path::Path;

pub(super) fn syntax(name: &str) -> bool {
    script::supports(name)
        || application::supports(name)
        || typing::supports(name)
        || files::supports(name)
        || name.starts_with("time.")
        || matches!(
            name,
            "lst"
                | "crs"
                | "lsm"
                | "ssm"
                | "env"
                | "removese"
                | "cell"
                | "ccrd"
                | "crd"
                | "sg"
                | "sglist"
                | "title"
                | "hklf"
                | "hklsrc"
                | "ins"
                | "cif"
                | "sel"
                | "getvar"
                | "isvar"
                | "setvar"
                | "unsetvar"
                | "strdir"
                | "strcmp"
                | "fileext"
                | "filename"
                | "filefull"
                | "filepath"
                | "isfileloaded"
                | "isfiletype"
                | "hasgui"
                | "getcompilationinfo"
                | "calcabs"
                | "vvol"
                | "haddcount"
                | "extractcell"
                | "reducecell"
                | "p4p"
        )
        || ["xf.", "ostr.", "app.", "file."]
            .iter()
            .any(|prefix| name.starts_with(prefix))
}

fn arguments(body: &str) -> Result<Vec<&str>> {
    if body.trim().is_empty() {
        return Ok(vec![]);
    }
    let mut items = vec![];
    let mut start = 0;
    let mut depth = 0;
    let mut quote = None;
    for (i, c) in body.char_indices() {
        match c {
            '"' | '\'' if quote.is_none() => quote = Some(c),
            _ if Some(c) == quote => quote = None,
            _ if quote.is_some() => (),
            '(' => depth += 1,
            ')' => {
                ensure!(depth > 0, "多余的右括号");
                depth -= 1
            }
            ',' if depth == 0 => {
                items.push(body[start..i].trim());
                start = i + 1
            }
            _ => (),
        }
    }
    ensure!(depth == 0 && quote.is_none(), "请闭合括号或引号");
    items.push(body[start..].trim());
    Ok(items)
}
fn parse(expr: &str) -> Option<(String, &str)> {
    let (name, b) = expr.trim().split_once('(')?;
    let name = name.trim().to_ascii_lowercase();
    if !syntax(&name) {
        return None;
    }
    Some((name, b.strip_suffix(')')?))
}
fn scalar(x: f64) -> String {
    if x.abs() < 0.5e-8 {
        return "0".into();
    }
    format!("{x:.8}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}
fn string(v: &Value) -> String {
    if let Some(x) = v.as_f64() {
        return scalar(x);
    }
    match v {
        Value::String(x) => x.to_owned(),
        Value::Null => "n/a".into(),
        Value::Array(a) => a.iter().map(string).collect::<Vec<_>>().join(", "),
        _ => v.to_string(),
    }
}
pub(super) fn value(v: impl Serialize) -> Answer {
    let v = json!(v);
    Answer::data(string(&v), v)
}
fn typed(v: impl Serialize) -> Answer {
    let mut a = value(v);
    a.edit = true;
    a
}
fn yes(s: &str) -> bool {
    matches!(s.to_ascii_lowercase().as_str(), "yes" | "true" | "1" | "on")
}
fn parts(t: &[&str]) -> Vec<f64> {
    t.iter()
        .flat_map(|s| s.split(|c: char| c.is_ascii_whitespace() || c == ',' || c == '×'))
        .filter_map(|s| number(s).ok())
        .collect()
}
fn coordinate(t: &[&str]) -> Result<V> {
    let words = t
        .iter()
        .flat_map(|s| s.split(|c: char| c.is_ascii_whitespace() || c == ','))
        .filter(|x| !x.is_empty())
        .collect::<Vec<_>>();
    vector(&words)
}
fn index(m: &Model, arg: &str) -> Result<usize> {
    let i = if let Ok(k) = arg.parse::<usize>() {
        k
    } else {
        select::atom_id(m, arg)?
    };
    ensure!(i < m.atoms.len(), "原子编号 {i} 超出范围，编号从 0 开始");
    Ok(i)
}
fn card<'a>(m: &'a Model, k: &str) -> Option<&'a str> {
    m.cards
        .iter()
        .rev()
        .find(|l| shelx::key(l) == k)
        .map(|l| l.split_once(char::is_whitespace).map_or("", |x| x.1.trim()))
}
fn put_card(s: &mut State, cmd: &str, values: &[&str]) -> Result<Answer> {
    let name = cmd.to_ascii_uppercase();
    ensure!(
        values.iter().all(|x| !x.contains(['\n', '\r'])),
        "指令须写在同一行"
    );
    s.model.cards.retain(|l| shelx::key(l) != name);
    if !values.is_empty() {
        s.model.cards.push(format!("{name} {}", values.join(" ")))
    }
    Ok(Answer::mutation(format!("已更新 {name}")))
}
fn select_ids(m: &Model, t: &[&str]) -> Result<Vec<String>> {
    t.iter()
        .map(|s| index(m, s).map(|i| m.atoms[i].key()))
        .collect()
}
fn set_formula(m: &mut Model, s: &str) -> Result<()> {
    crate::chemistry::Formula::parse(s)?.declare(m);
    Ok(())
}
fn declared(m: &Model, hill: bool) -> String {
    if m.sfac.is_empty() || m.sfac.len() != m.unit.len() {
        return m.formula();
    }
    let mut names = m
        .sfac
        .iter()
        .zip(m.unit.iter())
        .filter(|(_, n)| **n > 1e-9)
        .collect::<Vec<_>>();
    if hill {
        names.sort_by_key(|(el, _)| {
            match el.as_str() {
                "C" => "0",
                "H" => "1",
                _ => el.as_str(),
            }
            .to_string()
        })
    }
    names
        .into_iter()
        .map(|(el, x)| format!("{el}{}", scalar(*x / m.z)))
        .collect::<Vec<_>>()
        .join(" ")
}
fn atom(s: &mut State, name: &str, t: &[&str]) -> Result<Answer> {
    let m = &mut s.model;
    let first = t.first().copied().unwrap_or("");
    if name == "newatom" {
        ensure!(
            (4..=5).contains(&t.len()),
            "NewAtom(label,x,y,z[,occupancy])"
        );
        let el = symbol(first)?;
        let label = if m.atoms.iter().any(|a| a.key().eq_ignore_ascii_case(first)) {
            m.new_label(&el)
        } else {
            first.into()
        };
        let p = coordinate(&t[1..4])?;
        let mut a = Atom::new(&label, &el, p);
        if let Some(raw) = t.get(4) {
            a.occ = number(raw)? * m.ops.len() as f64 / m.mult(p) as f64
        }
        let i = m.atoms.len();
        m.atoms.push(a);
        return Ok(typed(i));
    }
    if name == "getatomcount" {
        return Ok(value(if first.is_empty() {
            m.atoms.len()
        } else {
            let el = strict_symbol(first.trim_start_matches('$'))?;
            m.atoms.iter().filter(|x| x.el == el).count()
        }));
    }
    let i = index(m, first)?;
    let a = &m.atoms[i];
    let arg = t.get(1).copied().unwrap_or("");
    match name {
        "getatomlabel" => Ok(value(if yes(arg) { a.key() } else { a.label.clone() })),
        "getatomname" => Ok(value(a.key())),
        "getatomtype" => Ok(value(&a.el)),
        "getatomcrd" => Ok(value(a.p)),
        "getatomuiso" => Ok(value(a.u)),
        "getatomu" => Ok(if a.aniso.is_some() {
            let v = six(a.u_cart(&m.cell));
            value([v[0], v[1], v[2], v[5], v[4], v[3]])
        } else {
            value(a.u)
        }),
        "getatomoccu" => Ok(value(a.occ * m.mult(a.p) as f64 / m.ops.len() as f64)),
        "getatompart" => Ok(value(a.part)),
        "getatomafix" => Ok(value(a.afix)),
        "ispeak" => Ok(value(a.is_q())),
        "getpeak" => Ok(value(a.peak.unwrap_or(0.))),
        "isatomdeleted" => Ok(value(false)),
        "setatomlabel" => {
            ensure!(!arg.is_empty(), "缺少原子名");
            edit_atoms::patch(s, i, &json!({"label":arg}))
        }
        "setatompart" => edit_atoms::patch(s, i, &json!({"part":arg.parse::<i32>()?})),
        "setatomcrd" => edit_atoms::patch(s, i, &json!({"p":coordinate(&t[1..])?})),
        "setatomoccu" => {
            let raw = number(arg)?;
            let mult = m.ops.len() as f64 / m.mult(a.p) as f64;
            let occ = shelx::decode(raw, &m.fvar)? * mult;
            ensure!((0.0..=1.000001).contains(&occ), "物理占位超出 0 到 1");
            let a = &mut m.atoms[i];
            a.sof = Some(raw);
            a.fixed[3] = raw.abs() >= 10.;
            a.occ = occ;
            a.occ_su = None;
            Ok(typed(occ / mult))
        }
        "setatomu" => {
            let nums = values(&t[1..])?;
            ensure!(
                matches!(nums.len(), 1 | 6),
                "需一个 Uiso 或六个笛卡尔 Uij 参数"
            );
            let a = &mut m.atoms[i];
            a.u_su = None;
            a.aniso_su = None;
            a.u_link = None;
            if nums.len() == 1 {
                a.u = nums[0];
                a.aniso = None
            } else {
                let tensor = tensor([nums[0], nums[1], nums[2], nums[5], nums[4], nums[3]]);
                a.u = tensor.trace() / 3.;
                a.aniso = Some(m.cell.cif_u(tensor))
            }
            Ok(typed(a.u))
        }
        "setatomdisp" => {
            ensure!(t.len() == 3, "SetAtomDisp(i,fp,fpp)");
            let k = format!("dispersion.atom.{}", a.key());
            m.metadata
                .insert(k, format!("{} {}", number(arg)?, number(t[2])?));
            Ok(Answer::mutation("已设置该位点的反常散射因子"))
        }
        _ => bail!("未知位点函数 {name}"),
    }
}

fn xyz_and_cell(s: &mut State, name: &str, t: &[&str]) -> Result<Answer> {
    let m = &mut s.model;
    let arg = t.first().copied().unwrap_or_default();
    if let Some(key) = name.strip_prefix("xf.au.")
        && (key.contains("atom") || matches!(key, "ispeak" | "getpeak"))
    {
        return atom(s, key, t);
    }
    match name {
        "xf.au.getcell" if t.is_empty() => Ok(value(m.cell.params)),
        "cell" | "xf.au.getcell" | "xf.uc.cellex" => {
            let k = arg.to_lowercase();
            let names = ["a", "b", "c", "alpha", "beta", "gamma"];
            if matches!(k.as_str(), "v" | "volume") {
                return Ok(value(m.cell.volume));
            }
            let idx = names
                .iter()
                .position(|&n| n == k)
                .context("需要 a, b, c, alpha, beta 或 gamma")?;
            if name == "xf.uc.cellex" {
                let x = m.cell.params[idx];
                let su = m.cell_su()[idx];
                return Ok(value(io::cif::with_su(x, su, 6, false)));
            }
            Ok(value(m.cell.params[idx]))
        }
        "xf.uc.volumeex" => Ok(value(io::cif::with_su(
            m.cell.volume,
            crate::uncertainty::GeometrySu::new(m)
                .volume()
                .unwrap_or(0.),
            4,
            false,
        ))),
        "xf.au.getcellvolume" | "xf.uc.volume" | "vvol" => Ok(value(m.cell.volume)),
        "xf.au.getauvolume" => Ok(value(m.cell.volume / m.ops.len() as f64)),
        "xf.au.getz" => Ok(value(m.z)),
        "xf.au.getzprime" => Ok(value(m.z / m.ops.len() as f64)),
        "xf.au.setz" | "xf.au.setzprime" => {
            let x = number(arg)?;
            ensure!(x > 0., "Z 应大于 0");
            m.z = x * if name.ends_with("prime") {
                m.ops.len() as f64
            } else {
                1.
            };
            Ok(typed(m.z))
        }
        "xf.au.getcellsymm" | "sg" => Ok(value(match_group(&m.ops).map_or_else(
            || m.group.clone(),
            |g| {
                if name == "sg" {
                    format!("{} ({}) #{}", g.short, g.xhm, g.no)
                } else {
                    g.short.clone()
                }
            },
        ))),
        "xf.au.npdcount" => Ok(value(
            m.atoms
                .iter()
                .filter(|a| !a.is_q() && a.u_cart(&m.cell).cholesky().is_none())
                .count(),
        )),
        "xf.au.orthogonalise" => Ok(value(m.cell.a * coordinate(t)?)),
        "xf.au.fractionalise" => Ok(value(m.cell.inv * coordinate(t)?)),
        "xf.uc.matrixcount" => Ok(value(m.ops.len())),
        "xf.uc.closest" => {
            let p = coordinate(t)?;
            let (q, d) = geometry::unit_sites(m)
                .into_iter()
                .map(|site| {
                    let len = m.cell.closest(p - site.frac).2;
                    (site, len)
                })
                .min_by(|a, b| a.1.total_cmp(&b.1))
                .context("没有位点")?;
            Ok(value(json!([m.atoms[q.site].key(), d])))
        }
        "xf.au.getweight" => Ok(value(
            analyze::composition(m)["mass"].as_f64().unwrap_or(0.)
                * if t.is_empty() { 1. } else { number(arg)? },
        )),
        "xf.au.getformula" => Ok(value(m.formula())),
        "xf.getformula" => Ok(value(declared(m, t.get(2).is_some_and(|s| yes(s))))),
        "xf.setformula" => {
            set_formula(m, &t.join(""))?;
            Ok(typed(declared(m, false)))
        }
        "xf.getmass" | "xf.getdensity" | "xf.getf000" | "xf.getmu" | "calcabs" => {
            let values = analyze::composition(m);
            let key = match name {
                "xf.getmass" => "mass",
                "xf.getdensity" => "density",
                "xf.getf000" => "F000_dispersion",
                _ => "mu_mm",
            };
            ensure!(!values[key].is_null(), "当前波长缺少反常散射参数");
            Ok(value(&values[key]))
        }
        "crd" | "ccrd" => {
            let points = select::positions(s, t)?;
            let p = geometry::centre(&points)?;
            Ok(value(if name == "crd" {
                p
            } else {
                s.model.cell.inv * p
            }))
        }
        "xf.latt.isgrown" => Ok(value(
            m.atoms.len() != geometry::scene(m, &s.view.packing)?.atoms.len(),
        )),
        "xf.latt.getmoiety"
        | "xf.latt.getfragmentcount"
        | "xf.latt.getfragmentatoms"
        | "xf.latt.ispolymeric" => {
            let list = network::unique_components(m)?;
            match name {
                "xf.latt.getfragmentcount" => Ok(value(list.len())),
                "xf.latt.getfragmentatoms" => Ok(value(
                    &list
                        .get(arg.parse::<usize>()?)
                        .context("碎片编号越界")?
                        .labels,
                )),
                "xf.latt.ispolymeric" => Ok(value(if arg.is_empty() {
                    list.iter().any(|c| c.dimension > 0)
                } else {
                    list.get(arg.parse::<usize>()?)
                        .context("碎片编号越界")?
                        .dimension
                        > 0
                })),
                _ => Ok(value(
                    list.iter()
                        .map(|c| c.formula.clone())
                        .collect::<Vec<_>>()
                        .join(", "),
                )),
            }
        }
        "xf.exptl.radiation" => {
            if arg.is_empty() {
                return Ok(value(m.wavelength));
            }
            m.wavelength = number(arg)?;
            Ok(typed(m.wavelength))
        }
        "xf.exptl.temperature" | "xf.exptl.size" => {
            let size = name.ends_with(".size");
            let tag = if size { "SIZE" } else { "TEMP" };
            if arg.is_empty() {
                let text = card(m, tag).map(|x| {
                    if size {
                        x.split_whitespace().collect::<Vec<_>>().join("x")
                    } else {
                        x.to_string()
                    }
                });
                let cif = m
                    .metadata
                    .get("diffrn_ambient_temperature")
                    .or_else(|| m.metadata.get("cell_measurement_temperature"));
                return Ok(if let Some(t) = text {
                    value(t)
                } else if size {
                    value(
                        ["max", "mid", "min"]
                            .map(|k| {
                                m.metadata
                                    .get(&format!("exptl_crystal_size_{k}"))
                                    .cloned()
                                    .unwrap_or("0".into())
                            })
                            .join("x"),
                    )
                } else {
                    value(cif.and_then(|v| number(v).ok()).map(|x| x - 273.15))
                });
            }
            if !size {
                let n = number(arg)?;
                ensure!(n > -273.15, "温度需高于绝对零度");
                m.metadata
                    .insert("diffrn_ambient_temperature".into(), scalar(n + 273.15));
                return put_card(s, tag, t);
            }
            let size = arg.replace(['x', 'X', '×'], " ");
            let v = size.split_whitespace().collect::<Vec<_>>();
            ensure!(v.len() == 3, "请输入三个尺寸，例如 0.3x0.2x0.1");
            for (k, x) in ["max", "mid", "min"].iter().zip(values(&v)?) {
                ensure!(x > 0., "晶体尺寸无效");
                m.metadata
                    .insert(format!("exptl_crystal_size_{k}"), scalar(x));
            }
            put_card(s, tag, &v)
        }
        _ => bail!("未知晶体函数 {name}"),
    }
}
fn refinement(s: &mut State, key: &str, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or("");
    let m = &mut s.model;
    match key {
        "osf" | "fvar" => {
            let (i, next) = if key == "osf" {
                (0, t)
            } else {
                (arg.parse::<usize>()?, &t[1..])
            };
            let current = *m.fvar.get(i).context("自由变量编号越界")?;
            if next.is_empty() {
                return Ok(value(current));
            }
            let n = number(next[0])?;
            if i == 0 {
                ensure!(n > 0., "标度因子应大于零")
            }
            edit_atoms::run(s, "fvar", &["set", &(i + 1).to_string(), next[0]])?;
            Ok(typed(n))
        }
        "hasoccu" => Ok(value(m.atoms.iter().any(|a| {
            !a.is_q() && (!a.fixed[3] || a.sof.is_some_and(|x| x.abs() >= 20.))
        }))),
        "exti" | "swat" | "basf" => {
            let label = key.to_ascii_uppercase();
            let mut nums = card(m, &label).map(|x| parts(&[x])).unwrap_or_default();
            if key == "basf" {
                let idx = arg.parse::<usize>()?;
                if t.len() == 1 {
                    return Ok(value(*nums.get(idx).context("BASF 编号越界")?));
                }
                ensure!(idx <= nums.len(), "BASF 编号越界");
                if idx == nums.len() {
                    nums.push(0.)
                }
                nums[idx] = number(t[1])?;
                let words = nums.iter().map(|&x| scalar(x)).collect::<Vec<_>>();
                put_card(
                    s,
                    &label,
                    &words.iter().map(String::as_str).collect::<Vec<_>>(),
                )
            } else if !t.is_empty() {
                let n = if key == "exti" { 1 } else { 2 };
                ensure!(t.len() >= n, "参数不足");
                values(&t[..n])?;
                put_card(s, &label, &t[..n])
            } else if key == "exti" {
                Ok(value(nums.first()))
            } else if nums.is_empty() {
                Ok(value(Value::Null))
            } else {
                Ok(value(nums))
            }
        }
        "maxindex" => {
            if t.is_empty() {
                let mut extreme = [0; 3];
                for r in &s.data()?.rows {
                    for (n, h) in extreme.iter_mut().zip(r.h) {
                        *n = (*n).max(h.abs())
                    }
                }
                return Ok(value(extreme));
            }
            let angle = number(arg)?;
            ensure!(angle > 0. && angle < 180., "需给出 2θ");
            let d = m.wavelength / (2. * (angle.to_radians() / 2.).sin());
            Ok(value(
                [0, 1, 2].map(|i| (m.cell.params[i] / d).floor() as i32),
            ))
        }
        "completeness" => {
            let theta = number(arg)?;
            ensure!(theta > 0. && theta < 90., "请输入 θ 角");
            let data = s.data()?;
            let m = &s.model;
            let d = m.wavelength / (2. * theta.to_radians().sin());
            let friedel = t.get(1).is_some_and(|x| yes(x));
            let possible = reflections::sphere(m, d, friedel, 4_000_000)?;
            ensure!(!possible.is_empty(), "分辨率范围内没有反射");
            let obs = data
                .usable(m)
                .iter()
                .map(|r| reflections::canonical(&m.ops, r.h, friedel))
                .collect::<BTreeSet<_>>();
            Ok(value(
                possible.intersection(&obs).count() as f64 / possible.len() as f64,
            ))
        }
        "modelsrc" => {
            if arg.is_empty() {
                Ok(value(m.metadata.get("computing_structure_solution")))
            } else {
                m.metadata
                    .insert("computing_structure_solution".into(), arg.into());
                Ok(typed(arg))
            }
        }
        "getcr" => Ok(Answer::data(
            "旋转共享 ADP",
            crate::native::shared::describe(m)?,
        )),
        "updatecr" => Ok(typed(crate::native::shared::update(m, t)?)),
        "shareadp" | "shareadp1" => restraints::run(s, &format!("xf.rm.{key}"), t),
        "newafixgroup" => {
            arg.parse::<i32>()?;
            ensure!(t.len() > 1, "NewAfixGroup 需要 AFIX 代码与位点");
            let mut names = select_ids(m, &t[1..])?;
            names.insert(0, arg.to_string());
            restraints::run(
                s,
                "afix",
                &names.iter().map(String::as_str).collect::<Vec<_>>(),
            )
        }
        "newrestraint" => {
            let what = arg.to_ascii_lowercase();
            let distance = matches!(what.as_str(), "dfix" | "dang");
            ensure!(
                distance
                    || matches!(
                        what.as_str(),
                        "sadi" | "flat" | "chiv" | "delu" | "simu" | "rigu" | "isor"
                    ),
                "未识别的限制类型 {arg}"
            );
            let mut args = vec![];
            let start = if distance {
                let d = number(t.get(1).context("需要目标距离")?)?;
                ensure!(d != 0., "目标距离须为非零");
                args.push(d.to_string());
                2
            } else {
                1
            };
            let mut esd = [None, None];
            let mut ids = vec![];
            for &token in &t[start..] {
                if let Some((name, n)) = token.trim_start_matches('-').split_once('=') {
                    let k = match name.to_ascii_lowercase().as_str() {
                        "s1" => 0,
                        "s2" => 1,
                        _ => bail!("未知选项 {name}"),
                    };
                    let n = number(n)?;
                    ensure!(n > 0., "标准差须为正");
                    esd[k] = Some(n);
                } else {
                    ids.push(token)
                }
            }
            ensure!(!ids.is_empty(), "NewRestraint 需要位点编号或名称");
            if let Some(x) = esd[0] {
                if what == "chiv" {
                    args.push("0".into())
                }
                args.push(x.to_string())
            }
            if let Some(x) = esd[1] {
                ensure!(
                    esd[0].is_some() && matches!(what.as_str(), "delu" | "simu" | "rigu" | "isor"),
                    "请对位移限制同时指定 s1 与 s2"
                );
                args.push(x.to_string())
            }
            args.extend(select_ids(m, &ids)?);
            restraints::run(
                s,
                &what,
                &args.iter().map(String::as_str).collect::<Vec<_>>(),
            )
        }
        "sharedisp" => {
            let ids = t.iter().map(|x| index(m, x)).collect::<Result<Vec<_>>>()?;
            let from = *ids.first().context("需要源原子")?;
            let [fp, fpp] = scattering::site_dispersion(m, &m.atoms[from]);
            for &i in &ids[1..] {
                m.metadata.insert(
                    format!("dispersion.atom.{}", m.atoms[i].key()),
                    format!("{fp} {fpp}"),
                );
            }
            Ok(Answer::mutation("已共享位点反常散射参数"))
        }
        "storeparam" => {
            ensure!(t.len() == 2, "StoreParam 需要名称和值");
            m.metadata
                .insert(format!("refinement.parameter.{arg}"), t[1].into());
            Ok(value(t[1]).remember())
        }
        "clearparams" => {
            m.metadata.retain(|k, _| {
                !k.starts_with("refinement.parameter.")
                    || !arg.is_empty() && k != &format!("refinement.parameter.{arg}")
            });
            Ok(Answer::say("已清理精修自定义参数").remember())
        }
        _ => bail!("未知精修函数 {key}"),
    }
}

pub fn call(session: &mut Session, name: &str, t: &[&str]) -> Result<Answer> {
    if script::supports(name) {
        return script::call(session, name, t);
    }
    if application::supports(name) {
        return application::call(session, name, t);
    }
    if files::supports(name) {
        return files::run(session, name, t);
    }
    if name.starts_with("time.") {
        return time::run(name, t);
    }
    if name == "lst" {
        return io::listing::query(session, t.first().copied().unwrap_or(""), t.get(1).copied());
    }
    if typing::supports(name) {
        let mut ans = typing::run(session, name, t)?;
        if let Some(p) = ans.payload["percentage"].as_f64() {
            let change = ans.payload["accepted"] == true;
            ans.message = if name == "ata" {
                format!("{change};{p:.4}")
            } else {
                change.to_string()
            };
            ans.payload = if name == "ata" {
                json!(ans.message)
            } else {
                json!(change)
            };
        }
        return Ok(ans);
    }
    let source_file = if matches!(
        name,
        "xf.datacount" | "xf.dataname" | "xf.currentdata" | "cif"
    ) {
        crate::publication::active(session).map(str::to_owned)
    } else {
        None
    };
    let s = &mut session.state;
    let arg = t.first().copied().unwrap_or("");
    let second = t.get(1).copied().unwrap_or("");
    let m = &s.model;
    let file = Path::new(&session.name);
    if let Some(key) = name.strip_prefix("xf.rm.") {
        return refinement(s, key, t);
    }
    match name {
        "lsm" => {
            let old = m
                .cards
                .iter()
                .find(|c| matches!(shelx::key(c).as_str(), "L.S." | "CGLS"));
            if arg.is_empty() {
                return Ok(value(
                    old.map(|c| shelx::key(c)).unwrap_or_else(|| "L.S.".into()),
                ));
            }
            let key = match arg.to_ascii_lowercase().as_str() {
                "l.s." | "ls" | "l.s" => "L.S.",
                "cgls" => "CGLS",
                _ => bail!("精修方法可选 L.S. 或 CGLS"),
            };
            let next = old
                .map(|q| q.split_whitespace().skip(1).collect::<Vec<_>>().join(" "))
                .unwrap_or_else(|| "6".into());
            s.model
                .cards
                .retain(|c| !matches!(shelx::key(c).as_str(), "L.S." | "CGLS"));
            s.model.cards.push(format!("{key} {next}"));
            Ok(value(key).remember())
        }
        "ssm" => {
            let v = m.cards.iter().map(|c| shelx::key(c)).find(|k| {
                matches!(
                    k.as_str(),
                    "TREF" | "PATT" | "PHAN" | "TANG" | "TEXP" | "EEES" | "FIND"
                )
            });
            Ok(value(
                v.as_deref()
                    .or_else(|| {
                        m.metadata
                            .get("computing_structure_solution")
                            .map(String::as_str)
                    })
                    .unwrap_or(arg),
            ))
        }
        "env" => {
            let i = select::atom_id(m, arg)?;
            let mut sites = vec![];
            geometry::neighbors(m, &geometry::unit_sites(m), m.atoms[i].p, 5.5, |a, d| {
                if geometry::bonded_to(m, i, &a, d) {
                    sites.push((a.site, m.atoms[a.site].key()))
                }
            });
            if !second.eq_ignore_ascii_case("atoms") {
                let limit = m.atoms[i].cov()
                    + m.metadata
                        .get("geometry.delta")
                        .and_then(|x| number(x).ok())
                        .unwrap_or(0.5);
                for (j, b) in m.atoms.iter().enumerate().filter(|(_, a)| a.is_q()) {
                    let d = (m.cell.a * (b.p - m.atoms[i].p)).norm();
                    if d > 0.002 && d < limit {
                        sites.push((j, b.key()))
                    }
                }
            }
            sites.sort_by_key(|row| row.0);
            Ok(value(
                sites.into_iter().map(|q| q.1).collect::<Vec<_>>().join(" "),
            ))
        }
        "removese" => {
            ensure!(
                matches!(arg, "-1" | "~1" | "inv"),
                "RemoveSE(-1) 查询去除反演的子群"
            );
            Ok(value(symmetry_tools::remove_inversion(m)?))
        }
        "title" => {
            if t.is_empty() {
                Ok(value(&m.title))
            } else {
                s.model.title = t.join(" ");
                Ok(value(&s.model.title).remember())
            }
        }
        "filename" => Ok(value(
            file.file_stem().unwrap_or_default().to_string_lossy(),
        )),
        "fileext" => Ok(value(suffix(&session.name))),
        "filefull" => Ok(value(&session.name)),
        "filepath" => Ok(value(
            file.parent().unwrap_or(Path::new("")).to_string_lossy(),
        )),
        "isfiletype" => Ok(value(
            suffix(&session.name).eq_ignore_ascii_case(arg.trim_start_matches('.')),
        )),
        "isfileloaded" => Ok(value(!m.title.is_empty() || !m.atoms.is_empty())),
        "hasgui" => Ok(value(session.gui)),
        "extractcell" => {
            let source;
            let reference = if arg.is_empty() || arg.eq_ignore_ascii_case(&session.name) {
                m
            } else {
                let raw = session
                    .originals
                    .get(arg)
                    .context("请选择当前项目内的结构文件")?;
                source = io::read(arg, &String::from_utf8_lossy(raw))?;
                &source
            };
            Ok(value(io::instrument::extract_cell(reference)?.join(",")))
        }
        "crs" => {
            if !arg.eq_ignore_ascii_case("sg") {
                return Ok(value("n/a"));
            }
            if let Some(v) = m.metadata.get("crs.space_group") {
                return Ok(value(v));
            }
            let source = session
                .originals
                .iter()
                .find(|(name, _)| suffix(name) == "crs")
                .context("请载入 CRS 文件")?
                .1;
            let crs = io::instrument::crs(&String::from_utf8_lossy(source))?;
            Ok(value(
                crs.metadata
                    .get("crs.space_group")
                    .cloned()
                    .unwrap_or_default(),
            ))
        }
        "p4p" => {
            let key = format!("p4p.{}", arg.to_ascii_uppercase());
            if let Some(v) = m.metadata.get(&key) {
                return Ok(value(v));
            }
            let contents = session
                .originals
                .iter()
                .find(|(n, _)| suffix(n) == "p4p")
                .context("请载入 P4P 文件")?
                .1;
            Ok(value(
                io::instrument::p4p_get(&String::from_utf8_lossy(contents), arg)
                    .unwrap_or_default(),
            ))
        }
        "file.getname" => Ok(value(
            Path::new(arg)
                .file_stem()
                .unwrap_or_default()
                .to_string_lossy(),
        )),
        "file.getext" => Ok(value(
            Path::new(arg)
                .extension()
                .unwrap_or_default()
                .to_string_lossy(),
        )),
        "file.changeext" => Ok(value(
            Path::new(arg)
                .with_extension(second.trim_start_matches('.'))
                .to_string_lossy(),
        )),
        "file.getpath" => Ok(value(
            Path::new(arg)
                .parent()
                .unwrap_or(Path::new(""))
                .to_string_lossy(),
        )),
        "file.ospath" | "strdir" => Ok(value(
            arg.replace(['\\', '/'], std::path::MAIN_SEPARATOR_STR),
        )),
        "app.platform" => Ok(value(std::env::consts::OS)),
        "app.isdebugbuild" => Ok(value(cfg!(debug_assertions))),
        "getcompilationinfo" => Ok(value(format!(
            "Ariadne Studio {} {} {}",
            env!("CARGO_PKG_VERSION"),
            std::env::consts::OS,
            std::env::consts::ARCH
        ))),
        "xf.getincludedfiles" => Ok(value(session.originals.keys().collect::<Vec<_>>())),
        "xf.datacount" | "xf.dataname" | "xf.currentdata" | "cif" => {
            let blocks = source_file
                .as_deref()
                .and_then(|n| io::cif::blocks(&String::from_utf8_lossy(&session.originals[n])).ok())
                .unwrap_or_default();
            let current = blocks
                .iter()
                .position(|b| {
                    b.name.eq_ignore_ascii_case(
                        m.metadata.get("studio.cif_block").unwrap_or(&m.title),
                    )
                })
                .unwrap_or_default();
            if name == "xf.datacount" {
                return Ok(value(blocks.len().max(1)));
            }
            if name == "cif" {
                let tag = arg
                    .trim_start_matches('_')
                    .to_ascii_lowercase()
                    .replace('.', "_");
                if t.len() > 1 {
                    ensure!(
                        io::records::portable(&tag)
                            && !m.cif_tables.iter().any(|table| table.fields.contains(&tag)),
                        "请用相应的结构命令或表格编辑器修改 _{tag}"
                    );
                    if matches!(second, "?" | ".") {
                        s.model.metadata.remove(&tag);
                    } else {
                        s.model.metadata.insert(tag, second.into());
                    }
                    return Ok(value(second).remember());
                }
                let model = io::cif::blocks(&io::cif::write(m))?;
                let mut vals = model[0].col(&tag);
                if vals.is_empty()
                    && !io::records::portable(&tag)
                    && !tag.starts_with("refine_")
                    && !tag.starts_with("atom_site")
                    && !tag.starts_with("geom_")
                    && let Some(b) = blocks.get(current)
                {
                    vals = b.col(&tag)
                }
                return Ok(if vals.len() == 1 {
                    value(&vals[0])
                } else {
                    value(vals)
                });
            }
            if name == "xf.currentdata" && t.is_empty() {
                return Ok(value(current));
            }
            let i = arg.parse::<usize>()?;
            let b = blocks.get(i).context("CIF 数据块序号越界")?;
            if name == "xf.dataname" {
                return Ok(value(&b.name));
            }
            let model = io::cif::model(b)?;
            let data = Data::from_cif(&session.name, b)?;
            s.replace_model(model);
            s.data = data.map(Arc::new);
            s.mask = crate::solvent::Record::read(b).map(Arc::new);
            s.fab = Some(b.val(&["shelx_fab_file"]))
                .filter(|v| !v.is_empty())
                .map(|v| Arc::new(v.trim_start_matches(['\r', '\n']).to_string()));
            let fcf = b.val(&["shelx_fcf_file", "iucr_refine_fcf_details"]);
            if !fcf.is_empty() {
                s.fcf = Data::parse("embedded.fcf", fcf, 4).ok().map(Arc::new)
            }
            let mut ans = value(i).remember();
            ans.keep_map = false;
            Ok(ans)
        }
        "reducecell" => {
            ensure!(t.len() == 7, "ReduceCell(P,a,b,c,alpha,beta,gamma)");
            let c = Cell::new(values(&t[1..])?.try_into().unwrap())?;
            let red = crate::lattice::reduce(&c, arg.chars().next().context("缺少点阵符号")?)?;
            let mut out = red.cell.params.to_vec();
            out.push(red.cell.volume);
            Ok(value(out))
        }
        "xf.refinementinfo" => {
            let v = json!(m.metrics);
            Ok(if arg.is_empty() {
                value(v)
            } else {
                value(&v[arg.to_lowercase()])
            })
        }
        "ins" => {
            let k = arg.to_ascii_uppercase();
            let txt = io::write(m, "ins")?;
            let fields = txt
                .lines()
                .filter(|l| shelx::key(l) == k)
                .map(|l| l.split_once(char::is_whitespace).map_or("", |q| q.1.trim()))
                .collect::<Vec<_>>();
            Ok(value(fields.join("\n")))
        }
        "hklf" => Ok(value(m.hklf.split_whitespace().nth(1).unwrap_or("4"))),
        "hklsrc" => Ok(value(&s.data()?.name)),
        "sglist" => Ok(value(
            GROUPS
                .iter()
                .filter(|g| g.reference)
                .map(|g| &g.xhm)
                .collect::<Vec<_>>(),
        )),
        "sel" => Ok(value(s.key_list(&s.selection))),
        "getvar" => Ok(value(s.variables.get(arg).map_or(second, |v| v))),
        "isvar" => Ok(value(s.variables.contains_key(arg))),
        "setvar" => {
            ensure!(t.len() == 2, "SetVar(name,value)");
            s.variables.insert(arg.into(), second.into());
            Ok(value(second).remember())
        }
        "unsetvar" => {
            s.variables.remove(arg);
            Ok(value(arg).remember())
        }
        "strcmp" => Ok(value(match arg.cmp(second) {
            std::cmp::Ordering::Less => -1,
            std::cmp::Ordering::Equal => 0,
            std::cmp::Ordering::Greater => 1,
        })),
        "ostr.add" => Ok(value(t.join(""))),
        "ostr.eq" => Ok(value(arg == second)),
        "ostr.toupper" => Ok(value(arg.to_uppercase())),
        "ostr.tolower" => Ok(value(arg.to_lowercase())),
        "ostr.like" => {
            let pat = regex::escape(second)
                .replace("\\*", ".*")
                .replace("\\?", ".");
            Ok(value(
                regex::Regex::new(&format!("(?i)^{pat}$"))?.is_match(arg),
            ))
        }
        "haddcount" => {
            let mut tmp = s.clone();
            let n = m.atoms.len();
            let _ = hydrogen::run(&mut tmp, "hadd", t);
            Ok(value(tmp.model.atoms.len().saturating_sub(n)))
        }
        "xf.endupdate" => {
            s.model.validate()?;
            Ok(value(true))
        }
        "xf.analysis.analyseueq" => {
            let mut atoms = m
                .atoms
                .iter()
                .filter(|a| !a.is_h() && !a.is_q())
                .map(|a| a.u)
                .collect::<Vec<_>>();
            ensure!(!atoms.is_empty(), "没有非氢原子");
            atoms.sort_by(f64::total_cmp);
            let median = atoms[atoms.len() / 2];
            let mean = atoms.iter().sum::<f64>() / atoms.len() as f64;
            Ok(value(
                json!({"mean":mean,"median":median,"high":m.atoms.iter().filter(|a|!a.is_q()&&!a.is_h()&&a.u>median*2.).map(Atom::key).collect::<Vec<_>>()}),
            ))
        }
        "xf.analysis.scale" => Ok(value(
            scattering::evaluate(m, s.data()?, true, s.fab.as_deref().map(String::as_str))?.scale,
        )),
        "xf.analysis.trim" => super::view::run(s, "trim", t),
        _ => xyz_and_cell(s, name, t),
    }
}
fn invoke(session: &mut Session, name: &str, body: &str, level: usize) -> Result<Answer> {
    ensure!(level < 16, "表达式嵌套超过 16 层");
    let mut args = vec![];
    for arg in arguments(body)? {
        let text = if let Some((key, inner)) = parse(arg) {
            let ans = invoke(session, &key, inner, level + 1)?;
            ensure!(!ans.edit, "修改操作应单独执行");
            ans.message
        } else if arg.len() >= 2
            && (arg.starts_with('"') && arg.ends_with('"')
                || arg.starts_with('\'') && arg.ends_with('\''))
        {
            arg[1..arg.len() - 1].to_owned()
        } else {
            arg.to_owned()
        };
        args.push(text)
    }
    call(
        session,
        name,
        &args.iter().map(String::as_str).collect::<Vec<_>>(),
    )
}
pub fn expression(session: &mut Session, line: &str) -> Result<Option<Answer>> {
    let Some((name, body)) = parse(line) else {
        return Ok(None);
    };
    invoke(session, &name, body, 0).map(Some)
}
pub fn expand(session: &mut Session, line: &str) -> Result<Option<String>> {
    if !line.contains('(') {
        return Ok(None);
    }
    let mut pos = 0;
    let mut quote = None;
    let mut first = 0;
    let mut key = None;
    let mut depth = 0;
    let mut out = String::new();
    for (i, c) in line.char_indices() {
        if quote.is_some() {
            if quote == Some(c) {
                quote = None
            }
            continue;
        }
        if matches!(c, '"' | '\'') {
            quote = Some(c);
            continue;
        }
        if c == '(' {
            if depth == 0 {
                let start = line[..i]
                    .rfind(|c: char| !c.is_ascii_alphanumeric() && !matches!(c, '_' | '.'))
                    .map_or(0, |j| j + line[j..].chars().next().unwrap().len_utf8());
                let name = line[start..i].to_ascii_lowercase();
                if !syntax(&name) {
                    continue;
                }
                out += &line[pos..start];
                first = i + 1;
                key = Some(name);
            }
            depth += 1;
        } else if c == ')' && depth > 0 {
            depth -= 1;
            if depth == 0 {
                let v = invoke(session, key.as_deref().unwrap(), &line[first..i], 0)?;
                ensure!(!v.edit, "带副作用的函数需要单独执行");
                out += &v.message;
                pos = i + 1;
                ensure!(out.len() < 100_000, "函数结果过长")
            }
        }
    }
    ensure!(depth == 0, "请补全函数括号");
    if pos == 0 {
        return Ok(None);
    }
    out += &line[pos..];
    Ok(Some(out))
}
