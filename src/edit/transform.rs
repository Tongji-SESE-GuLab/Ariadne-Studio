use super::{
    select::{ids, required},
    *,
};
use crate::{geometry::*, reflections};
use std::collections::{HashMap, HashSet, VecDeque};

pub fn change_basis(s: &mut State, k: M) -> Result<()> {
    ensure!(
        (k.determinant().abs() - 1.).abs() < 1e-7,
        "请使用行列式为 ±1 的换轴矩阵，扩大晶胞请用 supercell"
    );
    change_lattice(s, k)
}

/// Keep fixed partial structure factors in the coordinate frame of the model.
/// A hand change uses conjugation because the solvent density is real.
fn carry_mask(s: &mut State, k: M, x: M, d: V, conjugate: bool) -> Result<()> {
    if let Some(record) = &mut s.mask {
        for cavity in &mut Arc::make_mut(record).components {
            if let Some(p) = cavity.centroid {
                cavity.centroid = Some(wrap(x * V::from(p) + d).into())
            }
        }
    }
    if let Some(f) = &s.fab {
        let mut next = crate::native::observations::transform_fab(f, k, d, conjugate)?;
        if let Some(r) = &s.mask
            && crate::solvent::Record::from_fab(f).is_some()
        {
            next.push_str("data_solvent\n");
            r.write(&s.model, &mut next)?;
        }
        s.fab = Some(Arc::new(next));
    }
    Ok(())
}
fn change_lattice(s: &mut State, k: M) -> Result<()> {
    let inv = k.try_inverse().context("重指标矩阵不可逆")?;
    let x = inv.transpose();
    let ratio = k.determinant().abs();
    let m = &mut s.model;
    let old = m.cell.a * k.transpose();
    let c = Cell::from_matrix(old)?;
    let rot = c.a * old.try_inverse().unwrap();
    let mut ops = vec![];
    for op in &m.ops {
        let r = x * op.r * k.transpose();
        ensure!(
            r.iter().all(|f| (f - f.round()).abs() < 1e-7),
            "新基底下操作不是整数"
        );
        let new = Op {
            r: r.map(|v| v.round()),
            t: wrap(x * op.t),
        };
        if !ops.iter().any(|a: &Op| a.eq_mod(&new)) {
            ops.push(new)
        }
    }
    ensure!(
        (ops.len() as f64 - ratio * m.ops.len() as f64).abs() < 1e-7,
        "变换后的操作数与原胞体积不匹配"
    );
    let map = |d: &mut Option<Arc<reflections::Data>>| -> Result<usize> {
        let Some(data) = d else { return Ok(0) };
        let mut clean = (**data).clone();
        let mut lost = 0;
        if ratio < 1. - 1e-7 {
            ensure!(data.format != 5, "分畴数据需要先统一各畴的指标");
            clean.rows.retain(|r| {
                let fractional = (k * v(r.h)).iter().any(|q| (q - q.round()).abs() > 1e-6);
                if fractional && m.is_absent(r.h) {
                    lost += 1;
                    false
                } else {
                    true
                }
            });
            ensure!(!clean.rows.is_empty(), "新原胞没有可用的整数反射");
        }
        *d = Some(Arc::new(reflections::reindex(&clean, k)?));
        Ok(lost)
    };
    let lost = map(&mut s.data)?;
    map(&mut s.fcf)?;
    if lost > 0 {
        m.notes.push(format!(
            "原胞变换排除 {lost} 条非整数指标的系统消光记录，原始文件和撤销历史保留"
        ))
    }
    crate::native::shared::change_frame(m, rot, &c, x)?;
    crate::measure::change_frame(m, x, k.transpose(), V::zeros(), rot);
    for a in &mut m.atoms {
        a.p = x * a.p;
        if let Some(su) = a.sigma {
            a.sigma = Some((x.map(|t| t * t) * su.map(|q| q * q)).map(f64::sqrt))
        }
        let fixed = a.fixed;
        for j in 0..3 {
            a.fixed[j] = (0..3).all(|k| x[(j, k)].abs() < 1e-8 || fixed[k])
        }
        a.coord_code = [None; 3];
        if a.aniso.is_some() {
            a.u_code = [None; 6];
            a.aniso = Some(c.cif_u(rot * a.u_cart(&m.cell) * rot.transpose()));
            a.aniso_su = None
        }
    }
    for line in &mut m.cards {
        let t = line.split_whitespace().collect::<Vec<_>>();
        match io::shelx::key(line).as_str() {
            "EQIV" if t.len() >= 3 => {
                let op = Op::parse(&t[2..].join(""))?;
                let new = Op {
                    r: x * op.r * k.transpose(),
                    t: x * op.t,
                };
                *line = format!("EQIV {} {}", t[1], new.xyz());
            }
            "TWIN" if t.len() >= 10 => {
                let law = M::from_row_slice(&values(&t[1..10])?);
                let a = k * law * inv;
                *line = format!(
                    "TWIN {} {}",
                    a.transpose()
                        .as_slice()
                        .iter()
                        .map(|q| q.to_string())
                        .collect::<Vec<_>>()
                        .join(" "),
                    t.get(10).unwrap_or(&"2")
                );
            }
            _ => (),
        }
    }
    m.ops = ops;
    m.group = match_group(&m.ops)
        .map(|g| g.xhm.clone())
        .unwrap_or("Custom".into());
    m.z *= ratio;
    for n in &mut m.unit {
        *n *= ratio
    }
    if let Some(scale) = m.fvar.first_mut() {
        *scale /= ratio
    }
    let su = m.cell_su();
    m.extra.retain(|l| io::shelx::key(l) != "ZERR");
    if su.iter().any(|q| *q > 0.) {
        let mut variance = [0.; 6];
        for i in 0..6 {
            if su[i] <= 0. {
                continue;
            }
            let mut lo = m.cell.params;
            let mut hi = lo;
            lo[i] -= 1e-5;
            hi[i] += 1e-5;
            let low = Cell::from_matrix(Cell::new(lo)?.a * k.transpose())?;
            let high = Cell::from_matrix(Cell::new(hi)?.a * k.transpose())?;
            for (j, v) in variance.iter_mut().enumerate() {
                *v += ((high.params[j] - low.params[j]) * su[i] / 2e-5).powi(2)
            }
        }
        m.extra.push(format!(
            "ZERR {} {}",
            m.z,
            variance.map(|x| format!("{:.10}", x.sqrt())).join(" ")
        ));
    }
    crate::morphology::reindex(m, k)?;
    m.cell = c;
    m.xyz_cov = None;
    if !m.image_bonds.is_empty() {
        io::scoped::rebuild_topology(m)
    }
    m.omit = m
        .omit
        .iter()
        .filter_map(|&h| {
            let new = k * v(h);
            new.iter()
                .all(|q| (q - q.round()).abs() < 1e-6)
                .then(|| new.map(|x| x.round() as i32).into())
        })
        .collect();
    if (ratio - 1.).abs() < 1e-7 {
        carry_mask(s, k, x, V::zeros(), false)?;
    } else if s.mask.is_some() || s.fab.is_some() || crate::solvent::active(&s.model) {
        s.clear_mask();
        s.model.notes.push("转换原胞后请重新生成溶剂掩膜".into())
    }
    s.view.packing = Default::default();
    s.view.orientation = None;
    Ok(())
}
fn expand(s: &mut State, ns: [usize; 3]) -> Result<()> {
    let m = &s.model;
    let n = ns.iter().product::<usize>();
    let unit = unit_sites(m);
    ensure!(
        n > 0 && n.saturating_mul(unit.len()) < 150_000,
        "超晶胞原子数超出范围"
    );
    let dims = V::from(ns.map(|x| x as f64));
    let cell = Cell::from_matrix(m.cell.a * M::from_diagonal(&dims))?;
    let mut copy = Model::new(&m.title, cell, vec![Op::identity()]);
    copy.wavelength = m.wavelength;
    copy.z = n as f64 * m.z;
    let mut counters = BTreeMap::<String, usize>::new();
    for x in 0..ns[0] {
        for y in 0..ns[1] {
            for z in 0..ns[2] {
                for site in &unit {
                    let mut a = m.atoms[site.site].clone();
                    let index = counters.entry(a.el.clone()).or_default();
                    *index += 1;
                    a.label = format!("{}{}", a.el, index);
                    a.resi.clear();
                    a.sof = None;
                    a.afix = 0;
                    a.u_link = None;
                    a.coord_code = [None; 3];
                    a.u_code = [None; 6];
                    a.sigma = None;
                    a.p = (site.frac + V::new(x as f64, y as f64, z as f64)).component_div(&dims);
                    if a.aniso.is_some() {
                        a.aniso = Some(copy.cell.cif_u(tensor(site.u)))
                    }
                    copy.atoms.push(a);
                }
            }
        }
    }
    copy.sfac = m.sfac.clone();
    copy.fix_unit();
    copy.notes
        .push("已生成独立 P 1 位点，位点关联指令保留在上一步".into());
    if n == 1 {
        copy.hklf = m.hklf.clone();
        copy.omit = m.omit.clone();
        copy.fvar = m.fvar.iter().copied().take(1).collect();
        copy.extra = m
            .extra
            .iter()
            .filter(|l| io::shelx::key(l) == "ZERR")
            .cloned()
            .collect();
        copy.cards = m
            .cards
            .iter()
            .filter(|l| {
                matches!(
                    io::shelx::key(l).as_str(),
                    "L.S."
                        | "TEMP"
                        | "SIZE"
                        | "WGHT"
                        | "SHEL"
                        | "OMIT"
                        | "MERG"
                        | "DISP"
                        | "TWIN"
                        | "BASF"
                        | "ACTA"
                        | "LIST"
                        | "FMAP"
                        | "PLAN"
                )
            })
            .cloned()
            .collect();
    } else {
        s.data = None;
        s.fcf = None
    }
    copy.extra.extend(
        m.extra
            .iter()
            .filter(|l| io::shelx::key(l) == "SFAC")
            .cloned(),
    );
    if n > 1 {
        copy.cards.extend(
            m.cards
                .iter()
                .filter(|l| io::shelx::key(l) == "DISP")
                .cloned(),
        )
    }
    for key in ["crs.faces", "crs.mm"] {
        if let Some(v) = m.metadata.get(key) {
            copy.metadata.insert(key.to_owned(), v.clone());
        }
    }
    crate::morphology::reindex(&mut copy, M::from_diagonal(&dims))?;
    m.probe().set(&mut copy);
    s.replace_model(copy);
    s.clear_mask();
    Ok(())
}
fn compact(s: &mut State, sel: &[usize], wrap_all: bool) -> Result<()> {
    let m = &mut s.model;
    let mut frames = vec![Op::identity(); m.atoms.len()];
    if wrap_all {
        for &i in sel {
            frames[i].t = -m.atoms[i].p.map(f64::floor)
        }
        return symmetry_tools::reframe(m, &frames);
    }
    let mut inside = sel
        .iter()
        .copied()
        .filter(|i| !m.atoms[*i].is_q())
        .collect::<BTreeSet<_>>();
    let centre = V::repeat(0.5);
    let mut pivot = None;
    ensure!(
        inside
            .len()
            .saturating_mul(inside.len())
            .saturating_mul(m.ops.len())
            < 50_000_000,
        "请先选取少量片段"
    );
    while let Some(&seed) = inside.first() {
        let q = pivot.unwrap_or(centre);
        let mut best = f64::INFINITY;
        let mut chosen = seed;
        let mut alt = V::zeros();
        for &i in &inside {
            let (_, d, len) = m.cell.closest(m.atoms[i].p - q);
            if len < best {
                chosen = i;
                best = len;
                alt = q + m.cell.inv * d;
            }
        }
        frames[chosen].t = (alt - m.atoms[chosen].p).map(f64::round);
        inside.remove(&chosen);
        let mut queue = VecDeque::from([chosen]);
        let mut sum = V::zeros();
        let mut n = 0;
        while let Some(i) = queue.pop_front() {
            let p = frames[i].apply(m.atoms[i].p);
            sum += p;
            n += 1;
            let mut assigned = vec![];
            for &j in &inside {
                let mut result = None;
                for (op, g) in m.ops.iter().enumerate() {
                    let (shift, d, len) = m.cell.closest(g.apply(m.atoms[j].p) - p);
                    if can_bond(m, i, j, len, op != identity(m) || shift != [0; 3])
                        && result.is_none_or(|(x, _, _)| x > len)
                    {
                        result = Some((len, op, p + m.cell.inv * d))
                    }
                }
                if let Some((_, op, pos)) = result {
                    let g = &m.ops[op];
                    frames[j] = Op {
                        r: g.r,
                        t: g.t + (pos - g.apply(m.atoms[j].p)).map(f64::round),
                    };
                    assigned.push(j)
                }
            }
            for j in assigned {
                inside.remove(&j);
                queue.push_back(j)
            }
        }
        if pivot.is_none() {
            pivot = Some(sum / (n as f64))
        }
    }
    symmetry_tools::reframe(m, &frames)
}
pub fn overlay(s: &mut State, name: &str, m: Model) -> Result<Answer> {
    ensure!(s.view.overlays.len() < 20, "叠合数量已达上限");
    m.validate()?;
    let c = |m: &Model| {
        centre(
            &m.atoms
                .iter()
                .filter(|a| !a.is_q())
                .map(|a| m.cell.a * a.p)
                .collect::<Vec<_>>(),
        )
    };
    let offset = c(&s.model)? - c(&m)?;
    s.view.overlays.push(Overlay {
        name: name.into(),
        model: Arc::new(m),
        rot: M::identity(),
        offset,
        rmsd: None,
    });
    Ok(Answer::say("已按几何中心叠合，可用 match 拟合").remember())
}
fn overlay_fit(s: &mut State, args: &[&str]) -> Result<Answer> {
    use crate::matching::{self, Options};
    let k = args
        .iter()
        .find_map(|x| x.strip_prefix("-o="))
        .and_then(|x| x.parse::<usize>().ok())
        .unwrap_or(1);
    let t = args
        .iter()
        .copied()
        .filter(|a| !a.starts_with('-') || *a == "--")
        .collect::<Vec<_>>();
    let opt = Options::new(args);
    if args.contains(&"-u") {
        s.view.overlays.retain(|x| x.name != "Fit");
        return Ok(Answer::say("已退出匹配视图").remember());
    }
    let second = s
        .view
        .overlays
        .get(k.wrapping_sub(1))
        .filter(|o| o.name != "Fit");
    let m = &s.model;
    let b = second.map_or(m, |x| &x.model);
    let f = if let Some(i) = t.iter().position(|&s| matches!(s, "|" | "with" | "--")) {
        let to = required(s, &t[..i])?;
        let from = t[i + 1..]
            .iter()
            .map(|x| select::atom_id(b, x))
            .collect::<Result<Vec<_>>>()?;
        matching::fit(m, b, &to, &from, opt)?
    } else if second.is_some() {
        let valid = |a: &Atom| !a.is_q() && !(a.is_h() && opt.skip_h);
        let select = if t.is_empty() && s.selection.is_empty() {
            (0..m.atoms.len()).filter(|&i| valid(&m.atoms[i])).collect()
        } else {
            required(s, &t)?
        };
        let other = (0..b.atoms.len())
            .filter(|&i| valid(&b.atoms[i]))
            .collect::<Vec<_>>();
        let mapped = if args.contains(&"-labels") {
            None
        } else {
            matching::equivalent(m, b, &select, &other, opt).ok()
        };
        if let Some(f) = mapped {
            f
        } else {
            let labels = other
                .iter()
                .map(|&i| (b.atoms[i].key().to_ascii_uppercase(), i))
                .collect::<HashMap<_, _>>();
            let pairs = select
                .iter()
                .filter_map(|&i| Some((i, *labels.get(&m.atoms[i].key().to_ascii_uppercase())?)))
                .collect::<Vec<_>>();
            ensure!(pairs.len() >= 3, "请用 match A B C | D E F 指定两组对应点");
            let (to, from): (Vec<_>, Vec<_>) = pairs.into_iter().unzip();
            matching::fit(m, b, &to, &from, opt)?
        }
    } else {
        matching::pair(m, &ids(s, &t)?, opt)?
    };
    let matches = f
        .target
        .iter()
        .zip(&f.source)
        .map(|(&i, &j)| [m.atoms[i].key(), b.atoms[j].key()])
        .collect::<Vec<_>>();
    let result = json!({"rmsd":f.rmsd,"rmsd_su":f.rmsd_su(m,b,opt.mass),"rotation":f.rotation,"offset":f.offset,"pairs":matches,
        "deviations":f.distances,"visited":f.visited,"truncated":f.truncated,"mirror":f.rotation.determinant()<0.,"mass_weighted":opt.mass});
    let external = second.is_some();
    if let Some(arg) = args.iter().find(|x| **x == "-n" || x.starts_with("-n=")) {
        let ext = arg
            .strip_prefix("-n=")
            .unwrap_or(if external { "" } else { "A" });
        let mut changes = BTreeMap::new();
        let mut modified = vec![];
        for (&i, &j) in f.target.iter().zip(&f.source) {
            let a = &m.atoms[i];
            let orig = &b.atoms[j].label;
            let label = if let Some(val) = ext.strip_prefix('$') {
                format!(
                    "{}{val}{}",
                    a.el,
                    orig.trim_start_matches(|c: char| c.is_ascii_alphabetic())
                )
            } else if let Some(val) = ext.strip_prefix('-') {
                format!(
                    "{}{val}",
                    orig.trim_end_matches(|c: char| c.is_ascii_alphabetic())
                )
            } else {
                format!("{orig}{ext}")
            };
            let mut copy = a.clone();
            copy.label = label.clone();
            changes.insert(a.key().to_ascii_uppercase(), copy.key());
            modified.push((i, label))
        }
        for (i, label) in modified {
            s.model.atoms[i].label = label
        }
        edit_atoms::rewrite(&mut s.model, &changes);
    } else if external {
        let file = &mut s.view.overlays[k - 1];
        file.rot = f.rotation;
        file.offset = f.offset;
        file.rmsd = Some(f.rmsd);
    } else if args.contains(&"-a") || t.is_empty() && s.selection.is_empty() {
        let mut copy = m.clone();
        copy.atoms = f.source.iter().map(|&i| m.atoms[i].clone()).collect();
        copy.bond_orders.clear();
        copy.bonds.clear();
        copy.exclude.clear();
        copy.imported_bonds.clear();
        copy.image_bonds.clear();
        copy.xyz_cov = None;
        s.view.overlays.retain(|o| o.name != "Fit");
        s.view.overlays.push(Overlay {
            name: "Fit".into(),
            model: Arc::new(copy),
            rot: f.rotation,
            offset: f.offset,
            rmsd: Some(f.rmsd),
        })
    } else {
        return Ok(Answer::data(format!("对应点 RMSD {:.5} Å", f.rmsd), result));
    }
    Ok(Answer::data(format!("叠合 RMSD {:.5} Å", f.rmsd), result).remember())
}
/// Translate each touched periodic component once. Integer translations
/// change its ASU image, so transform EQIV references with their sites.
fn push(s: &mut State, t: &[&str]) -> Result<Answer> {
    let (delta, terms) = if let Some(first) = t.first().filter(|x| x.contains([' ', ','])) {
        let words = first
            .split([' ', ','])
            .filter(|x| !x.is_empty())
            .collect::<Vec<_>>();
        (vector(&words)?, &t[1..])
    } else {
        ensure!(t.len() >= 3, "push Δx Δy Δz [原子…]");
        (vector(&t[..3])?, &t[3..])
    };
    ensure!(
        delta.abs().sum() <= 6. + 1e-8,
        "片段平移的三个分量绝对值之和不可超过 6"
    );
    let seeds = required(s, terms)?.into_iter().collect::<BTreeSet<_>>();
    let mut members = seeds.clone();
    for component in crate::network::unique_components(&s.model)? {
        if component.sites.iter().any(|i| seeds.contains(i)) {
            members.extend(component.sites)
        }
    }
    let integer = delta.iter().all(|x| (x - x.round()).abs() < 1e-9);
    let m = &mut s.model;
    let mut frames = vec![Op::identity(); m.atoms.len()];
    if integer {
        let old = m.atoms.iter().map(|a| a.sigma).collect::<Vec<_>>();
        for &i in &members {
            frames[i].t = delta.map(f64::round)
        }
        symmetry_tools::reframe(m, &frames)?;
        for (a, sigma) in m.atoms.iter_mut().zip(old) {
            a.sigma = sigma;
        }
        s.picked.clear();
        s.view.lines.clear();
        s.view.tools.clear();
    } else {
        for &i in &members {
            let a = &m.atoms[i];
            let p = a.p + delta;
            ensure!(
                m.mult(p) == m.mult(a.p),
                "{} 的位置多重度将变化，请单独检查该位点",
                a.key()
            );
            let a = &mut m.atoms[i];
            a.p = p;
            a.coord_code = [None; 3];
            a.sigma = None;
        }
        io::scoped::rebuild_topology(m);
    }
    let message = format!("已平移片段中的 {} 个位点", members.len());
    Ok(if integer {
        Answer::say(message).remember()
    } else {
        Answer::mutation(message)
    })
}

pub fn run(s: &mut State, cmd: &str, t: &[&str]) -> Result<Answer> {
    let arg = t.first().copied().unwrap_or_default();
    match cmd {
        "push" => return push(s, t),
        "testsymm" | "findsymm" | "symmetrize" => {
            let eps = t
                .iter()
                .find_map(|x| x.strip_prefix("-e="))
                .map(number)
                .transpose()?
                .unwrap_or(0.10);
            let found = crate::recognize::recognize(
                &s.model,
                eps,
                cmd == "symmetrize" || t.contains(&"-h"),
            )?;
            if cmd != "symmetrize" {
                return Ok(Answer::data(
                    format!("找到 {} 个坐标对称操作", found.operations.len()),
                    found.info,
                ));
            }
            let name = t
                .iter()
                .filter(|x| !x.starts_with('-'))
                .copied()
                .collect::<Vec<_>>()
                .join(" ");
            let (g, shift, _) = if !name.is_empty() {
                let wanted = group(&name).context("未知的空间群")?;
                found
                    .candidates
                    .iter()
                    .find(|(g, _, _)| g.xhm == wanted.xhm)
                    .context("目标操作与当前模型不符")?
            } else {
                found.candidates.first().context("没有匹配的空间群")?
            };
            ensure!(g.ops.len() > 1, "没有可合并的等价位点");
            let model = crate::recognize::project(&s.model, g, *shift, eps)?;
            let count = model.atoms.len();
            let invalidate = s.fcf.is_some() || s.fab.is_some() || s.mask.is_some();
            s.replace_model(model);
            if invalidate {
                s.clear_mask();
                s.model.notes.push("改变原点后请重新生成 FCF / FAB".into())
            }
            return Ok(Answer::mutation(format!(
                "合并至 {} 的 {count} 个独立位点",
                g.xhm
            )));
        }
        "reducecell" | "niggli" | "primitive" => {
            let kind = crate::lattice::centering(&s.model);
            let reduced = if cmd == "primitive" {
                let basis = crate::lattice::primitive(kind)?;
                crate::lattice::Reduction {
                    cell: Cell::from_matrix(s.model.cell.a * basis)?,
                    basis,
                    cycles: 0,
                    lattice: kind,
                }
            } else {
                crate::lattice::reduce(&s.model.cell, kind)?
            };
            let info = reduced.info();
            if !t.contains(&"-a") && !t.contains(&"apply") {
                return Ok(Answer::data("预览约化原胞与重指标矩阵，添加 -a 采用", info));
            }
            change_lattice(s, reduced.basis.transpose())?;
            let mut answer = Answer::data("已变换晶胞、坐标、位移和反射指标", info);
            answer.edit = true;
            return Ok(answer);
        }
        "reindex" | "transform" => {
            ensure!(t.len() == 9, "按行提供 3 × 3 重指标矩阵");
            change_basis(s, M::from_row_slice(&values(t)?))?
        }
        "sg" | "changesg" | "sgs" => {
            if t.is_empty() {
                return Ok(Answer::data(
                    "空间群",
                    json!({"name":s.model.group,"operations":s.model.ops.iter().map(Op::xyz).collect::<Vec<_>>()}),
                ));
            }
            let g = group(&t.join(" ")).context("未知的 Hermann–Mauguin 符号或国际表编号")?;
            let ops = group_ops(g);
            s.check_mask_frame(&s.model.cell.clone(), &ops);
            s.model.ops = ops;
            s.model.group = g.xhm.clone();
            s.view.packing = Default::default();
            for a in &mut s.model.atoms {
                a.sof = None;
            }
        }
        "cellset" => {
            ensure!(t.len() == 6 || t.len() == 7, "cellset [波长] a b c α β γ");
            let nums = values(t)?;
            let cell = Cell::new(nums[nums.len() - 6..].try_into().unwrap())?;
            s.check_mask_frame(&cell, &s.model.ops.clone());
            s.model.cell = cell;
            if nums.len() == 7 {
                s.model.wavelength = nums[0]
            }
            for a in &mut s.model.atoms {
                if let Some(u) = a.aniso {
                    a.u = s.model.cell.cart_u(u).trace() / 3.
                }
            }
        }
        "p1" => expand(s, [1; 3])?,
        "supercell" => {
            ensure!(t.len() == 3, "supercell na nb nc");
            let mut ns = [0; 3];
            for i in 0..3 {
                ns[i] = t[i].parse()?;
                ensure!((1..=20).contains(&ns[i]), "每个方向为 1 至 20 倍")
            }
            expand(s, ns)?
        }
        "origin" | "inv" => {
            let delta = if t.is_empty() { V::zeros() } else { vector(t)? };
            let f = if cmd == "inv" { -1. } else { 1. };
            carry_mask(s, M::identity(), M::identity() * f, delta, f < 0.)?;
            if f < 0. {
                let c = s.model.cell.clone();
                crate::native::shared::change_frame(
                    &mut s.model,
                    -M::identity(),
                    &c,
                    -M::identity(),
                )?;
            }
            crate::measure::change_frame(
                &mut s.model,
                M::identity() * f,
                M::identity() * f,
                delta,
                M::identity() * f,
            );
            for a in &mut s.model.atoms {
                a.p = a.p * f + delta;
                a.coord_code = [None; 3];
            }
            for o in &mut s.model.ops {
                o.t = wrap(o.t * f + delta - o.r * delta)
            }
            for card in &mut s.model.cards {
                if io::shelx::key(card) != "EQIV" {
                    continue;
                }
                let mut pieces = card.split_whitespace().skip(1);
                let key = pieces.next().context("EQIV 缺少编号")?;
                let mut o = Op::parse(&pieces.collect::<String>())?;
                o.t = o.t * f + delta - o.r * delta;
                *card = format!("EQIV {key} {}", o.xyz());
            }
            if !s.model.image_bonds.is_empty() {
                io::scoped::rebuild_topology(&mut s.model)
            }
            s.model.group = match_group(&s.model.ops)
                .map(|g| g.xhm.clone())
                .unwrap_or_else(|| "Custom".into());
        }
        "wrap" | "compaq" | "fuse" => {
            let a = t
                .iter()
                .copied()
                .filter(|x| !x.starts_with('-'))
                .collect::<Vec<_>>();
            let sel = if a.is_empty() {
                (0..s.model.atoms.len()).collect()
            } else {
                required(s, &a)?
            };
            if cmd == "fuse" {
                s.view.packing = Default::default();
                s.picked.clear();
                return Ok(Answer::say("已收回对称等价原子"));
            }
            compact(s, &sel, cmd == "wrap")?;
        }
        "match" | "fit" | "align" => return overlay_fit(s, t),
        "ofiledelete" | "ofiledel" | "ofileswap" => {
            let index = arg.parse::<usize>().unwrap_or(1);
            ensure!(
                index > 0 && index <= s.view.overlays.len(),
                "请指定现有叠合结构的编号"
            );
            if cmd == "ofileswap" {
                ensure!(
                    s.data.is_none() && s.fcf.is_none(),
                    "请在没有配套反射的项目中交换活动结构"
                );
                let item = &mut s.view.overlays[index - 1];
                let old = std::mem::replace(&mut item.model, Arc::new(s.model.clone()));
                item.name = s.model.title.clone();
                item.rot = M::identity();
                item.offset = V::zeros();
                item.rmsd = None;
                s.replace_model((*old).clone());
                s.clear_mask();
            } else {
                s.view.overlays.remove(index - 1);
            }
            return Ok(Answer::say("已更新叠合结构").remember());
        }
        "adopt" => {
            let v = s.picked.clone();
            ensure!(!v.is_empty(), "请先点选对称等价位点");
            let mut seen = HashSet::new();
            for x in v {
                ensure!(seen.insert(x.site), "同一位点只能采用一个等价图像");
                let a = &mut s.model.atoms[x.site];
                a.p = x.frac;
                if a.aniso.is_some() {
                    a.aniso = Some(s.model.cell.cif_u(tensor(x.u)))
                }
            }
            s.view.packing = Default::default();
        }
        _ => bail!("未知变换 {cmd}"),
    }
    Ok(Answer::mutation(format!("已完成 {cmd}")))
}
