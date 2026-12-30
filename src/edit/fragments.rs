//! Rigid placement in Cartesian space with explicit staging for imported references.
use super::*;
use nalgebra::Rotation3;

#[derive(Default, Debug)]
struct Placement {
    part: Option<i32>,
    occupancy: Option<f64>,
    centre: Option<V>,
    invert: bool,
    distance: Option<f64>,
    afix: Option<i32>,
    replace: bool,
    residue: Option<i32>,
    original: bool,
}
impl Placement {
    fn parse(args: &[&str]) -> Result<Self> {
        let mut opts = Self::default();
        for item in args {
            let (key, arg) = item.split_once('=').unwrap_or((item, ""));
            match key.to_ascii_lowercase().as_str() {
                "-i" => opts.invert = true,
                "-d" => {
                    let v = if arg.is_empty() { 0.02 } else { number(arg)? };
                    ensure!(v > 0., "距离标准差须为正");
                    opts.distance = Some(v)
                }
                "-o" => {
                    let v = number(arg)?;
                    ensure!(v > 0. && v <= 1., "占位率应大于 0 且不超过 1");
                    opts.occupancy = Some(v)
                }
                "-p" => opts.part = Some(arg.parse().context("-p=组号")?),
                "-r" => opts.residue = Some(arg.parse().context("-r=残基编号")?),
                "-a" => {
                    let code = if arg.is_empty() { 6 } else { arg.parse()? };
                    ensure!(
                        matches!(
                            code,
                            0 | 6 | 9 | 56 | 59 | 66 | 69 | 76 | 79 | 106 | 109 | 116 | 119
                        ),
                        "请指定刚体 AFIX 代码，如 -a=6"
                    );
                    if code > 0 {
                        opts.afix = Some(code)
                    }
                }
                "-at" => opts.centre = Some(vector(&arg.split(',').collect::<Vec<_>>())?),
                "-keep" => opts.original = true,
                "-c" => (),
                "-replace" => opts.replace = true,
                _ => bail!("未知片段选项 {item}"),
            }
        }
        ensure!(
            opts.afix.is_none() || opts.distance.is_none(),
            "刚体约束已保持内部距离，-a 与 -d 请选择一项"
        );
        ensure!(
            opts.centre.is_none() || !opts.original,
            "-at 与 -keep 只能使用一个"
        );
        Ok(opts)
    }
}
fn next_part(m: &Model) -> Result<i32> {
    let max = m
        .atoms
        .iter()
        .map(|a| a.part.unsigned_abs())
        .max()
        .unwrap_or(0);
    ensure!(max < 999, "无序组编号已满");
    Ok(max as i32 + 1)
}

fn internal_distances(m: &mut Model, edges: &[(usize, usize)], sigma: f64) -> Result<usize> {
    let mut graph = BTreeMap::<usize, Vec<usize>>::new();
    let mut pairs = BTreeMap::new();
    for &(i, j) in edges {
        graph.entry(i).or_default().push(j);
        graph.entry(j).or_default().push(i);
        pairs.insert(pair(i, j), true);
    }
    for neighbors in graph.values() {
        ensure!(neighbors.len() < 256, "片段中单点连键过多，请检查原始距离");
        for (q, &i) in neighbors.iter().enumerate() {
            for &j in &neighbors[..q] {
                pairs.entry(pair(i, j)).or_insert(false);
            }
        }
    }
    for (&(i, j), &bond) in &pairs {
        let (a, b) = (&m.atoms[i], &m.atoms[j]);
        let d = (m.cell.a * (a.p - b.p)).norm();
        ensure!(d > 0.01, "片段有重合位点 {}、{}", a.key(), b.key());
        let (code, su) = if bond {
            ("DFIX", sigma)
        } else {
            ("DANG", sigma * 2.)
        };
        m.cards
            .push(format!("{code} {d:.5} {su} {} {}", a.key(), b.key()));
    }
    Ok(pairs.len())
}

fn reset_parameters(a: &mut Atom) {
    a.coord_code = [None; 3];
    a.u_code = [None; 6];
    a.aniso_su = None;
    a.u_su = None;
    a.sigma = None;
}

fn transform(a: &mut Atom, source: &Cell, target: &Cell, rot: M, offset: V) {
    let p = rot * (source.a * a.p) + offset;
    if a.aniso.is_some() {
        let tensor = rot * a.u_cart(source) * rot.transpose();
        a.aniso = Some(target.cif_u(tensor));
        a.u = tensor.trace() / 3.;
    }
    a.p = target.inv * p;
    reset_parameters(a);
}

fn unique_label(a: &mut Atom, used: &mut BTreeSet<String>, counts: &mut BTreeMap<String, usize>) {
    if a.label.len() <= 4
        && a.label.bytes().all(|b| b.is_ascii_alphanumeric())
        && used.insert(a.key().to_ascii_uppercase())
    {
        return;
    }
    let i = counts.entry(a.el.clone()).or_default();
    loop {
        *i += 1;
        a.label = format!("{}{}", a.el, i);
        if used.insert(a.key().to_ascii_uppercase()) {
            return;
        }
    }
}

pub fn import(
    s: &mut State,
    source: &Model,
    filename: &str,
    fit: Option<(M, V)>,
    args: &[&str],
) -> Result<Answer> {
    let o = Placement::parse(args)?;
    let rows = source
        .atoms
        .iter()
        .enumerate()
        .filter(|(_, a)| !a.is_q())
        .collect::<Vec<_>>();
    ensure!(
        !rows.is_empty() && rows.len() + s.model.atoms.len() <= 200000,
        "请选择 1 至 200000 个真实位点"
    );
    let center = geometry::centre(
        &rows
            .iter()
            .map(|(_, a)| source.cell.a * a.p)
            .collect::<Vec<_>>(),
    )?;
    let (mut rot, offset) = fit.unwrap_or((M::identity(), V::zeros()));
    let target = if let Some(c) = o.centre {
        s.model.cell.a * c
    } else if o.original || fit.is_some() {
        rot * center + offset
    } else if !s.selection.is_empty() {
        geometry::centre(&select::positions(s, &[])?)?
    } else {
        s.model.cell.a * V::repeat(0.5)
    };
    if o.invert {
        rot = -rot
    }
    let offset = target - rot * center;
    let part = match o.part {
        Some(x) => x,
        None => next_part(&s.model)?,
    };
    if o.replace {
        ensure!(
            !s.selection.is_empty() && s.selection.iter().all(|&i| s.model.atoms[i].is_q()),
            "-replace 需先选中待替换的差值峰"
        );
        edit_atoms::remove(s, &s.selection.clone())
    }
    let m = &mut s.model;
    let mut used = m
        .atoms
        .iter()
        .map(|a| a.key().to_ascii_uppercase())
        .collect();
    let mut counts = BTreeMap::new();
    let mut map = BTreeMap::new();
    let mut added = vec![];
    for (j, a) in rows {
        let mut a = a.clone();
        transform(&mut a, &source.cell, &m.cell, rot, offset);
        a.sof = None;
        a.u_link = None;
        a.occ_su = None;
        a.afix = 0;
        a.occ = o.occupancy.unwrap_or(a.occ);
        a.fixed = [false, false, false, true, false];
        a.part = part;
        a.assembly.clear();
        a.resi = o
            .residue
            .filter(|&v| v != 0)
            .map(|v| v.to_string())
            .unwrap_or_default();
        unique_label(&mut a, &mut used, &mut counts);
        map.insert(j, m.atoms.len());
        added.push(m.atoms.len());
        m.atoms.push(a);
    }
    let links = geometry::direct_bonds(source)
        .into_iter()
        .filter_map(|(i, j)| Some((*map.get(&i)?, *map.get(&j)?)))
        .collect::<Vec<_>>();
    for &(i, j) in &source.bonds {
        if let (Some(&x), Some(&y)) = (map.get(&i), map.get(&j)) {
            m.bonds.insert(pair(x, y));
            m.imported_bonds.insert(pair(x, y));
        }
    }
    for &(i, j, n) in &source.bond_orders {
        if let (Some(&a), Some(&b)) = (map.get(&i), map.get(&j)) {
            m.bond_order(a, b, n)
        }
    }
    let restraints = if let Some(sigma) = o.distance {
        internal_distances(m, &links, sigma)?
    } else {
        0
    };
    if let Some(code) = o.afix {
        ensure!(added.len() >= 3, "刚体至少需要三个非共线位点");
        if code > 9 {
            crate::native::rigid::ring(m, &added, code, if code / 10 == 5 { 1.42 } else { 1.39 })?;
        } else {
            geometry::axes(
                &added
                    .iter()
                    .map(|&i| m.cell.a * m.atoms[i].p)
                    .collect::<Vec<_>>(),
                true,
            )?;
        }
        for &i in &added {
            m.atoms[i].afix = code
        }
    }
    m.fix_unit();
    m.notes.push(format!(
        "从 {filename} 导入 {} 个位点，PART {part}，{restraints} 条距离限制",
        added.len()
    ));
    s.set_selection(added);
    s.view.mode = "fit".into();
    s.view.packing = Default::default();
    s.view.parts.clear();
    let mut a = Answer::mutation(format!(
        "已导入 {} 个位点 · PART {part} · 拖动选区调整位置",
        s.selection.len()
    ));
    a.payload = json!({"sites":s.key_list(&s.selection),"center":s.model.cell.inv*target,"part":part,"restraints":restraints,"afix":o.afix});
    Ok(a)
}

pub fn merge(s: &mut State, t: &[&str]) -> Result<Answer> {
    let n = t.first().is_some_and(|x| !x.starts_with('-')) as usize;
    let index = if n == 0 { 1 } else { t[0].parse::<usize>()? };
    let overlay = s
        .view
        .overlays
        .get(index.wrapping_sub(1))
        .context("请先载入叠合结构并指定序号")?
        .clone();
    let answer = import(
        s,
        &overlay.model,
        &overlay.name,
        Some((overlay.rot, overlay.offset)),
        &t[n..],
    )?;
    s.view.overlays.remove(index - 1);
    Ok(answer)
}

/// Paste a SHELXL FRAG/FEND block. Its cell describes the fragment coordinates.
pub fn read_block(text: &str) -> Result<Model> {
    let lines = io::shelx::logical(text);
    let mut lines = lines.iter().filter(|l| !l.trim().is_empty());
    let first = lines
        .next()
        .context("缺少 FRAG")?
        .split_whitespace()
        .collect::<Vec<_>>();
    ensure!(
        first.len() == 8 && first[0].eq_ignore_ascii_case("FRAG"),
        "请输入 FRAG 编号 a b c α β γ，到 FEND 行结束"
    );
    let cell = Cell::new(values(&first[2..])?.try_into().unwrap())?;
    let mut m = Model::new("Fragment", cell, vec![Op::identity()]);
    let mut end = false;
    for line in lines {
        let t = line.split_whitespace().collect::<Vec<_>>();
        if t[0].eq_ignore_ascii_case("FEND") {
            end = true;
            break;
        }
        if t[0].eq_ignore_ascii_case("REM") {
            continue;
        }
        ensure!(t.len() >= 5, "FRAG 原子行需要名称、类型与分数坐标");
        m.atoms
            .push(Atom::new(t[0], &symbol(t[0])?, vector(&t[2..5])?));
    }
    ensure!(end && !m.atoms.is_empty(), "请给出完整 FRAG 和 FEND 记录");
    m.validate()?;
    Ok(m)
}

pub(super) fn moved_ids(s: &State, names: &[&str]) -> Result<Vec<usize>> {
    if names.is_empty() {
        ensure!(
            s.picked.iter().all(|p| p.primary),
            "请先执行 adopt 采用所选的对称副本"
        )
    }
    let mut ids = select::required(s, names)?;
    let mothers = hgroup::groups(&s.model);
    let mut used = ids.iter().copied().collect::<BTreeSet<_>>();
    for &i in &ids.clone() {
        if let Some(group) = mothers.get(&i) {
            for &j in group {
                if s.model.atoms[j].afix != 0 && used.insert(j) {
                    ids.push(j)
                }
            }
        }
    }
    for (g, _, _) in crate::native::rigid::specifications(&s.model)? {
        if g.iter().any(|k| used.contains(k)) {
            ensure!(
                g.iter().all(|k| used.contains(k)),
                "请选中同一刚体组的全部位点"
            )
        }
    }
    Ok(ids)
}
fn split_parts(m: &Model, ids: &[usize]) -> Result<(i32, i32)> {
    let first = *ids.first().context("请先选中片段")?;
    let part = m.atoms[first].part;
    let next = next_part(m)?;
    ensure!(
        part >= 0 && ids.iter().all(|&i| m.atoms[i].part == part),
        "请选同一组一般位置的原子。负 PART 的对称关系需先检查"
    );
    if part > 0 {
        let selected = ids.iter().copied().collect::<BTreeSet<_>>();
        ensure!(
            m.atoms
                .iter()
                .enumerate()
                .all(|(i, a)| a.part != part || a.is_q() || selected.contains(&i)),
            "请选中 PART {part} 的全部位点再复制取向"
        );
    }
    for &i in ids {
        let atom = &m.atoms[i];
        ensure!(
            !atom.is_q() && atom.sof.is_none_or(|v| v.abs() < 20.) && atom.occ > 0.,
            "{} 已关联占位、占位为零或为 Q 峰",
            atom.key()
        );
        ensure!(
            m.mult(atom.p) == m.ops.len(),
            "{} 位于特殊位置，拆分前请指定一般位置的占位",
            atom.key()
        );
    }
    if part > 0 {
        Ok((part, next))
    } else {
        ensure!(next < 999, "需要两个新的 PART 编号");
        Ok((next, next + 1))
    }
}

fn split_group(m: &mut Model, ids: &[usize], fraction: f64) -> Result<Vec<usize>> {
    ensure!(
        fraction > 0. && fraction < 1.,
        "互补分组的初值应在 0 与 1 之间"
    );
    let (a, b) = split_parts(m, ids)?;
    let mut used = m
        .atoms
        .iter()
        .map(|a| a.key().to_ascii_uppercase())
        .collect();
    let mut counts = BTreeMap::<String, usize>::new();
    let mut map = BTreeMap::new();
    let mut copy_ids = vec![];
    m.fvar.push(fraction);
    let base = 10. * m.fvar.len() as f64;
    let mut order = ids.to_vec();
    order.sort_unstable();
    for i in order {
        let atom = &m.atoms[i];
        let prior = atom.occ;
        let mut copy = atom.clone();
        copy.part = b;
        copy.sof = Some(-base - prior);
        copy.fixed[3] = true;
        copy.occ = prior * (1. - fraction);
        copy.occ_su = None;
        copy.label.push('B');
        unique_label(&mut copy, &mut used, &mut counts);
        let first = &mut m.atoms[i];
        first.part = a;
        first.sof = Some(base + prior);
        first.fixed[3] = true;
        first.occ = prior * fraction;
        first.occ_su = None;
        map.insert(i, m.atoms.len());
        copy_ids.push(m.atoms.len());
        m.atoms.push(copy);
    }
    let added = m
        .bond_orders
        .iter()
        .filter_map(|(i, j, n)| Some((*map.get(i)?, *map.get(j)?, *n)))
        .collect::<Vec<_>>();
    for (i, j, n) in added {
        m.bond_order(i, j, n)
    }
    for bonds in [&mut m.bonds, &mut m.exclude, &mut m.imported_bonds] {
        let more = bonds
            .iter()
            .filter_map(|(i, j)| Some(pair(*map.get(i)?, *map.get(j)?)))
            .collect::<Vec<_>>();
        bonds.extend(more);
    }
    let mut refs = BTreeMap::new();
    for (&i, &j) in &map {
        refs.insert(m.atoms[i].key().to_ascii_uppercase(), m.atoms[j].key());
    }
    let mut extra = vec![];
    for card in &m.cards {
        if !matches!(
            io::shelx::key(card).as_str(),
            "DFIX"
                | "DANG"
                | "SADI"
                | "FLAT"
                | "RIGU"
                | "DELU"
                | "SIMU"
                | "ISOR"
                | "CHIV"
                | "EADP"
                | "RIGID"
                | "AANGLE"
                | "ATORSION"
                | "FREE"
                | "BIND"
        ) {
            continue;
        }
        let mut count = 0;
        let copy = card
            .split_whitespace()
            .enumerate()
            .map(|(n, w)| {
                if n == 0 || number(w).is_ok() || w == "SCALE" {
                    Some(w.to_string())
                } else {
                    count += 1;
                    refs.get(&w.to_ascii_uppercase()).cloned()
                }
            })
            .collect::<Option<Vec<_>>>();
        if count > 0
            && let Some(copy) = copy
        {
            extra.push(copy.join(" "));
        }
    }
    m.cards.extend(extra);
    Ok(copy_ids)
}

/// Translation in Å, followed by components of a rotation vector in degrees.
/// With -s, make a second orientation linked by one occupancy variable.
pub fn pose(s: &mut State, cmd: &str, args: &[&str]) -> Result<Answer> {
    let split = args.iter().find(|x| **x == "-s" || x.starts_with("-s="));
    let t = args
        .iter()
        .copied()
        .filter(|x| *x != "-s" && !x.starts_with("-s="))
        .collect::<Vec<_>>();
    let (mut ids, rotation, offset, rmsd) = if cmd == "fitgroup" {
        let sep = t
            .iter()
            .position(|x| *x == "--")
            .context("fitgroup A B C -- Q1 Q2 Q3")?;
        let from = select::required(s, &t[..sep])?;
        let to = select::required(s, &t[sep + 1..])?;
        let ids = moved_ids(s, &[])?;
        ensure!(
            from.iter().all(|i| ids.contains(i)),
            "左侧锚点必须在待移动选区中"
        );
        let f = crate::matching::fit(&s.model, &s.model, &to, &from, Default::default())?;
        (ids, f.rotation, f.offset, Some(f.rmsd))
    } else {
        let n = t.iter().take_while(|x| number(x).is_ok()).count();
        ensure!(n == 3 || n == 6, "fitmove dx dy dz [rx ry rz] [位点…]");
        let ids = moved_ids(s, &t[n..])?;
        let d = vector(&t[..3])?;
        let axis = if n == 6 {
            vector(&t[3..6])?.map(f64::to_radians)
        } else {
            V::zeros()
        };
        let rotation = Rotation3::new(axis).into_inner();
        let center = geometry::centre(
            &ids.iter()
                .map(|&i| s.model.cell.a * s.model.atoms[i].p)
                .collect::<Vec<_>>(),
        )?;
        (ids, rotation, d + center - rotation * center, None)
    };
    let m = &mut s.model;
    if let Some(token) = split {
        let fraction = token
            .strip_prefix("-s=")
            .map(number)
            .transpose()?
            .unwrap_or(0.5);
        ids = split_group(m, &ids, fraction)?;
        s.view.mode = "fit".to_string();
    }
    for &i in &ids {
        let old_mult = m.mult(m.atoms[i].p);
        let a = &mut m.atoms[i];
        transform(a, &m.cell, &m.cell, rotation, offset);
        let p = a.p;
        if old_mult != m.mult(p) {
            ensure!(
                m.atoms[i].sof.is_none_or(|x| x.abs() < 20.),
                "变换改变了 {} 的位置多重性，请先解除关联占位",
                m.atoms[i].key()
            );
            m.atoms[i].sof = None;
        }
    }
    s.set_selection(ids);
    let mut a = Answer::mutation(match rmsd {
        Some(x) => format!("已拟合片段 · 锚点 RMSD {x:.4} Å"),
        None => format!("已移动 {} 个位点", s.selection.len()),
    });
    a.payload = json!({"sites":s.key_list(&s.selection),"rotation":rotation,"offset":offset,"rmsd":rmsd,"split":split.is_some()});
    Ok(a)
}
