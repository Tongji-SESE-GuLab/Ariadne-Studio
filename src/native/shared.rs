//! Shared rotated ADPs in the orthonormal Cartesian frame. Direction
//! derivatives are part of the normal equations, including the motion of
//! the sites defining a rotation axis.
mod extras;
mod spec;
use super::params::{Point, Site, Vars, atom_tokens, lookup};
use crate::{crystal::*, geometry, io::shelx};
use anyhow::{Context, Result, bail, ensure};
pub(crate) use extras::{import_olex, olex_cards};
use nalgebra::{DVector, Rotation3, Unit};
use spec::{Axis, Definition, from_rotation};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone)]
pub struct AdpValues {
    q: M,
    scale: f64,
    angles: Vec<f64>,
}
#[derive(Clone)]
pub struct Share {
    spec: Definition,
    index: usize,
    a: M,
    reference: Option<V>,
    rotation: Option<[usize; 3]>,
    log_scale: Option<usize>,
    angles: Vec<Option<usize>>,
}
fn frame(u: M) -> M {
    let e = u.symmetric_eigen();
    let mut j = [0usize, 1, 2];
    j.sort_by(|&a, &b| e.eigenvalues[a].total_cmp(&e.eigenvalues[b]));
    let mut q = M::from_columns(&j.map(|k| e.eigenvectors.column(k).into_owned()));
    if q.determinant() < 0. {
        q.column_mut(2).neg_mut()
    }
    q
}
pub fn order(m: &Model, mut ids: Vec<usize>) -> Result<Vec<usize>> {
    ensure!(
        (2..=64).contains(&ids.len()),
        "旋转共享位移需要 2 至 64 个原子"
    );
    if ids.len() == 2 {
        return Ok(ids);
    }
    let pos = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
    let axis = Axis::automatic(m, &ids);
    let n = axis.at(m.cell.a, &pos)? * axis.sense(m.cell.a, &ids, &pos)?;
    let c = ids.iter().map(|&j| pos[j]).sum::<V>() / ids.len() as f64;
    let v = m.cell.a * (pos[ids[0]] - c);
    let x = (v - v.dot(&n) * n)
        .try_normalize(1e-6)
        .context("首个原子位于旋转轴上")?;
    let y = n.cross(&x);
    let start = ids[0];
    let angle = |i: usize| {
        if i == start {
            0.
        } else {
            let u = m.cell.a * (pos[i] - c);
            u.dot(&y).atan2(u.dot(&x)).rem_euclid(std::f64::consts::TAU)
        }
    };
    ids.sort_by(|&i, &j| angle(i).total_cmp(&angle(j)));
    Ok(ids)
}
fn rotation(axis: V, angle: f64) -> M {
    Rotation3::from_axis_angle(&Unit::new_normalize(axis), angle).into_inner()
}
fn derivative(axis: V, u: M) -> M {
    let r = M::from_columns(&[
        axis.cross(&V::x()),
        axis.cross(&V::y()),
        axis.cross(&V::z()),
    ]);
    r * u - u * r
}
impl Share {
    fn sense(&self, n: V) -> f64 {
        if self.reference.is_some_and(|r| r.dot(&n) < 0.) {
            -1.
        } else {
            1.
        }
    }
    fn stable_axis(&self, x: &[V]) -> V {
        let n = self
            .spec
            .axis
            .at(self.a, x)
            .unwrap_or_else(|_| V::repeat(f64::NAN));
        n * self.sense(n)
    }
    fn matrices(&self, p: &Point) -> Vec<M> {
        let v = &p.adp_values[self.index];
        if matches!(self.spec.axis, Axis::Pair) {
            return vec![M::identity(), v.q];
        }
        let n = self.stable_axis(&p.positions);
        std::iter::once(M::identity())
            .chain(v.angles.iter().map(|&t| rotation(n, -t)))
            .collect()
    }
    pub fn step(&self, from: &Point, to: &mut Point, dx: &DVector<f64>, f: f64) {
        let v = &mut to.adp_values[self.index];
        if let Some(j) = self.rotation {
            v.q = Rotation3::new(V::from(j.map(|i| dx[i] * f))).matrix()
                * from.adp_values[self.index].q;
        }
        if let Some(j) = self.log_scale {
            v.scale *= (dx[j] * f).exp()
        }
        for (angle, param) in v.angles.iter_mut().zip(&self.angles) {
            if let Some(j) = param {
                *angle += dx[*j] * f
            }
        }
        let master = to.thermal[self.spec.members[0]] * v.scale;
        for (&i, q) in self.spec.members.iter().zip(self.matrices(to)).skip(1) {
            to.thermal[i] = q * master * q.transpose()
        }
    }
    pub fn jacobian(&self, p: &Point, sites: &mut [Site]) {
        let members = &self.spec.members;
        let source = members[0];
        let matrix = self.matrices(p);
        let master = p.thermal[source];
        let v = &p.adp_values[self.index];
        let mut rows = vec![];
        for &q in &matrix {
            let mut row = BTreeMap::<usize, M>::new();
            for &(t, u) in &sites[source].adp {
                *row.entry(t).or_default() += v.scale * q * u * q.transpose()
            }
            rows.push(row)
        }
        if matches!(self.spec.axis, Axis::Pair) {
            let u = p.thermal[members[1]];
            if let Some(j) = self.rotation {
                for k in 0..3 {
                    rows[1].insert(j[k], derivative(V::ith(k, 1.), u));
                }
            }
            if let Some(j) = self.log_scale {
                rows[1].insert(j, u);
            }
        } else {
            let axis = |x: &[V]| self.stable_axis(x);
            let n = axis(&p.positions);
            for (k, j) in self.angles.iter().enumerate() {
                if let Some(j) = j {
                    rows[k + 1].insert(*j, derivative(-n, p.thermal[members[k + 1]]));
                }
            }
            // Differentiate the best-fit axis only once per local parameter.
            let mut terms = BTreeMap::<usize, Vec<(usize, V)>>::new();
            for &i in self.spec.axis.sites() {
                for &(j, dp) in &sites[i].xyz {
                    terms.entry(j).or_default().push((i, dp))
                }
            }
            let mut x = p.positions.clone();
            let h = 1e-5;
            for (j, list) in terms {
                for &(i, d) in &list {
                    x[i] = p.positions[i] + h * d
                }
                let mut plus = axis(&x);
                for &(i, d) in &list {
                    x[i] = p.positions[i] - h * d
                }
                let mut minus = axis(&x);
                for &(i, _) in &list {
                    x[i] = p.positions[i]
                }
                if plus.dot(&n) < 0. {
                    plus = -plus
                }
                if minus.dot(&n) < 0. {
                    minus = -minus
                }
                for (&angle, row) in v.angles.iter().zip(rows.iter_mut().skip(1)) {
                    let u = rotation(plus, -angle);
                    let v = rotation(minus, -angle);
                    *row.entry(j).or_default() +=
                        (u * master * u.transpose() - v * master * v.transpose()) / (2. * h)
                }
            }
        }
        for (&i, r) in members.iter().zip(rows).skip(1) {
            sites[i].adp = r.into_iter().collect()
        }
    }
    pub(super) fn store(&self, p: &Point, m: &mut Model) -> Result<()> {
        let v = &p.adp_values[self.index];
        let mut spec = self.spec.clone();
        if matches!(spec.axis, Axis::Pair) {
            spec.euler = Some(from_rotation(v.q));
            spec.scale = v.scale;
        } else {
            let sign = self.sense(spec.axis.at(self.a, &p.positions)?);
            spec.angles = v.angles.iter().map(|a| sign * a.to_degrees()).collect()
        }
        let text = spec.card(m);
        let card = m
            .cards
            .iter_mut()
            .filter(|l| shelx::key(l) == "RADP")
            .nth(self.index)
            .context("ADP 约束已变化")?;
        *card = text;
        Ok(())
    }
}
impl Vars {
    pub(super) fn sharing(
        &mut self,
        m: &Model,
        p: &mut Point,
        fit: bool,
        notes: &mut Vec<String>,
    ) -> Result<BTreeSet<usize>> {
        let mut slaves = BTreeSet::new();
        let mut sources = BTreeSet::new();
        for l in m.cards.iter().filter(|l| shelx::key(l) == "RADP") {
            let spec = Definition::parse(m, l)?;
            for (k, &i) in spec.members.iter().enumerate() {
                let a = &m.atoms[i];
                if k == 0 {
                    sources.insert(i);
                } else {
                    ensure!(slaves.insert(i), "{} 重复作为旋转 ADP 的从属位点", a.key())
                }
                ensure!(
                    !a.is_q()
                        && a.aniso.is_some()
                        && !a.fixed[4]
                        && a.u_code.iter().all(Option::is_none)
                        && m.mult(a.p) == m.ops.len(),
                    "{} 需要独立且可精修的一般位置各向异性位点",
                    a.key()
                );
                ensure!(
                    !slaves.contains(&i) || !sources.contains(&i),
                    "{} 不能同时作为旋转 ADP 的来源和从属位点",
                    a.key()
                );
            }
            let index = p.adp_values.len();
            let v = spec.initial(m);
            let q = spec.matrices(m.cell.a, &p.positions, &v)?;
            ensure!(q.iter().all(|q| q.norm().is_finite()), "RADP 旋转轴退化");
            let u = p.thermal[spec.members[0]];
            for (&i, r) in spec.members.iter().zip(&q).skip(1) {
                p.thermal[i] = v.scale * r * u * r.transpose()
            }
            p.adp_values.push(v);
            let key = m.atoms[spec.members[1]].key();
            let rotation = (fit && spec.fit_rotation && matches!(spec.axis, Axis::Pair))
                .then(|| [0, 1, 2].map(|j| self.add(format!("radp.{key}.r{}", j + 1), 0.15)));
            let log_scale =
                (fit && spec.fit_scale).then(|| self.add(format!("radp.{key}.log_scale"), 0.20));
            let angles = spec
                .vary
                .iter()
                .zip(&spec.members[1..])
                .map(|(&on, &i)| {
                    (fit && on).then(|| self.add(format!("radp.{}.angle", m.atoms[i].key()), 0.15))
                })
                .collect();
            notes.push(format!(
                "{} 个位点共享旋转后的笛卡尔位移张量{}",
                spec.members.len(),
                if log_scale.is_some() {
                    "，联合精修 U 尺度"
                } else {
                    ""
                }
            ));
            let reference = spec
                .axis
                .fitted()
                .then(|| spec.axis.at(m.cell.a, &p.positions))
                .transpose()?;
            self.sharing.push(Share {
                spec,
                index,
                a: m.cell.a,
                reference,
                rotation,
                log_scale,
                angles,
            });
        }
        Ok(slaves)
    }
}

/// UpdateCR indexes individual target atoms, even if several are stored on
/// a single RADP line. Three-angle and axial constraints have separate indices.
pub fn update(m: &mut Model, args: &[&str]) -> Result<String> {
    ensure!(args.len() >= 3, "xf.rm.UpdateCR(约束类型,序号,参数…)");
    let kind = args[0].to_ascii_lowercase();
    let pair = match kind.strip_prefix("olex2.constraint.").unwrap_or(&kind) {
        "rotating_adp" => true,
        "rotated_adp" => false,
        _ => bail!("请输入 rotating_adp 或 rotated_adp"),
    };
    let mut n = args[1].parse::<usize>().context("约束编号从 0 开始")?;
    let values = values(&args[2..])?;
    for i in 0..m.cards.len() {
        if shelx::key(&m.cards[i]) != "RADP" {
            continue;
        }
        let mut def = Definition::parse(m, &m.cards[i])?;
        if matches!(def.axis, Axis::Pair) != pair {
            continue;
        }
        let count = def.members.len() - 1;
        if n >= count {
            n -= count;
            continue;
        }
        if pair {
            ensure!(
                values.len() == 4 && values[0] > 0.,
                "三轴约束需要 U 的正尺度与三个角度"
            );
            def.scale = values[0];
            def.euler = Some(values[1..].try_into().unwrap());
        } else {
            ensure!(values.len() == 1, "单轴约束需要一个角度");
            def.angles[n] = values[0];
        }
        def.apply(m)?;
        m.cards[i] = def.card(m);
        return Ok(m.cards[i].clone());
    }
    bail!("未找到指定编号的 ADP 约束")
}

/// Flatten RADP groups into Olex's independently numbered target records.
/// The same rows drive the inspector, scripts and the Pro adapter.
pub fn describe(m: &Model) -> Result<Vec<serde_json::Value>> {
    use serde_json::json;
    let mut out = vec![];
    let mut pair = 0usize;
    let mut axial = 0usize;
    for (card, line) in m
        .cards
        .iter()
        .enumerate()
        .filter(|(_, l)| shelx::key(l) == "RADP")
    {
        let d = Definition::parse(m, line)?;
        let source = m.atoms[d.members[0]].key();
        let axis = if matches!(d.axis, Axis::Pair) {
            None
        } else {
            let x = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
            Some(d.axis.at(m.cell.a, &x)?)
        };
        for (k, &i) in d.members.iter().skip(1).enumerate() {
            let target = m.atoms[i].key();
            let mut row = json!({"source":source,"target":target,"card":card+1,
                 "u_source":six(m.atoms[d.members[0]].u_cart(&m.cell)),"u_target":six(m.atoms[i].u_cart(&m.cell))});
            if matches!(d.axis, Axis::Pair) {
                let q = d.initial(m).q;
                let matrix: [[f64; 3]; 3] =
                    std::array::from_fn(|i| std::array::from_fn(|j| q[(i, j)]));
                row["type"] = json!("rotating_adp");
                row["index"] = json!(pair);
                row["scale"] = json!(d.scale);
                row["rotation"] = json!(matrix);
                row["xyz"] = json!(d.euler.unwrap_or_else(|| from_rotation(q)));
                row["refine_rotation"] = json!(d.fit_rotation);
                row["refine_scale"] = json!(d.fit_scale);
                pair += 1;
            } else {
                row["type"] = json!("rotated_adp");
                row["index"] = json!(axial);
                row["direction"] = match &d.axis {
                    Axis::Static(x) => json!({"type":"static","vector":x}),
                    axis => {
                        json!({"type":if matches!(axis,Axis::Normal(_)){"normal"}else{"vector"},
                        "sites":axis.sites().iter().map(|&i|m.atoms[i].key()).collect::<Vec<_>>()})
                    }
                };
                row["axis"] = json!(axis);
                row["angle"] = json!(d.angles[k]);
                row["refine_rotation"] = json!(d.vary[k]);
                axial += 1
            }
            out.push(row)
        }
    }
    Ok(out)
}
/// Attach only independent columns to Pro. The downstream tensor and its
/// covariance are obtained by applying the rotation to the source site.
pub(crate) fn pro_parameters(
    m: &Model,
    model: &mut serde_json::Value,
    constraints: &[serde_json::Value],
    fit: bool,
) -> Result<Vec<serde_json::Value>> {
    use serde_json::json;
    let mut entries = describe(m)?;
    let mut targets = BTreeSet::new();
    let mut sources = BTreeSet::new();
    for row in &mut entries {
        let source = row["source"].as_str().unwrap();
        let target = row["target"].as_str().unwrap();
        ensure!(
            targets.insert(target.to_owned()),
            "{target} 有多项旋转 ADP 约束"
        );
        sources.insert(source.to_owned());
        for n in [source, target] {
            let i = crate::edit::select::atom_id(m, n)?;
            let a = &m.atoms[i];
            ensure!(
                a.aniso.is_some()
                    && a.u_code.iter().all(Option::is_none)
                    && !a.fixed[4]
                    && m.mult(a.p) == m.ops.len()
                    && !a.is_q(),
                "{n} 需要独立且可精修的一般位置各向异性位点"
            );
            ensure!(
                !constraints.iter().any(|r| r["type"] == "equal_adp"
                    && r["atoms"].as_array().is_some_and(|x| x.contains(&json!(n)))),
                "{n} 同时关联了 EADP 和旋转 ADP"
            );
        }
        if !fit {
            row["refine_rotation"] = json!(false);
            row["refine_scale"] = json!(false)
        }
    }
    ensure!(
        targets.is_disjoint(&sources),
        "无法将从属 ADP 再用作共享来源"
    );
    for atom in model["atoms"].as_array_mut().context("缺少位点数据")? {
        if targets.contains(atom["label"].as_str().unwrap_or("")) {
            atom["refine_u"] = json!(false)
        }
    }
    Ok(entries)
}
/// Copy final constraint values out of the Pro result, then check the
/// reported physical tensors before accepting the parameters.
pub(crate) fn finish_pro(m: &mut Model, rows: &[serde_json::Value]) -> Result<()> {
    let mut i = 0;
    for k in 0..m.cards.len() {
        if shelx::key(&m.cards[k]) != "RADP" {
            continue;
        }
        let mut d = Definition::parse(m, &m.cards[k])?;
        for n in 0..d.members.len() - 1 {
            let r = rows.get(i).context("返回的 ADP 关联数目过少")?;
            i += 1;
            ensure!(
                r["source"] == m.atoms[d.members[0]].key()
                    && r["target"] == m.atoms[d.members[n + 1]].key(),
                "返回的 ADP 关联顺序不一致"
            );
            if matches!(d.axis, Axis::Pair) {
                let a: [[f64; 3]; 3] = serde_json::from_value(r["rotation"].clone())?;
                let q = M::from_fn(|i, j| a[i][j]);
                ensure!(
                    (q.transpose() * q - M::identity()).norm() < 1e-8
                        && (q.determinant() - 1.).abs() < 1e-8,
                    "ADP 方向矩阵无效"
                );
                d.euler = Some(from_rotation(q));
                d.scale = r["scale"]
                    .as_f64()
                    .filter(|x| *x > 0.)
                    .context("ADP 尺度无效")?;
            } else {
                d.angles[n] = r["angle"].as_f64().context("ADP 旋转角无效")?;
                if d.axis.fitted() {
                    let start: V = serde_json::from_value(r["axis"].clone())?;
                    let pos = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
                    if start.dot(&d.axis.at(m.cell.a, &pos)?) < 0. {
                        d.angles[n] *= -1.
                    }
                }
            }
        }
        let pos = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
        let u = m.atoms[d.members[0]].u_cart(&m.cell);
        let ops = d.matrices(m.cell.a, &pos, &d.initial(m))?;
        for (&idx, q) in d.members.iter().zip(ops).skip(1) {
            ensure!(
                (d.scale * q * u * q.transpose() - m.atoms[idx].u_cart(&m.cell)).norm() < 1e-7,
                "{} 的 ADP 拟合值与旋转约束不一致",
                m.atoms[idx].key()
            )
        }
        m.cards[k] = d.card(m)
    }
    ensure!(i == rows.len(), "返回的 ADP 关联数目过多");
    Ok(())
}

/// A restraint added interactively must be physically consistent before
/// refinement. Keep the source orientation explicit, even when both U values
/// were originally estimated from the principal directions.
pub(crate) fn install(m: &mut Model, line: &str, replace: Option<usize>) -> Result<()> {
    let mut d = if let Some(i) = replace {
        let mut prev = Definition::parse(
            m,
            m.cards
                .get(i)
                .filter(|l| shelx::key(l) == "RADP")
                .context("需要现有 RADP 的指令序号")?,
        )?;
        let prefix = prev.card(m);
        if matches!(prev.axis, Axis::Pair) {
            Definition::parse(m, &format!("{} {line}", prefix.split(" @").next().unwrap()))?
        } else {
            ensure!(
                line.starts_with("@angles "),
                "编辑单轴约束时需要给出各从属位点的角度"
            );
            prev = Definition::parse(
                m,
                &format!("{} {line}", prefix.split(" @angles").next().unwrap()),
            )?;
            prev
        }
    } else {
        Definition::parse(m, line)?
    };
    let ids = d.members.iter().copied().collect::<BTreeSet<_>>();
    check_partners(m, &ids, Some(d.members[0]), replace)?;
    for &i in &d.members {
        let a = &m.atoms[i];
        ensure!(
            !a.is_h()
                && !a.is_q()
                && a.u_link.is_none()
                && !a.fixed[4]
                && a.u_code.iter().all(Option::is_none)
                && m.mult(a.p) == m.ops.len(),
            "{} 请先选用位移可精修的一般位置非氢位点",
            a.key()
        );
        if a.aniso.is_none() {
            m.atoms[i].aniso = Some(m.cell.cif_u(M::identity() * a.u));
        }
    }
    if matches!(d.axis, Axis::Pair) && d.euler.is_none() {
        d.euler = Some(from_rotation(d.initial(m).q))
    }
    d.apply(m)?;
    let card = d.card(m);
    if let Some(i) = replace {
        m.cards[i] = card
    } else {
        m.cards.push(card)
    }
    Ok(())
}

pub(crate) fn check_partners(
    m: &Model,
    ids: &BTreeSet<usize>,
    source: Option<usize>,
    skip: Option<usize>,
) -> Result<()> {
    for (j, line) in m.cards.iter().enumerate() {
        if Some(j) == skip {
            continue;
        }
        match shelx::key(line).as_str() {
            "EADP" if source.is_some() => {
                let names = lookup(m);
                for l in crate::io::scoped::expand(m, line)? {
                    if let Some(matched) =
                        atom_tokens(m, &names, &l.split_whitespace().skip(1).collect::<Vec<_>>())
                    {
                        for i in matched {
                            ensure!(
                                !ids.contains(&i),
                                "{} 已参与 EADP，请先移除第 {} 条指令",
                                m.atoms[i].key(),
                                j + 1
                            )
                        }
                    }
                }
            }
            "RADP" => {
                let d = Definition::parse(m, line)?;
                for (k, i) in d.members.iter().enumerate() {
                    ensure!(
                        !ids.contains(i) || (k == 0 && Some(*i) == source),
                        "{} 已参与旋转 ADP，请编辑或移除第 {} 条指令",
                        m.atoms[*i].key(),
                        j + 1
                    )
                }
            }
            _ => (),
        }
    }
    Ok(())
}

/// Cartesian changes of frame may reverse handedness. Transform each
/// rotation as R' = Q R Qᵀ and respect axial versus polar directions.
pub(crate) fn change_frame(m: &mut Model, q: M, cell: &Cell, frac: M) -> Result<()> {
    if !m.cards.iter().any(|l| shelx::key(l) == "RADP") {
        return Ok(());
    }
    let x = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
    let y = x.iter().map(|p| frac * p).collect::<Vec<_>>();
    for j in 0..m.cards.len() {
        if shelx::key(&m.cards[j]) != "RADP" {
            continue;
        }
        let mut d = Definition::parse(m, &m.cards[j])?;
        if matches!(d.axis, Axis::Pair) {
            d.euler = Some(from_rotation(q * d.initial(m).q * q.transpose()));
        } else {
            let axis = q.determinant().signum() * q * d.axis.at(m.cell.a, &x)?;
            if let Axis::Static(n) = &mut d.axis {
                *n = q * *n
            }
            let next = d.axis.at(cell.a, &y)?;
            ensure!(axis.dot(&next).abs() > 1. - 1e-7, "旋转轴转换失败");
            if axis.dot(&next) < 0. {
                for a in &mut d.angles {
                    *a = (*a * -1.).rem_euclid(360.)
                }
            }
        }
        m.cards[j] = d.card(m);
    }
    Ok(())
}

pub(crate) fn ensure_independent(m: &Model, i: usize) -> Result<()> {
    for line in m.cards.iter().filter(|l| shelx::key(l) == "RADP") {
        let d = Definition::parse(m, line)?;
        ensure!(
            !d.members[1..].contains(&i),
            "{} 的 ADP 由 {} 提供，请编辑来源位点或旋转共享参数",
            m.atoms[i].key(),
            m.atoms[d.members[0]].key()
        )
    }
    Ok(())
}

/// Keep model edits, queries later in the same batch and the viewport in
/// agreement. This runs before invalidating cached maps and uncertainties.
pub(crate) fn refresh(m: &mut Model) -> Result<()> {
    if !m.cards.iter().any(|l| shelx::key(l) == "RADP") {
        return Ok(());
    }
    let mut sources = BTreeSet::new();
    let mut targets = BTreeSet::new();
    let mut tied = BTreeSet::new();
    let names = lookup(m);
    for line in m.cards.iter().filter(|l| shelx::key(l) == "EADP") {
        for l in crate::io::scoped::expand(m, line)? {
            if let Some(g) =
                atom_tokens(m, &names, &l.split_whitespace().skip(1).collect::<Vec<_>>())
            {
                tied.extend(g)
            }
        }
    }
    for j in 0..m.cards.len() {
        if shelx::key(&m.cards[j]) != "RADP" {
            continue;
        }
        let d = Definition::parse(m, &m.cards[j])?;
        sources.insert(d.members[0]);
        for (k, i) in d.members.iter().enumerate() {
            let a = &m.atoms[*i];
            ensure!(
                k == 0 || targets.insert(*i),
                "{} 重复关联了旋转 ADP",
                a.key()
            );
            ensure!(
                !tied.contains(i) && (!targets.contains(i) || !sources.contains(i)),
                "{} 的位移约束冲突",
                a.key()
            );
            ensure!(
                a.aniso.is_some()
                    && !a.is_q()
                    && !a.fixed[4]
                    && a.u_code.iter().all(Option::is_none),
                "{} 参与旋转共享，请先移除第 {} 条指令再更改位移类型",
                a.key(),
                j + 1
            );
        }
        d.apply(m)?
    }
    Ok(())
}
