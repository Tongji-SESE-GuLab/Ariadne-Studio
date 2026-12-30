//! Persist both forms of Olex rotational ADP constraint. Angles at the file
//! boundary are in degrees. A direction uses the passive Olex convention,
//! whereas the three-angle operation is Rx(alpha) Ry(beta) Rz(gamma).
use super::*;
use anyhow::bail;

/// The direction of a least-squares eigenvector matters for a signed
/// rotation. Follow the threshold-Jacobi plane order used by scitbx
/// (scitbx/matrix/eigensystem.h, license in licenses/cctbx.txt).
/// Use the converged symmetric eigensystem for the actual unit vector.
fn fitted_direction(pos: &[V], plane: bool) -> Result<V> {
    let centre = pos.iter().copied().sum::<V>() / pos.len() as f64;
    let mut a = pos
        .iter()
        .map(|x| {
            let r = x - centre;
            r * r.transpose()
        })
        .sum::<M>();
    let e = a.symmetric_eigen();
    let mut order = [0, 1, 2];
    order.sort_by(|&i, &j| e.eigenvalues[i].total_cmp(&e.eigenvalues[j]));
    let k = if plane { order[0] } else { order[2] };
    ensure!(
        (e.eigenvalues[k] - e.eigenvalues[order[1]]).abs() > 1e-12,
        "拟合方向不唯一，请指定旋转轴"
    );
    let mut basis = M::identity();
    let mut threshold = (2. * (a[(0, 1)].powi(2) + a[(0, 2)].powi(2) + a[(1, 2)].powi(2))).sqrt();
    let cutoff = threshold * 1e-10 / 3.;
    while threshold > cutoff {
        threshold /= 3.;
        for _ in 0..32 {
            let mut done = true;
            for (i, j) in [(0, 1), (0, 2), (1, 2)] {
                let ij = a[(i, j)];
                if ij.abs() <= threshold {
                    continue;
                }
                done = false;
                // Use the principal branch, including the tie at equal diagonals.
                let delta = a[(i, i)] - a[(j, j)];
                let turn = 0.5 * (-2. * ij * if delta < 0. { -1. } else { 1. }).atan2(delta.abs());
                let (s, c) = turn.sin_cos();
                let mut r = M::identity();
                r[(i, i)] = c;
                r[(i, j)] = s;
                r[(j, i)] = -s;
                r[(j, j)] = c;
                a = r.transpose() * a * r;
                a[(i, j)] = 0.;
                a[(j, i)] = 0.;
                basis *= r;
            }
            if done {
                break;
            }
        }
    }
    let mut n = e.eigenvectors.column(k).into_owned();
    let column = (basis.transpose() * n).iamax();
    if n.dot(&basis.column(column)) < 0. {
        n = -n
    }
    Ok(n)
}

#[derive(Clone, PartialEq)]
pub(super) enum Axis {
    Pair,
    Vector(Vec<usize>),
    Normal(Vec<usize>),
    Static(V),
}
impl Axis {
    pub(super) fn automatic(m: &Model, ids: &[usize]) -> Self {
        if ids.len() == 2 {
            return Self::Pair;
        }
        if ids.len() == 3 {
            let edges = geometry::direct_bonds(m);
            let near = |i| {
                edges
                    .iter()
                    .filter_map(|&(a, b)| {
                        if a == i {
                            Some(b)
                        } else if b == i {
                            Some(a)
                        } else {
                            None
                        }
                    })
                    .filter(|&j| !m.atoms[j].is_h())
                    .collect::<Vec<_>>()
            };
            let first = near(ids[0]);
            if let [x] = first.as_slice()
                && ids.iter().all(|&v| near(v) == first)
            {
                let other = near(*x)
                    .into_iter()
                    .filter(|j| !ids.contains(j))
                    .collect::<Vec<_>>();
                if let [j] = other.as_slice() {
                    return Self::Vector(vec![*j, *x]);
                }
            }
        }
        Self::Normal(ids.to_vec())
    }
    pub(super) fn sites(&self) -> &[usize] {
        match self {
            Self::Normal(a) | Self::Vector(a) => a,
            _ => &[],
        }
    }
    pub(super) fn at(&self, a: M, x: &[V]) -> Result<V> {
        let pos = self.sites().iter().map(|&i| a * x[i]).collect::<Vec<_>>();
        let n = match self {
            Self::Static(n) => *n,
            Self::Pair => bail!("该约束为三轴旋转"),
            Self::Vector(_) if pos.len() == 2 => pos[1] - pos[0],
            Self::Normal(_) if pos.len() == 3 => (pos[0] - pos[1]).cross(&(pos[2] - pos[1])),
            Self::Vector(_) | Self::Normal(_) => {
                fitted_direction(&pos, matches!(self, Self::Normal(_)))?
            }
        };
        n.try_normalize(1e-10).context("旋转方向无法确定")
    }
    pub(super) fn fitted(&self) -> bool {
        matches!(self,Self::Vector(ids) if ids.len()>2)
            || matches!(self,Self::Normal(ids) if ids.len()>3)
    }
    pub(super) fn sense(&self, a: M, ids: &[usize], x: &[V]) -> Result<f64> {
        let n = self.at(a, x)?;
        let c = ids.iter().map(|&i| x[i]).sum::<V>() / ids.len() as f64;
        let ring = ids.iter().map(|&i| a * (x[i] - c)).collect::<Vec<_>>();
        let guide = ring
            .iter()
            .zip(ring.iter().cycle().skip(1))
            .map(|(p, q)| p.cross(q))
            .sum::<V>();
        Ok(if guide.dot(&n) < 0. { -1. } else { 1. })
    }
}

#[derive(Clone)]
pub(super) struct Definition {
    pub members: Vec<usize>,
    pub axis: Axis,
    pub spacing: f64,
    pub scale: f64,
    pub fit_scale: bool,
    pub fit_rotation: bool,
    pub euler: Option<[f64; 3]>,
    pub angles: Vec<f64>,
    pub vary: Vec<bool>,
}
pub(super) fn euler(deg: [f64; 3]) -> M {
    let [x, y, z] = deg.map(|v| -v.to_radians());
    Rotation3::from_euler_angles(x, y, z).matrix().transpose()
}
pub(super) fn from_rotation(q: M) -> [f64; 3] {
    let (x, y, z) = Rotation3::from_matrix_unchecked(q.transpose()).euler_angles();
    [x, y, z].map(|v| -v.to_degrees())
}
pub(super) fn number_text(v: f64) -> String {
    if v.abs() < 5e-12 {
        return "0".into();
    }
    format!("{v:.12}")
        .trim_end_matches('0')
        .trim_end_matches('.')
        .to_string()
}
pub(super) fn names(m: &Model, idx: &[usize]) -> String {
    idx.iter()
        .map(|&i| m.atoms[i].key())
        .collect::<Vec<_>>()
        .join(" ")
}
pub(super) fn numbers(seq: &[f64]) -> String {
    seq.iter()
        .map(|&x| number_text(x))
        .collect::<Vec<_>>()
        .join(" ")
}
impl Definition {
    pub fn parse(m: &Model, line: &str) -> Result<Self> {
        let mut tokens = line.split_whitespace().skip(1);
        let spacing = number(tokens.next().context("缺少 RADP 角度")?)?;
        let words = tokens.collect::<Vec<_>>();
        let table = lookup(m);
        let read = |t: &[&str]| {
            atom_tokens(m, &table, t).with_context(|| format!("RADP 位点不存在，{}", t.join(" ")))
        };
        let n = words.iter().take_while(|w| !w.starts_with('@')).count();
        let members = read(&words[..n])?;
        ensure!(
            (2..=64).contains(&members.len())
                && members.iter().collect::<BTreeSet<_>>().len() == members.len(),
            "旋转共享位移需要 2 至 64 个不同位点"
        );
        let mut axis = None;
        let mut scale = 1.;
        let mut fit_scale = false;
        let mut fit_rotation = true;
        let mut euler = None;
        let mut angles = vec![];
        let mut vary = vec![];
        let mut items = &words[n..];
        while let Some((&key, tail)) = items.split_first() {
            let n = tail.iter().take_while(|s| !s.starts_with('@')).count();
            let t = &tail[..n];
            items = &tail[n..];
            match key {
                "@s" if n == 0 => fit_scale = true,
                "@fixed" if n == 0 => fit_rotation = false,
                "@size" if n == 1 => scale = number(t[0])?,
                "@xyz" if n == 3 => euler = Some(vector(t)?.into()),
                "@normal" if n >= 3 => axis = Some(Axis::Normal(read(t)?)),
                "@vector" if n >= 2 => axis = Some(Axis::Vector(read(t)?)),
                "@static" if n == 3 => axis = Some(Axis::Static(vector(t)?)),
                "@angles" => angles = values(t)?,
                "@vary" => {
                    for v in t {
                        ensure!(matches!(*v, "1" | "0"), "无效的旋转开关");
                        vary.push(*v == "1")
                    }
                }
                _ => bail!("未知的 RADP 参数或数目错误 {key}"),
            }
        }
        let axis = axis.unwrap_or_else(|| Axis::automatic(m, &members));
        let count = members.len() - 1;
        if matches!(axis, Axis::Pair) {
            ensure!(
                scale > 0. && angles.is_empty() && vary.is_empty(),
                "三轴旋转需要正的 U 尺度"
            );
        } else {
            ensure!(
                scale == 1. && !fit_scale && euler.is_none() && fit_rotation,
                "指定旋转方向时请使用单轴角度"
            );
            if angles.is_empty() {
                let x = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
                let sign = axis.sense(m.cell.a, &members, &x)?;
                angles = (1..=count)
                    .map(|i| (-spacing * i as f64 * sign).rem_euclid(360.))
                    .collect();
            }
            if vary.is_empty() {
                vary.resize(count, false)
            }
            ensure!(
                angles.len() == count && vary.len() == count,
                "旋转角数量应等于从属位点数"
            );
        }
        Ok(Self {
            members,
            axis,
            spacing,
            scale,
            fit_scale,
            fit_rotation,
            euler,
            angles,
            vary,
        })
    }
    pub fn card(&self, m: &Model) -> String {
        let mut line = format!(
            "RADP {} {}",
            number_text(self.spacing),
            names(m, &self.members)
        );
        match &self.axis {
            Axis::Pair => {
                if self.fit_scale {
                    line += " @s"
                }
                if !self.fit_rotation {
                    line += " @fixed"
                }
                line += &format!(" @size {}", number_text(self.scale));
                if let Some(x) = self.euler {
                    line += &format!(" @xyz {}", numbers(&x))
                }
            }
            axis => {
                let info = match axis {
                    Axis::Static(v) => format!("static {}", numbers(v.as_slice())),
                    Axis::Normal(a) => format!("normal {}", names(m, a)),
                    Axis::Vector(a) => format!("vector {}", names(m, a)),
                    _ => unreachable!(),
                };
                line += &format!(" @{info} @angles {}", numbers(&self.angles));
                if self.vary.iter().any(|b| *b) {
                    line += &format!(
                        " @vary {}",
                        self.vary
                            .iter()
                            .map(|&b| if b { "1" } else { "0" })
                            .collect::<Vec<_>>()
                            .join(" ")
                    )
                }
            }
        }
        line
    }
    pub fn initial(&self, m: &Model) -> AdpValues {
        let q = if matches!(self.axis, Axis::Pair) {
            self.euler.map(euler).unwrap_or_else(|| {
                let frame_at = |i: usize| frame(m.atoms[self.members[i]].u_cart(&m.cell));
                frame_at(1) * frame_at(0).transpose()
            })
        } else {
            M::identity()
        };
        AdpValues {
            scale: self.scale,
            q,
            angles: self.angles.iter().map(|x| x.to_radians()).collect(),
        }
    }
    pub fn apply(&self, m: &mut Model) -> Result<()> {
        let u = m.atoms[self.members[0]].u_cart(&m.cell);
        let v = self.initial(m);
        let coords = m.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
        let ops = self.matrices(m.cell.a, &coords, &v)?;
        for (&i, q) in self.members.iter().zip(ops).skip(1) {
            let out = v.scale * q * u * q.transpose();
            let atom = &mut m.atoms[i];
            if atom.aniso.is_some() && (atom.u_cart(&m.cell) - out).norm() <= 1e-13 {
                continue;
            }
            atom.aniso = Some(m.cell.cif_u(out));
            atom.u = out.trace() / 3.;
            atom.u_su = None;
            atom.aniso_su = None;
            atom.u_code = [None; 6];
        }
        Ok(())
    }
    pub fn matrices(&self, a: M, x: &[V], v: &AdpValues) -> Result<Vec<M>> {
        if matches!(self.axis, Axis::Pair) {
            return Ok(vec![M::identity(), v.q]);
        }
        let n = self.axis.at(a, x)?;
        Ok(std::iter::once(M::identity())
            .chain(v.angles.iter().map(|&t| rotation(n, -t)))
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn eigenvector_signs_follow_smtbx_on_an_oblique_group() {
        let pos = [
            [0.709492, 0.447489, 0.645547],
            [0.636541, 0.651148, 0.814399],
            [0.064305, 0.079223, 0.959251],
            [0.484081, 0.961433, 0.220187],
            [0.022188, 0.501298, 0.318575],
            [0.313419, 0.397964, 0.030736],
            [0.409435, 0.908197, 0.240342],
        ]
        .map(V::from);
        let n = fitted_direction(&pos, true).unwrap();
        let v = fitted_direction(&pos, false).unwrap();
        assert!((n - V::new(0.61748604734, -0.66301963017, -0.42322092499)).norm() < 1e-9);
        assert!((v - V::new(-0.19680285801, -0.65116338523, 0.73297672597)).norm() < 1e-9)
    }
}
