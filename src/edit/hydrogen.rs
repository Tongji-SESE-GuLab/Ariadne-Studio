use super::*;
use crate::geometry::{bonded_to, neighbors, unit_sites};
use std::f64::consts::TAU;

fn perp(x: V) -> V {
    let q = if x.z.abs() < 0.9 { V::z() } else { V::x() };
    x.cross(&q).normalize()
}
fn around(n: V, cos: f64, phi: f64) -> V {
    let a = perp(n);
    cos * n + (1. - cos * cos).max(0.).sqrt() * (phi.cos() * a + phi.sin() * n.cross(&a))
}
/// The density maximum for an H sometimes lies closer to the parent than
/// the eventual riding distance. Sample the whole radial profile.
struct Local<'a> {
    inv: M,
    p: V,
    grid: Option<&'a Grid>,
    near: Vec<(V, &'a Atom)>,
}
impl<'a> Local<'a> {
    fn new(m: &'a Model, cell: &[geometry::Replica], i: usize, grid: Option<&'a Grid>) -> Self {
        let atom = &m.atoms[i];
        let p = atom.p;
        let mut near = vec![];
        neighbors(m, cell, p, 4.4, |b, d| {
            let q = &m.atoms[b.site];
            if d > 0.12 && !atom.exclusive(q) && !q.is_q() {
                near.push((b.pos - m.cell.a * p, q))
            }
        });
        Self {
            inv: m.cell.inv,
            p,
            grid,
            near,
        }
    }
    fn height(&self, v: V, len: f64) -> f64 {
        let Some(g) = self.grid else { return 0. };
        let unit = self.inv * v;
        [len - 0.16, len - 0.08, len, len + 0.08]
            .map(|r| (g.sample(self.p + unit * r) - g.mean) / g.sigma.max(1e-6))
            .iter()
            .sum::<f64>()
            / 4.
    }
    fn score(&self, v: V, len: f64) -> f64 {
        let mut score = self.height(v, len).clamp(-6., 9.);
        for (u, a) in &self.near {
            let d = (u - len * v).norm();
            let polar = matches!(a.el.as_str(), "N" | "O" | "F" | "Cl" | "S");
            let min = if a.is_h() {
                1.55
            } else if polar {
                1.49
            } else {
                1.78
            };
            score -= 45. * (min - d).max(0.).powi(2);
            if polar && d >= 1.45 && d < 2.55 {
                let cos = v.dot(u) / u.norm();
                score += 0.9 * ((cos - 0.8) / 0.2).max(0.) * (1. - (d - 1.86).abs()).max(0.);
            }
        }
        score
    }
    fn best_orient(&self, n: V, cos: f64, len: f64, num: usize) -> Vec<V> {
        let mut max = f64::NEG_INFINITY;
        let mut out = vec![];
        for k in 0..36 {
            let candidates = (0..num)
                .map(|j| around(n, cos, TAU * (k as f64 / 36. + j as f64) / num as f64))
                .collect::<Vec<_>>();
            let score = candidates.iter().map(|v| self.score(*v, len)).sum::<f64>();
            if score > max + 1e-9 {
                max = score;
                out = candidates;
            }
        }
        out
    }
    /// Search pairs on a near-uniform sphere. Project the best pair onto
    /// ideal water geometry and refine its orientation on SO(3).
    fn water(&self, len: f64) -> Vec<V> {
        let n = 760;
        let mut probes = (0..n)
            .map(|i| {
                let z = 1. - 2. * (i as f64 + 0.5) / n as f64;
                let t = 2.399963229728653 * i as f64;
                let r = (1. - z * z).sqrt();
                let v = V::new(r * t.cos(), r * t.sin(), z);
                (v, self.score(v, len))
            })
            .collect::<Vec<_>>();
        probes.sort_by(|a, b| b.1.total_cmp(&a.1));
        let mut best = f64::NEG_INFINITY;
        let mut pair = [V::x(), V::y()];
        let angle = 104.5f64.to_radians();
        for (i, (u, s)) in probes.iter().enumerate().take(220) {
            if 2. * s < best {
                break;
            }
            for (v, w) in &probes[i + 1..] {
                if s + w < best {
                    break;
                }
                let diff = u.dot(v) - angle.cos();
                let score = s + w - 10. * diff * diff;
                if score > best && diff.abs() < 0.45 {
                    best = score;
                    pair = [*u, *v]
                }
            }
        }
        let c = (pair[0] + pair[1]).normalize() * (angle / 2.).cos();
        let s = (pair[0] - pair[1]).normalize() * (angle / 2.).sin();
        pair = [c + s, c - s];
        best = self.score(pair[0], len) + self.score(pair[1], len);
        for step in [0.14, 0.08, 0.04, 0.02, 0.01] {
            for i in 0..3 {
                for dir in [-1., 1.] {
                    let r = nalgebra::Rotation3::new(V::ith(i, step * dir));
                    let trial = pair.map(|v| r * v);
                    let score = self.score(trial[0], len) + self.score(trial[1], len);
                    if score > best {
                        best = score;
                        pair = trial
                    }
                }
            }
        }
        pair.into()
    }
}

fn carbon_unsaturated(m: &Model, adj: &[(geometry::Replica, f64)]) -> bool {
    adj.iter().any(|(r, d)| {
        *d < match m.atoms[r.site].el.as_str() {
            "C" => 1.45,
            "O" => 1.32,
            "N" => 1.392,
            "S" => 1.70,
            _ => 0.,
        }
    })
}
pub fn run(s: &mut State, cmd: &str, args: &[&str]) -> Result<Answer> {
    let water = args.contains(&"-water") || args.first() == Some(&"water");
    let t = args
        .iter()
        .copied()
        .filter(|x| !x.starts_with('-') && *x != "water")
        .collect::<Vec<_>>();
    let explicit = t.first().and_then(|x| x.parse::<i32>().ok());
    let names = &t[explicit.is_some() as usize..];
    let mut sel = select::ids(s, names)?;
    let all = names.is_empty() && s.selection.is_empty();
    if all {
        sel = (0..s.model.atoms.len()).collect()
    }
    if matches!(cmd, "delh" | "remh") {
        let mut ids = sel
            .iter()
            .copied()
            .filter(|&i| s.model.atoms[i].is_h())
            .collect::<Vec<_>>();
        for (a, b) in geometry::direct_bonds(&s.model) {
            if sel.contains(&a) && s.model.atoms[b].is_h() {
                ids.push(b)
            }
            if sel.contains(&b) && s.model.atoms[a].is_h() {
                ids.push(a)
            }
        }
        let ids = select::unique(ids);
        ensure!(!ids.is_empty(), "选区中没有氢原子");
        super::edit_atoms::remove(s, &ids);
        s.model.fix_unit();
        return Ok(Answer::mutation(format!("已删除 {} 个氢原子", ids.len())));
    }
    let use_grid =
        !args.contains(&"-geometry") && !s.model.cards.iter().any(|c| io::shelx::key(c) == "TWIN");
    let mut note = None;
    let grid = if use_grid
        && let Ok(d) = s.data()
        && d.format == 4
        && d.rows
            .len()
            .saturating_mul(s.model.atoms.len())
            .saturating_mul(s.model.ops.len())
            < 35_000_000
    {
        match crate::density::synthesis(
            &s.model,
            d,
            "difference",
            0.16,
            s.fab.as_deref().map(String::as_str),
        ) {
            Ok(g) => Some(g),
            Err(e) => {
                note = Some(e.to_string());
                None
            }
        }
    } else {
        None
    };
    ensure!(
        !args.contains(&"-map") || grid.is_some(),
        "需要与模型相容的 HKLF 4 数据"
    );
    let mut report = vec![];
    let m = &mut s.model;
    let cell = unit_sites(m);
    let mut attached = BTreeMap::<usize, Vec<usize>>::new();
    let initial = m.atoms.len();
    let mut max_h = 0;
    let mut skipped = vec![];
    for &i in &sel {
        let a = m.atoms[i].clone();
        if a.is_h() || a.is_q() || !matches!(a.el.as_str(), "C" | "O" | "N" | "S") {
            continue;
        }
        if water && a.el != "O" {
            continue;
        }
        let mut adj = vec![];
        neighbors(m, &cell, a.p, 3., |b, d| {
            if bonded_to(m, i, &b, d) {
                adj.push((b, d))
            }
        });
        if adj.iter().any(|(b, _)| m.atoms[b.site].is_h()) {
            continue;
        }
        let directions = adj
            .iter()
            .map(|(b, d)| (b.pos - m.cell.a * a.p) / *d)
            .collect::<Vec<_>>();
        let sum = directions.iter().copied().sum::<V>();
        let n = adj.len();
        let short = adj.iter().map(|x| x.1).fold(f64::INFINITY, f64::min);
        let env = Local::new(m, &cell, i, grid.as_ref());
        let is_water = a.el == "O"
            && (n == 0 || n == 1 && m.atoms[adj[0].0.site].elem().is_some_and(|e| e.metal));
        if water && !is_water {
            skipped.push(a.key());
            continue;
        }
        let val = if let Some(code) = explicit {
            code
        } else {
            match (a.el.as_str(), n) {
                ("C", 3) if sum.norm() > 0.44 => 13,
                ("C", 2) if short < 1.24 || directions[0].dot(&directions[1]) < -0.91 => continue,
                ("C", 2)
                    if carbon_unsaturated(m, &adj) || directions[0].dot(&directions[1]) < -0.53 =>
                {
                    43
                }
                ("C", 2) => 23,
                ("C", 1) if short < 1.26 => 163,
                ("C", 1) if !carbon_unsaturated(m, &adj) => 137,
                ("C", 1) if short > 1.28 && short < 1.40 => 93,
                ("N", 2)
                    if short > 1.305
                        && sum.norm() > 0.2
                        && (!all || env.height(-sum.normalize(), 0.88) > 2.1) =>
                {
                    43
                }
                ("N", 1) if short > 1.25 && (!all || grid.is_some()) => 93,
                ("O", _)
                    if is_water
                        && (water
                            || grid.is_some() && a.charge == 0 && m.mult(a.p) == m.ops.len()) =>
                {
                    3
                }
                // Terminal oxo groups (e.g. sulfonyl, phosphoryl) are not hydroxyls.
                // With no selection, require a single C–O bond and neutral oxygen.
                ("O", 1)
                    if short >= 1.31
                        && (!all
                            || (a.charge == 0
                                && m.atoms[adj[0].0.site].el == "C"
                                && short <= 1.53)) =>
                {
                    147
                }
                ("S", 1) if !all => 147,
                _ => {
                    if n > 0 {
                        skipped.push(a.key())
                    }
                    continue;
                }
            }
        };
        let len = match a.el.as_str() {
            "O" => 0.84,
            "N" => 0.88,
            "S" => 1.34,
            _ => match val / 10 {
                4 | 9 => 0.95,
                13 | 3 => 0.98,
                2 => 0.99,
                16 => 0.95,
                _ => 1.,
            },
        };
        let axis = sum.try_normalize(1e-6);
        let dirs = match (val / 10, n, axis) {
            (1, 3, Some(v)) | (4, 2, Some(v)) | (16, 1, Some(v)) => vec![-v],
            (2, 2, Some(v)) => {
                let normal = directions[0]
                    .cross(&directions[1])
                    .try_normalize(1e-6)
                    .context("线性位点无法构建 CH₂")?;
                let (s, c) = 54f64.to_radians().sin_cos();
                vec![-v * c + normal * s, -v * c - normal * s]
            }
            (3 | 13, 1, Some(v)) => env.best_orient(v, -1. / 3., len, 3),
            (8 | 14, 1, Some(v)) => env.best_orient(v, -1. / 3., len, 1),
            (9, 1, Some(v)) => env.best_orient(v, -0.5, len, 2),
            (0, _, _) if is_water => env.water(len),
            _ => {
                skipped.push(a.key());
                continue;
            }
        };
        let heights = dirs.iter().map(|v| env.height(*v, len)).collect::<Vec<_>>();
        let uncertain = (is_water && !water || a.el == "N" && n == 1 && all) && explicit.is_none();
        if uncertain && heights.iter().any(|x| *x < 1.65) {
            skipped.push(a.key());
            continue;
        }
        report.push(json!({"atom":a.key(),"count":dirs.len(),"afix":val,"length":len,"density_sigma":grid.as_ref().map(|_|heights)}));
        for dir in &dirs {
            let label = loop {
                max_h += 1;
                let l = format!("H{max_h}");
                if !m.atoms.iter().any(|a| a.label.eq_ignore_ascii_case(&l)) {
                    break l;
                }
            };
            let mut h = Atom::new(&label, "H", a.p + m.cell.inv * dir * len);
            h.afix = val;
            h.part = a.part;
            h.resi = a.resi.clone();
            h.assembly = a.assembly.clone();
            h.occ = a.occ;
            if m.mult(a.p) == m.mult(h.p) {
                h.sof = a.sof
            }
            let mult = if dirs.len() == 3 || a.el == "O" {
                1.5
            } else {
                1.2
            };
            h.u_link = Some(-mult);
            h.u = a.u * mult;
            attached.entry(i).or_default().push(m.atoms.len());
            m.atoms.push(h);
        }
    }
    let count = m.atoms.len() - initial;
    ensure!(
        count > 0,
        "没有适合自动加氢的空位，请检查键连、已有 H 或指定 AFIX 类型"
    );
    let mut order = vec![];
    for i in 0..initial {
        order.push(i);
        if let Some(ids) = attached.get(&i) {
            order.extend(ids.iter().copied())
        }
    }
    super::edit_atoms::reorder(s, &order);
    s.view.hydrogen = true;
    s.model.fix_unit();
    let mut a = Answer::mutation(format!(
        "已按局部几何增加 {count} 个氢原子，请复核氢键和价态"
    ));
    a.payload = json!({"skipped":skipped,"added":count,"placements":report,"sigma":grid.map(|g|g.sigma),"map_error":note});
    Ok(a)
}
