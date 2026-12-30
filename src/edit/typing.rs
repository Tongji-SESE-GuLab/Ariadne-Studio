//! Local environment library and diffraction-based element tests. Reference
//! fragments live inside a project or a portable .ata file.
use super::*;
use crate::{
    crystal::Atom,
    density,
    network::{self, Node},
};
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq)]
struct Environment {
    element: String,
    neighbors: Vec<u8>,
    lengths: Vec<f64>,
    angles: Vec<f64>,
}
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Library {
    rows: Vec<Environment>,
}
impl Library {
    pub fn len(&self) -> usize {
        self.rows.len()
    }
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }
    pub fn validate(&self) -> Result<()> {
        ensure!(self.len() <= 200000, "环境库超过 200000 条");
        for r in &self.rows {
            let k = r.neighbors.len();
            ensure!(
                ELEMENTS.contains_key(&r.element)
                    && (1..=16).contains(&k)
                    && r.lengths.len() == k
                    && r.angles.len() == k * (k - 1) / 2
                    && r.lengths.iter().all(|&v| v > 0. && v < 20.)
                    && r.angles.iter().all(|v| (0.0..=180.).contains(v)),
                "环境库记录无效"
            )
        }
        Ok(())
    }
}
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    length: f64,
    angle: f64,
    uratio: f64,
    delta: i32,
    formula: bool,
}
impl Default for Settings {
    fn default() -> Self {
        Self {
            length: 0.03,
            angle: 5.4,
            uratio: 1.5,
            delta: -1,
            formula: false,
        }
    }
}
fn signature(m: &Model, net: &network::Net, p: Node) -> Option<Environment> {
    let a = &m.atoms[net.site(p)];
    if a.is_h() {
        return None;
    }
    let mut neighbors = vec![];
    let mut lengths = vec![];
    let mut angles = vec![];
    let mut dirs = vec![];
    for q in net.adjacent(p) {
        let b = &m.atoms[net.site(q)];
        if b.is_h() {
            continue;
        }
        let d = m.cell.a * (net.coord(q) - net.coord(p));
        if d.norm() < 0.3 || d.norm() >= 20. || dirs.len() >= 16 {
            return None;
        }
        neighbors.push(b.z());
        lengths.push(d.norm());
        for other in &dirs {
            angles.push(d.angle(other).to_degrees())
        }
        dirs.push(d);
    }
    if neighbors.is_empty() {
        return None;
    }
    neighbors.sort_unstable();
    lengths.sort_by(f64::total_cmp);
    angles.sort_by(f64::total_cmp);
    Some(Environment {
        element: a.el.clone(),
        neighbors,
        lengths,
        angles,
    })
}
fn environments(m: &Model) -> Result<BTreeMap<usize, Environment>> {
    let net = network::analyse(m)?;
    let mut result = BTreeMap::new();
    for p in net.primary(m) {
        if let Some(x) = signature(m, &net, p) {
            result.insert(net.site(p), x);
        }
    }
    Ok(result)
}
fn code(row: &Environment) -> (String, Vec<u8>, Vec<i32>) {
    (
        row.element.clone(),
        row.neighbors.clone(),
        row.lengths
            .iter()
            .chain(&row.angles)
            .map(|v| (v * 1000.).round() as i32)
            .collect(),
    )
}
fn setting(state: &mut State, name: &str, t: &[&str]) -> Result<Answer> {
    let opt = &mut state.typing;
    let get = |x: &Settings| match name {
        "ata.tolerance" => json!([x.length, x.angle]),
        "ata.baidelta" => json!(x.delta),
        "ata.uratio" => json!(x.uratio),
        _ => json!(x.formula),
    };
    if t.is_empty() {
        let v = get(opt);
        return Ok(Answer::data(v.to_string(), v));
    }
    ensure!(
        t.len() == if name == "ata.tolerance" { 2 } else { 1 },
        "参数个数不符"
    );
    match name {
        "ata.tolerance" => {
            opt.length = number(t[0])?;
            opt.angle = number(t[1])?;
            ensure!(
                (0.0001..=1.).contains(&opt.length) && (0.01..=90.).contains(&opt.angle),
                "请输入键长与角度容差"
            )
        }
        "ata.baidelta" => {
            opt.delta = t[0].parse()?;
            ensure!(
                (-1..=118).contains(&opt.delta),
                "原子序数差应在 -1 到 118 之间"
            )
        }
        "ata.uratio" => {
            opt.uratio = number(t[0])?;
            ensure!((1.0..=100.).contains(&opt.uratio), "Ueq 比值至少为 1")
        }
        _ => {
            opt.formula = match t[0].to_ascii_lowercase().as_str() {
                "1" | "on" | "true" => true,
                "0" | "off" | "false" => false,
                _ => bail!("请输入 true 或 false"),
            }
        }
    }
    let v = get(opt);
    Ok(Answer::data(format!("已设置 {name}"), v).remember())
}
fn library(session: &mut Session, cmd: &str, args: &[&str]) -> Result<Answer> {
    let s = &mut session.state;
    match cmd {
        "ata.save" => {
            return Ok(Answer::event(
                "export",
                json!({"format":"ata","name":args.iter().find(|x|!x.starts_with('-')).copied().unwrap_or("elements.ata")}),
            ));
        }
        "ata.lock" => {
            let names = args
                .iter()
                .copied()
                .filter(|&x| x != "-u")
                .collect::<Vec<_>>();
            let ids = if names.is_empty() && s.selection.is_empty() {
                select::ids(s, &["nonh"])?
            } else {
                select::required(s, &names)?
            };
            for &i in &ids {
                let k = format!("atype.lock.{}", s.model.atoms[i].key());
                if args.contains(&"-u") {
                    s.model.metadata.remove(&k);
                } else {
                    s.model.metadata.insert(k, "1".into());
                }
            }
            return Ok(Answer::say(format!(
                "已{} {} 个元素类型",
                if args.contains(&"-u") {
                    "解锁"
                } else {
                    "锁定"
                },
                ids.len()
            ))
            .remember());
        }
        "ata.clear" => s.library = Arc::default(),
        "ata.load" => {
            let (name, data) = session
                .originals
                .iter()
                .find(|(n, _)| {
                    args.first()
                        .map_or(suffix(n) == "ata", |x| n.eq_ignore_ascii_case(x))
                })
                .context("请先附加 .ata 环境库")?;
            ensure!(
                suffix(name) == "ata" || suffix(name) == "json",
                "请指定一个 Studio 环境库"
            );
            let raw: Library = serde_json::from_slice(data)?;
            raw.validate()?;
            s.library = Arc::new(raw)
        }
        "initata" | "ata.digest" => {
            let mut sources = args
                .iter()
                .copied()
                .filter(|x| !x.starts_with('-'))
                .collect::<Vec<_>>();
            if sources.is_empty() {
                sources.push(".")
            }
            if cmd == "initata" {
                s.library = Arc::default()
            }
            let mut seen = s.library.rows.iter().map(code).collect::<BTreeSet<_>>();
            let mut extra = vec![];
            for file in sources {
                let rows = if file == "." || file == "current" {
                    environments(&s.model)?
                } else {
                    let (n, d) = session
                        .originals
                        .iter()
                        .find(|(n, _)| n.eq_ignore_ascii_case(file))
                        .context("请先将参考模型作为附件加入项目")?;
                    environments(&io::read(n, &String::from_utf8_lossy(d))?)?
                };
                for r in rows.into_values() {
                    if seen.insert(code(&r)) {
                        extra.push(r)
                    }
                }
            }
            Arc::make_mut(&mut s.library).rows.extend(extra);
            s.library.validate()?;
        }
        _ => return setting(s, cmd, args),
    }
    Ok(Answer::data(
        format!("环境库 · {} 个独立环境", s.library.len()),
        json!({"environments":s.library.len()}),
    )
    .remember())
}
fn locked(m: &Model, a: &Atom) -> bool {
    m.metadata.contains_key(&format!("atype.lock.{}", a.key()))
}
fn distance(row: &Environment, other: &Environment, opt: &Settings) -> f64 {
    if row.neighbors.len() != other.neighbors.len() {
        return f64::INFINITY;
    }
    let rms = |a: &[f64], b: &[f64], scale: f64| {
        a.iter()
            .zip(b)
            .map(|(&x, &y)| ((x - y) / scale).powi(2))
            .sum::<f64>()
            / a.len().max(1) as f64
    };
    let z = row
        .neighbors
        .iter()
        .zip(&other.neighbors)
        .filter(|(x, y)| x != y)
        .count();
    let l = rms(&row.lengths, &other.lengths, opt.length);
    let a = rms(&row.angles, &other.angles, opt.angle);
    (l + a + z as f64).sqrt()
}
fn geometry_vote(
    s: &State,
    i: usize,
    q: &Environment,
    local: &BTreeMap<usize, Environment>,
    elements: &BTreeSet<String>,
) -> BTreeMap<String, f64> {
    let mut best = BTreeMap::<String, f64>::new();
    let mut check = |r: &Environment| {
        if !elements.contains(&r.element) {
            return;
        }
        let d = distance(q, r, &s.typing);
        let old = best.entry(r.element.clone()).or_insert(f64::INFINITY);
        *old = f64::min(*old, d)
    };
    for r in &s.library.rows {
        check(r)
    }
    if s.library.is_empty() {
        for (&j, r) in local {
            if i != j {
                check(r)
            }
        }
    }
    best.retain(|_, d| *d < 4.);
    best
}
fn elements(s: &State, formula: bool, custom: Option<&str>) -> Result<BTreeSet<String>> {
    let mut all = BTreeSet::new();
    let m = &s.model;
    if let Some(explicit) = custom {
        for k in explicit.split(',') {
            all.insert(strict_symbol(k)?);
        }
    } else {
        all.extend(
            m.atoms
                .iter()
                .filter(|x| !x.is_h() && !x.is_q())
                .map(|a| a.el.clone()),
        );
        all.extend(m.sfac.iter().filter(|&x| x != "H" && x != "D").cloned());
        if !formula {
            all.extend(s.library.rows.iter().map(|x| x.element.clone()));
        }
    }
    all.retain(|e| ELEMENTS.get(e).is_some_and(|x| x.z > 1) && (!formula || m.sfac.contains(e)));
    ensure!(
        all.len() <= 64 && !all.is_empty(),
        "请通过 SFAC 或 -e=C,N,O 选择候选元素"
    );
    Ok(all)
}
fn ratio(m: &Model, i: usize, median: f64) -> f64 {
    m.atoms[i].u / median.max(1e-6)
}
fn density_value(m: &Model, grid: &density::Grid, a: &Atom) -> (f64, f64) {
    // Sphere quadrature of the periodic Fo-Fc map, in Cartesian distances.
    let step = 0.08;
    let mut integral = 0.;
    for i in -6..=6 {
        for j in -6..=6 {
            for k in -6..=6 {
                let d = V::new(i as f64, j as f64, k as f64) * step;
                if d.norm_squared() <= 0.25 {
                    integral += grid.sample(a.p + m.cell.inv * d) * step.powi(3)
                }
            }
        }
    }
    (grid.sample(a.p), integral)
}
fn substitute(m: &mut Model, i: usize, el: &str, du: f64) {
    let a = &mut m.atoms[i];
    let from = a.key();
    m.metadata.remove(&format!("dispersion.atom.{from}"));
    a.el = el.to_owned();
    if du != 0. {
        if let Some(t) = a.aniso {
            a.aniso = Some(m.cell.cif_u(m.cell.cart_u(t) + M::identity() * du))
        }
        a.u += du;
        a.aniso_su = None;
        a.u_su = None;
        let u = a.u;
        for h in m.atoms.iter_mut().skip(i + 1) {
            if h.is_q() {
                continue;
            }
            let Some(link) = h.u_link else { break };
            h.u = -link * u;
            h.u_su = None;
        }
    }
}
pub(super) fn supports(cmd: &str) -> bool {
    matches!(
        cmd,
        "ata"
            | "initata"
            | "vata"
            | "vss"
            | "fata"
            | "fata1"
            | "ata.digest"
            | "ata.clear"
            | "ata.load"
            | "ata.save"
            | "ata.lock"
            | "ata.baidelta"
            | "ata.enforceformula"
            | "ata.tolerance"
            | "ata.uratio"
    )
}

pub(super) fn run(session: &mut Session, cmd: &str, t: &[&str]) -> Result<Answer> {
    if cmd == "initata" || cmd.starts_with("ata.") {
        return library(session, cmd, t);
    }
    let s = &mut session.state;
    let mut apply = matches!(cmd, "ata" | "fata" | "fata1");
    let mut limited = s.typing.formula;
    let mut names = vec![];
    let mut scope = None;
    let mut custom = None;
    let mut cap = false;
    let mut diff = matches!(cmd, "fata" | "fata1");
    let mut force_geometry = false;
    let mut fast = false;
    let mut chosen = None;
    for &arg in t {
        match arg {
            "1" | "true" if cmd == "vss" => cap = true,
            "0" | "false" if cmd == "vss" => cap = false,
            "-1" | "-preview" => apply = false,
            "0" => limited = false,
            "1" => limited = true,
            "-fast" => fast = true,
            "-diff" => diff = true,
            "-geometry" => force_geometry = true,
            _ if arg.starts_with("-e=") => custom = Some(&arg[3..]),
            _ if arg.starts_with("-scope=") => {
                scope = Some(
                    arg[7..]
                        .split(',')
                        .map(str::parse::<usize>)
                        .collect::<std::result::Result<Vec<_>, _>>()?,
                )
            }
            _ if arg.starts_with("-sites=") => {
                chosen = Some(
                    arg[7..]
                        .split(',')
                        .map(str::parse::<usize>)
                        .collect::<std::result::Result<BTreeSet<_>, _>>()?,
                )
            }
            _ => names.push(arg),
        }
    }
    let m = &s.model;
    ensure!(
        m.tsc.is_none() || matches!(cmd, "vss" | "vata") || force_geometry,
        "元素指认需要独立原子散射因子，请先用 tsc off"
    );
    let library_only = matches!(cmd, "vss" | "vata") || force_geometry;
    let elements = elements(s, limited, custom)?;
    let mut sites = if let Some(v) = scope {
        ensure!(v.iter().all(|&i| i < m.atoms.len()), "位点不存在");
        select::unique(v)
    } else if names.is_empty() && s.selection.is_empty() {
        (0..m.atoms.len()).collect()
    } else {
        select::required(s, &names)?
    };
    sites.retain(|&i| !m.atoms[i].is_h() && !m.atoms[i].is_q());
    if cap {
        sites.truncate((m.cell.volume / (18. * m.ops.len() as f64)).ceil() as usize)
    }
    ensure!(!sites.is_empty(), "请先选择非氢原子");
    let local = environments(m)?;
    let mut us = sites
        .iter()
        .map(|&i| m.atoms[i].u)
        .filter(|&x| x > 0.)
        .collect::<Vec<_>>();
    us.sort_by(f64::total_cmp);
    let median = us.get(us.len() / 2).copied().unwrap_or(0.04);
    let mut note = String::new();
    let scores = if !library_only && s.data().is_ok() {
        match crate::native::substitute::Scorer::new(s, &elements, sites.len()) {
            Ok(x) => Some(x),
            Err(e) if !diff => {
                note = e.to_string();
                None
            }
            Err(e) => return Err(e),
        }
    } else {
        None
    };
    let grid = if diff {
        Some(density::synthesis(
            m,
            s.data()?,
            "diff",
            0.18,
            s.fab.as_deref().map(String::as_str),
        )?)
    } else {
        None
    };
    let mut by_site = BTreeMap::new();
    let mut conditional = None;
    let mut background = s.clone();
    let mut relaxed = false;
    if !fast
        && let Some(base) = scores.as_ref()
        && base.r1.is_some_and(|r| r > 0.032)
    {
        match crate::native::substitute::relax(s, &sites) {
            Ok(Some(probe)) => {
                if let Ok(test) =
                    crate::native::substitute::Scorer::new(&probe, &elements, sites.len())
                    && test.r1.zip(base.r1).is_some_and(|(b, a)| b < a * 0.96)
                {
                    background = probe;
                    conditional = Some(test);
                    relaxed = true;
                }
            }
            Err(e) => note = format!("已按当前坐标比较。{e}"),
            _ => {}
        }
    }
    let mut changes = BTreeMap::new();
    let mut shifts = BTreeMap::new();
    // Correct the strongest candidates in a private copy and reconsider
    // ambiguous sites against the improved background.
    for pass in 1..=3 {
        let before = changes.len();
        let current = conditional.as_ref().or(scores.as_ref());
        for &i in &sites {
            if changes.contains_key(&i) {
                continue;
            }
            let a = &m.atoms[i];
            let allowed = elements
                .iter()
                .filter(|el| {
                    s.typing.delta < 0
                        || (ELEMENTS[*el].z as i32 - a.z() as i32).abs() <= s.typing.delta
                })
                .cloned()
                .collect::<BTreeSet<_>>();
            let locked = locked(m, a);
            let map = grid.as_ref().map(|g| density_value(m, g, a));
            let env = local
                .get(&i)
                .map(|q| geometry_vote(s, i, q, &local, &allowed))
                .unwrap_or_default();
            let mut matches = env.iter().collect::<Vec<_>>();
            matches.sort_by(|a, b| a.1.total_cmp(b.1));
            let best = matches.first().filter(|(_, d)| **d <= 1.5);
            let known =
                best.is_some_and(|(_, d)| matches.get(1).is_none_or(|(_, e)| *e - *d > 0.65));
            let mut candidate = a.el.clone();
            let mut sure = false;
            let mut halves = None;
            let mut margin = None;
            let mut du = 0.;
            let mut agreement = None;
            let method = if let Some(calc) = current {
                let trials = calc.scores(m, a, &background.model, i, &allowed)?;
                let mut order = trials
                    .iter()
                    .map(|(e, d)| (e, d.gain.iter().sum::<f64>()))
                    .collect::<Vec<_>>();
                order.sort_by(|x, y| y.1.total_cmp(&x.1));
                candidate = order[0].0.clone();
                if let Some(second) = order.get(1) {
                    let gap = order[0].1 - second.1;
                    du = trials[&candidate].du;
                    let dl = trials[&candidate].gain;
                    let valid = (0..2).all(|j| {
                        trials
                            .iter()
                            .all(|(e, p)| e == &candidate || dl[j] - p.gain[j] > 2.)
                    });
                    halves = Some(dl);
                    margin = Some(gap);
                    sure = valid
                        && gap > 12.
                        && a.occ > 0.12
                        && a.u + du > 0.
                        && calc.r1.is_some_and(|r| r < 0.35);
                    if let Some((peak, integral)) = map
                        && a.el != candidate
                        && m.probe() == crate::radiation::Probe::Xray
                    {
                        let z = ELEMENTS[&candidate].z as f64 - a.z() as f64;
                        agreement = Some(z * peak > 0. && z * integral > 0.);
                        // The height at the centre of a residual can change sign when
                        // the wrong element was refined against high-angle data.
                        sure &= z * integral > 0. || gap > 40. && z * du > 0. && du.abs() > 0.006;
                    }
                }
                if diff { "Fourier + HKL" } else { "HKL" }
            } else {
                if let Some((el, _)) = best {
                    candidate = (*el).clone();
                    sure = known
                }
                if s.library.is_empty() {
                    "本模型的其他位点"
                } else {
                    "参考环境库"
                }
            };
            let replace = sure
                && !locked
                && candidate != a.el
                && cmd != "vata"
                && cmd != "vss"
                && (scores.is_some() || !s.library.is_empty());
            if replace {
                changes.insert(i, candidate.clone());
                shifts.insert(i, du);
            }
            let relative = ratio(m, i, median);
            by_site.insert(i,json!({"pass":pass,"site":i,"atom":a.key(),"element":a.el,"candidate":candidate,"locked":locked,
            "method":method,"confident":sure,"change":replace,"gain":halves,"margin":margin,"U_ratio":relative,
            "delta_u":du,"fourier_agreement":agreement,"unusual_u":relative>s.typing.uratio||relative<1./s.typing.uratio,
            "peak":map.map(|v|v.0),"integral":map.map(|v|v.1),"environment":best.map(|(el,_)|el),"match":best.map(|(_,d)|d),
            "neighbors":local.get(&i).map(|v|v.neighbors.len())}));
        }
        if relaxed
            || pass == 3
            || scores.is_none()
            || changes.len() == before
            || changes.len() == sites.len()
        {
            break;
        }
        for (&i, el) in &changes {
            if background.model.atoms[i].el != *el {
                substitute(&mut background.model, i, el, shifts[&i])
            }
        }
        let updated = crate::native::substitute::Scorer::new(
            &background,
            &elements,
            sites.len() - changes.len(),
        )?;
        if updated.r1 >= current.unwrap().r1 {
            break;
        }
        conditional = Some(updated);
    }
    let mut rows = by_site.into_values().collect::<Vec<_>>();
    let confident = rows.iter().filter(|q| q["confident"] == true).count();
    let fraction = 100. * confident as f64 / sites.len() as f64;
    if cmd == "vss" {
        return Ok(Answer::data(format!("{fraction:.4}"), fraction));
    }
    if let Some(ref selected) = chosen {
        changes.retain(|i, _| selected.contains(i));
    }
    let n = changes.len();
    if let Some(requested) = chosen {
        ensure!(n == requested.len(), "选中的候选已变化，请重新检查元素")
    }
    let apply = apply && n > 0;
    let mut before_after = None;
    if apply {
        let model = &mut s.model;
        let mut rename = BTreeMap::new();
        let mut used = model
            .atoms
            .iter()
            .enumerate()
            .filter(|(i, _)| !changes.contains_key(i))
            .map(|(_, a)| a.key().to_ascii_uppercase())
            .collect::<BTreeSet<_>>();
        for (&i, el) in &changes {
            substitute(model, i, el, shifts[&i]);
            let a = &mut model.atoms[i];
            let from = a.key();
            let digits = a
                .label
                .trim_start_matches(|c: char| c.is_ascii_alphabetic());
            a.label = format!("{el}{digits}");
            let mut j = 1;
            while !used.insert(a.key().to_ascii_uppercase()) {
                a.label = format!("{el}{j}");
                j += 1
            }
            rename.insert(from.to_ascii_uppercase(), a.key());
            if !model.sfac.contains(el) {
                model.sfac.push(el.clone());
                model.unit.push(0.)
            }
        }
        edit_atoms::rewrite(model, &rename);
        if let Some(score) = &scores {
            let f = crate::scattering::evaluate(
                model,
                s.data.as_deref().or(s.fcf.as_deref()).unwrap(),
                true,
                s.fab.as_deref().map(String::as_str),
            )?;
            before_after = Some([score.r1, f.r1]);
            if let (Some(a), Some(b)) = (score.r1, f.r1) {
                ensure!(
                    b <= a + 1e-7,
                    "合用候选后 R1 从 {a:.5} 升至 {b:.5}，已保留原模型。请逐个复核"
                )
            }
        }
    }
    for q in &mut rows {
        let i = q["site"].as_u64().unwrap() as usize;
        if apply && changes.contains_key(&i) {
            q["renamed"] = json!(s.model.atoms[i].key());
        }
    }
    let reapply = format!(
        "{} {} -e={} -scope={}{}{}{}",
        cmd,
        limited as u8,
        elements.iter().cloned().collect::<Vec<_>>().join(","),
        sites
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(","),
        if diff { " -diff" } else { "" },
        if force_geometry { " -geometry" } else { "" },
        if fast { " -fast" } else { "" }
    );
    rows.sort_by_key(|q| {
        (
            q["change"] != true,
            q["confident"] == true,
            q["site"].as_u64(),
        )
    });
    let report = json!({"kind":"atom-types","command":cmd,"relaxed":relaxed,"reapply":reapply,"rows":rows,"count":sites.len(),"library":s.library.len(),
        "percentage":fraction,"accepted":apply,"suggestions":n,"observations":scores.as_ref().map(|x|x.count),
        "r1_comparison":before_after,"map_sigma":grid.map(|g|g.sigma),"note":note});
    let msg = format!(
        "元素检查 · {} 个位点 · {} {n} 处",
        sites.len(),
        if apply { "已修改" } else { "建议修改" }
    );
    Ok(Answer {
        edit: apply,
        ..Answer::data(msg, report)
    })
}
