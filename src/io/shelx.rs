//! SHELXL line grammar, physical occupancy conversion and a canonical writer.
use super::super::crystal::*;
use anyhow::{Context, Result, bail, ensure};
use regex::Regex;
use std::{fmt::Write, sync::LazyLock};

pub const CARDS: &str = "ABIN ACTA AFIX ANIS ANSC ANSR BASF BIND BLOC BOND BUMP CELL CGLS CHIV CONF CONN DAMP DANG DEFS DELU DFIX DISP EADP END EQIV EXTI EXYZ FEND FLAT FMAP FRAG FREE FVAR GRID HFIX HKLF HOPE HTAB ISOR LAUE LATT LIST L.S. MERG MORE MOVE MPLA NCSY NEUT OMIT PART PLAN PRIG REM RESI RIGU RTAB SADI SAME SFAC SHEL SIMU SIZE SPEC STIR SUMP SWAT SYMM TEMP TIME TITL TWIN TWST UNIT WGHT WIGL WPDB XNPD ZERR XFILE XNPD DENS BEDE LONE MOLE LINK FEND";
pub fn studio(card: &str) -> bool {
    matches!(
        key(card).as_str(),
        "RADP" | "RIGID" | "AANGLE" | "ATORSION" | "AUEQ" | "AVOL" | "SAMEGROUP"
    )
}
pub fn key(card: &str) -> String {
    card.split_whitespace()
        .next()
        .unwrap_or("")
        .split(['_', '$'])
        .next()
        .unwrap_or("")
        .to_ascii_uppercase()
}
pub(crate) fn logical(text: &str) -> Vec<String> {
    let mut lines = vec![];
    let mut buf = String::new();
    for raw in text.lines() {
        let raw = raw.trim_start_matches('\u{feff}');
        // SHELXL writes indented comments after TITL (file name and version).
        // Keep them as comments when reflowing the file to column one.
        let indented = raw.starts_with(char::is_whitespace);
        let raw = raw.trim();
        if indented
            && buf.is_empty()
            && (raw.to_ascii_lowercase().starts_with("created by shelx")
                || (raw.split_whitespace().count() == 1
                    && raw.to_ascii_lowercase().ends_with(".res")))
        {
            lines.push(format!("REM {raw}"));
            continue;
        }
        if raw.is_empty() {
            continue;
        }
        let native = raw
            .strip_prefix("REM AS1 ")
            .filter(|x| !buf.is_empty() || studio(x));
        let mut l = if let Some(c) = native {
            c
        } else if key(raw) == "REM" {
            raw
        } else {
            raw.split('!').next().unwrap_or("").trim()
        };
        let more = l.ends_with('=') && key(l) != "REM";
        if more {
            l = l[..l.len() - 1].trim_end()
        }
        if !buf.is_empty() {
            buf.push(' ')
        }
        buf.push_str(l);
        if !more && !buf.is_empty() {
            lines.push(std::mem::take(&mut buf));
        }
    }
    if !buf.is_empty() {
        lines.push(buf)
    }
    lines
}
/// Decode sfac site-weight, positional and displacement free-variable codes.
pub fn decode(raw: f64, free: &[f64]) -> Result<f64> {
    let n = (raw.abs() / 10.).floor() as usize;
    let coeff = raw.abs() - 10. * n as f64;
    match n {
        0 => Ok(raw),
        1 => Ok(coeff.copysign(raw)),
        _ => {
            let f = *free
                .get(n - 1)
                .with_context(|| format!("缺少自由变量 FVAR {n}"))?;
            Ok(coeff * if raw < 0. { 1. - f } else { f })
        }
    }
}
pub fn occupancy(m: &Model, p: V, sof: f64) -> Result<f64> {
    Ok(decode(sof, &m.fvar)? * (m.ops.len() as f64 / m.mult(p) as f64))
}
/// Update the physical site fields together with their linked parameters. The surrounding
/// session transaction rolls back missing indices or inconsistent values.
pub fn replace_fvars(m: &mut Model, free: Vec<f64>) -> Result<()> {
    ensure!(
        !free.is_empty() && free.iter().all(|x| x.is_finite()),
        "FVAR 需要数值"
    );
    let mut last_u = 0.04;
    for i in 0..m.atoms.len() {
        if m.atoms[i].is_q() {
            continue;
        }
        let a = &mut m.atoms[i];
        for k in 0..3 {
            if let Some(code) = a.coord_code[k] {
                a.p[k] = decode(code, &free)?;
                a.sigma = None
            }
        }
        if let Some(sof) = a.sof.filter(|code| code.abs() >= 20.) {
            let raw = decode(sof, &free)?;
            let multiplicity = m.mult(m.atoms[i].p) as f64;
            m.atoms[i].occ = raw * m.ops.len() as f64 / multiplicity;
            m.atoms[i].occ_su = None
        }
        let a = &mut m.atoms[i];
        if let Some(link) = a.u_link {
            a.u = -link * last_u
        } else {
            if a.u_code.iter().any(Option::is_some) {
                if let Some(u) = &mut a.aniso {
                    for (k, x) in u.iter_mut().enumerate() {
                        if let Some(code) = a.u_code[k] {
                            *x = decode(code, &free)?
                        }
                    }
                    a.u = m.cell.cart_u(*u).trace() / 3.
                } else if let Some(code) = a.u_code[0] {
                    a.u = decode(code, &free)?
                }
                a.u_su = None;
                a.aniso_su = None;
            }
            last_u = a.u;
        }
    }
    for card in m.cards.iter().filter(|q| key(q) == "SUMP") {
        for token in card.split_whitespace().skip(4).step_by(2) {
            if let Ok(k) = token.parse::<usize>() {
                ensure!(k <= free.len(), "SUMP 需要 FVAR {k}")
            }
        }
    }
    m.fvar = free;
    Ok(())
}
pub fn encode(x: f64, fixed: bool) -> f64 {
    if fixed { x + 10f64.copysign(x) } else { x }
}
pub fn sof(m: &Model, a: &Atom) -> f64 {
    if let Some(raw) = a.sof
        && occupancy(m, a.p, raw).is_ok_and(|n| (n - a.occ).abs() < 1e-6)
    {
        return raw;
    }
    encode(a.occ * m.mult(a.p) as f64 / m.ops.len() as f64, a.fixed[3])
}
fn metrics(text: &str) -> Metrics {
    static FIELDS: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?im)^\s*REM\s+(R1_gt|R1_all|R1|wR_ref|wR2|wR2_gt|GOOF|Restrained_GOF|Shift_max|Shift_mean|Reflections_all|Reflections_gt|Parameters|Restraints|Hole|Peak|Flack|Rint|Rsig|Rmeas|Rpim|Delta_rho_rms|Completeness|Completeness_full|Theta_full|Theta_max|Theta_min|Reflections_measured|Reflections_unique|R\(int\)|R\(sigma\)|Max[ _]peak|Min[ _]hole)\s*=\s*([-+0-9.eE()]+)").unwrap()
    });
    static INLINE_GOF: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(
            r"(?im)^[ \t]*REM[ \t]+wR2\s*=\s*[-+0-9.eE]+,?\s+GooF\s*=\s*(?:S\s*=\s*)?([-+0-9.eE]+)",
        )
        .unwrap()
    });
    static R_ALL: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?im)^\s*REM\s+R1\s*=[^\n\r]*?\band\s+([0-9.eE+-]+)\s+for\s+all\s+\d+\s+data")
            .unwrap()
    });
    static ALL: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?i)for\s+all\s+(\d+)\s+data").unwrap());
    static PEAKS: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?i)highest difference peak\s*([-+0-9.]+),\s*deepest hole\s*([-+0-9.]+)")
            .unwrap()
    });
    static PAR: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?i)(\d+)\s+parameters refined").unwrap());
    static COUNTS: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?im)^\s*REM\s+R1\s*=\s*\S+\s+for\s+(\d+)\s+Fo").unwrap());
    static REST: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?i)parameters refined using\s+(\d+)\s+restraints?").unwrap()
    });
    static RMS: LazyLock<Regex> =
        LazyLock::new(|| Regex::new(r"(?i)1-sigma level\s*([-+0-9.eE]+)").unwrap());
    static COMBINED: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?im)^\s*REM\s+R(?:int|\(int\))\s*=\s*[-+0-9.eE]+[ ,;]+R(?:sig(?:ma)?|\(sigma\))\s*=\s*([-+0-9.eE]+)").unwrap()
    });
    static RESTR_GOOD: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?im)^\s*REM\s+[^\n\r]*?Restrained GooF\s*=\s*([-+0-9.eE]+)").unwrap()
    });
    static THRESHOLD: LazyLock<Regex> = LazyLock::new(|| {
        Regex::new(r"(?im)^[ \t]*REM[ \t]+Threshold[ \t]*=[ \t]*([^\n\r]{1,64})").unwrap()
    });
    let mut m = Metrics::default();
    for f in FIELDS.captures_iter(text) {
        let n = number(&f[2]).ok();
        match f[1].to_lowercase().as_str() {
            "rint" | "r(int)" => m.r_int = n,
            "rsig" | "r(sigma)" => m.r_sigma = n,
            "rmeas" => m.r_meas = n,
            "rpim" => m.r_pim = n,
            "reflections_measured" => m.measured = n.map(|v| v as usize),
            "reflections_unique" => m.unique = n.map(|v| v as usize),
            "theta_full" => m.theta_full = n,
            "theta_max" => m.theta_max = n,
            "theta_min" => m.theta_min = n,
            "completeness_full" => m.completeness_full = n,
            "max peak" | "max_peak" => m.residual[1] = n,
            "min hole" | "min_hole" => m.residual[0] = n,
            "wr2_gt" => m.wr2_gt = n,
            "restrained_gof" => m.gof_restrained = n,
            "delta_rho_rms" => m.residual_rms = n,
            "shift_mean" => m.mean_shift = n,
            "reflections_gt" => m.observed = n.map(|x| x as usize),
            "restraints" => m.restraints = n.map(|x| x as usize),
            "completeness" => m.completeness = n,
            "r1" | "r1_gt" => m.r1 = n,
            "r1_all" => m.r1_all = n,
            "wr_ref" | "wr2" => m.wr2 = n,
            "goof" => m.gof = n,
            "shift_max" => m.shift = n,
            "reflections_all" => m.reflections = n.map(|x| x as usize),
            "parameters" => m.parameters = n.map(|x| x as usize),
            "peak" => m.residual[1] = n,
            "hole" => m.residual[0] = n,
            "flack" => m.flack = Some(f[2].to_owned()),
            _ => {}
        }
    }
    if let Some(x) = COMBINED.captures_iter(text).last() {
        m.r_sigma = number(&x[1]).ok()
    }
    if let Some(x) = RESTR_GOOD.captures_iter(text).last() {
        m.gof_restrained = number(&x[1]).ok()
    }
    if let Some(x) = THRESHOLD.captures_iter(text).last() {
        m.threshold = Some(x[1].trim().into())
    }
    if let Some(x) = INLINE_GOF.captures_iter(text).last() {
        m.gof = number(&x[1]).ok()
    }
    if let Some(x) = R_ALL.captures_iter(text).last() {
        m.r1_all = number(&x[1]).ok()
    }
    if let Some(x) = ALL.captures(text) {
        m.reflections = x[1].parse().ok()
    }
    if let Some(x) = PAR.captures(text) {
        m.parameters = x[1].parse().ok()
    }
    if let Some(x) = COUNTS.captures(text) {
        m.observed = x[1].parse().ok();
        if m.threshold.is_none() && text.to_lowercase().contains("fo > 4sig(fo)") {
            m.threshold = Some("Fo > 4sig(Fo)".into())
        }
    }
    if let Some(x) = REST.captures(text) {
        m.restraints = x[1].parse().ok()
    }
    if let Some(x) = RMS.captures(text) {
        m.residual_rms = number(&x[1]).ok()
    }
    if let Some(x) = PEAKS.captures(text) {
        m.residual = [number(&x[2]).ok(), number(&x[1]).ok()]
    }
    if m.r1.is_some() || m.wr2.is_some() {
        m.result_source = Some("SHELX · REM".into())
    }
    if m.residual.iter().any(Option::is_some) {
        m.residual_source = Some("SHELX · REM".into())
    }
    if m.r_int.is_some() || m.r_sigma.is_some() {
        m.data_source = Some("SHELX · REM".into())
    }
    m
}
pub fn read(text: &str) -> Result<Model> {
    let lines = logical(text);
    let mut cell = None;
    let mut wave = 0.71073;
    let mut title = "Structure".to_string();
    let mut lat = 1;
    let mut gens = vec![];
    let mut sfac = vec![];
    let mut unit = vec![];
    let mut fvar = vec![];
    let mut z = 1.;
    let mut extras = vec![];
    for l in &lines {
        let x = l.split_whitespace().collect::<Vec<_>>();
        match key(l).as_str() {
            "TITL" => title = l[4..].trim().into(),
            "CELL" => {
                ensure!(x.len() >= 8, "CELL 需包含波长和六个晶胞参数");
                wave = number(x[1])?;
                cell = Some(Cell::new(values(&x[2..8])?.try_into().unwrap())?)
            }
            "ZERR" if x.len() >= 2 => {
                z = number(x[1])?;
                if x.len() >= 8 {
                    extras.push(l.to_owned())
                }
            }
            "LATT" if x.len() == 2 => lat = x[1].parse()?,
            "SYMM" => gens.push(Op::parse(l[4..].trim())?),
            "SFAC" => {
                if x.len() > 2 && number(x[2]).is_ok() {
                    extras.push(l.to_owned());
                    sfac.push(symbol(x[1])?)
                } else {
                    for e in &x[1..] {
                        sfac.push(symbol(e)?);
                    }
                }
            }
            "UNIT" => unit = values(&x[1..])?,
            "FVAR" => fvar.extend(values(&x[1..])?),
            "HKLF" | "END" => break,
            _ => {}
        }
    }
    let mut m = Model::new(
        &title,
        cell.context("缺少 SHELX CELL")?,
        shelx_ops(lat, &gens)?,
    );
    m.z = if z > 0. { z } else { 1. };
    m.wavelength = wave;
    m.metrics = metrics(text);
    m.unit = unit;
    m.sfac = sfac;
    m.extra = extras;
    let has_scale = !fvar.is_empty();
    if has_scale {
        m.fvar = fvar
    }
    let mut finished = false;
    let mut part = 0;
    let mut part_sof = None;
    let mut resi = String::new();
    let mut afix = 0;
    let mut positions = vec![];
    let mut last_u = 0.04;
    let mut frag = false;
    for l in &lines {
        let x = l.split_whitespace().collect::<Vec<_>>();
        let k = key(l);
        let is_peak = finished && x[0].to_ascii_uppercase().starts_with('Q') && x.len() >= 8;
        if finished && !is_peak {
            if k == "WGHT" {
                match crate::weighting::Scheme::parse(l) {
                    Ok(w) => crate::weighting::store(&mut m, Some(w)),
                    Err(e) => m.notes.push(format!("建议权重无效，已忽略 {l} · {e}")),
                }
            }
            continue;
        }
        if k == "FRAG" {
            frag = true
        }
        if frag {
            m.cards.push(l.clone());
            if k == "FEND" {
                frag = false
            }
            continue;
        }
        match k.as_str() {
            "HKLF" => {
                m.hklf = l.clone();
                finished = true;
                continue;
            }
            "END" => {
                finished = true;
                continue;
            }
            "TITL" | "CELL" | "ZERR" | "LATT" | "SYMM" | "SFAC" | "UNIT" | "FVAR" => continue,
            "PART" => {
                part = x.get(1).unwrap_or(&"0").parse()?;
                part_sof = x.get(2).map(|x| number(x)).transpose()?;
                continue;
            }
            "AFIX" => {
                afix = number(x.get(1).unwrap_or(&"0"))? as i32;
                if x.len() > 2 || matches!(afix, 6 | 9) {
                    m.extra.push(format!(
                        "AFIX@{} AFIX {afix}{}",
                        m.atoms.len(),
                        if x.len() > 2 {
                            format!(" {}", x[2..].join(" "))
                        } else {
                            String::new()
                        }
                    ))
                }
                continue;
            }
            "RESI" => {
                resi = if x.len() >= 2 && x[1] != "0" {
                    x[1..].join(" ")
                } else {
                    String::new()
                };
                continue;
            }
            "OMIT" if x.len() == 4 && x[1..].iter().all(|s| s.parse::<i32>().is_ok()) => {
                m.omit.insert([x[1].parse()?, x[2].parse()?, x[3].parse()?]);
                continue;
            }
            _ => {}
        }
        if !is_peak
            && (x.len() < 7
                || studio(&k)
                || CARDS.split_whitespace().any(|w| w == k)
                || x[1].parse::<usize>().is_err())
        {
            if k == "SAME" {
                positions.push(m.atoms.len())
            }
            m.cards.push(l.clone());
            continue;
        }
        let index: usize = x[1].parse()?;
        let el = if is_peak {
            "Q"
        } else {
            m.sfac
                .get(index.wrapping_sub(1))
                .with_context(|| format!("{} 的 SFAC 编号 {} 越界", x[0], index))?
        };
        let mut a = Atom::new(x[0], el, V::zeros());
        for i in 0..3 {
            let raw = number(x[2 + i])?;
            a.p[i] = decode(raw, &m.fvar)?;
            a.fixed[i] = raw.abs() >= 10.;
            if raw.abs() >= 20. {
                a.coord_code[i] = Some(raw)
            }
        }
        if is_peak {
            a.peak = Some(number(x[7])?);
            a.u = 0.05;
            m.atoms.push(a);
            continue;
        }
        a.part = part;
        a.resi = resi.clone();
        a.afix = afix;
        let raw = part_sof.unwrap_or(number(x[5])?);
        a.occ = occupancy(&m, a.p, raw)?;
        a.sof = Some(raw);
        a.fixed[3] = raw.abs() >= 10.;
        if x.len() >= 12 {
            let u = values(&x[6..12])?;
            let mut t = [0.; 6];
            for (i, j) in [0, 1, 2, 5, 4, 3].into_iter().enumerate() {
                t[i] = decode(u[j], &m.fvar)?
            }
            a.fixed[4] = u.iter().all(|x| (10.0..20.).contains(&x.abs()));
            if !a.fixed[4] {
                for (k, j) in [0, 1, 2, 5, 4, 3].into_iter().enumerate() {
                    if u[j].abs() >= 10. {
                        a.u_code[k] = Some(u[j])
                    }
                }
            }
            a.u = m.cell.cart_u(t).trace() / 3.;
            a.aniso = Some(t);
        } else {
            let u = number(x[6])?;
            if u <= -0.5 && u > -10. {
                a.u_link = Some(u);
                a.u = -u * last_u
            } else {
                a.fixed[4] = (10.0..20.).contains(&u.abs());
                if u.abs() >= 20. {
                    a.u_code[0] = Some(u)
                }
                a.u = decode(u, &m.fvar)?
            }
        }
        if a.u_link.is_none() {
            last_u = a.u
        }
        m.atoms.push(a);
    }
    super::same::bind(&mut m, &positions)?;
    // Store visual bond orders in REM lines so SHELXL can carry them
    // through a refinement without interpreting them as restraints.
    let mut map = std::collections::BTreeMap::new();
    for (i, a) in m.atoms.iter().enumerate() {
        map.insert(a.key().to_ascii_uppercase(), i);
    }
    let mut orders = vec![];
    m.cards.retain(|line| {
        let Some(q) = line.strip_prefix("REM AS1 BONDORDER ") else {
            return true;
        };
        let fields = q.split_whitespace().collect::<Vec<_>>();
        if let [order, left, right] = fields.as_slice()
            && let (Ok(n @ 1..=4), Some(&i), Some(&j)) = (
                order.parse::<u8>(),
                map.get(&left.to_ascii_uppercase()),
                map.get(&right.to_ascii_uppercase()),
            )
            && i != j
        {
            orders.push((i, j, n));
            return false;
        }
        true
    });
    for (i, j, n) in orders {
        m.bond_order(i, j, n)
    }
    crate::native::shared::import_olex(&mut m);
    crate::measure::load_shelx(&mut m);
    super::scoped::rebuild_topology(&mut m);
    if m.sfac.is_empty() && m.atoms.is_empty() {
        m.notes.push("仅包含晶胞参数，可添加元素和原子".into())
    }
    m.validate()?;
    m.metrics.fit_parameters = crate::quality::parameters::from_shelx(&m, has_scale);
    Ok(m)
}
pub fn lattice(ops: &[Op]) -> (i32, Vec<Op>) {
    let inversion = Op {
        r: -M::identity(),
        t: V::zeros(),
    };
    let sign = if ops.iter().any(|o| o.eq_mod(&inversion)) {
        1
    } else {
        -1
    };
    let cent = (1..=7)
        .filter(|&lat| {
            shelx_ops(lat * sign, &[])
                .unwrap()
                .iter()
                .all(|g| ops.iter().any(|o| o.eq_mod(g)))
        })
        .max_by_key(|n| shelx_ops(n * sign, &[]).unwrap().len())
        .unwrap_or(1)
        * sign;
    let mut generators = vec![];
    let cosets = shelx_ops(cent, &[]).unwrap();
    for o in ops {
        if cosets
            .iter()
            .any(|c| o.eq_mod(c) || generators.iter().any(|g| o.eq_mod(&c.compose(g))))
        {
            continue;
        }
        generators.push(o.clone());
    }
    (cent, generators)
}
pub fn write(m: &Model, peaks: bool) -> Result<String> {
    let mut s = String::new();
    writeln!(
        s,
        "TITL {}\nCELL {:.7} {}",
        m.title.replace(['\n', '\r'], " "),
        m.wavelength,
        m.cell
            .params
            .map(|t| format!("{t:.8}")
                .trim_end_matches('0')
                .trim_end_matches('.')
                .to_owned())
            .join(" ")
    )?;
    let errs = m
        .extra
        .iter()
        .find(|l| key(l) == "ZERR")
        .map(|l| l.split_whitespace().skip(2).collect::<Vec<_>>().join(" "))
        .unwrap_or("0 0 0 0 0 0".into());
    writeln!(s, "ZERR {} {errs}", m.z)?;
    let (lat, ops) = lattice(&m.ops);
    writeln!(s, "LATT {lat}")?;
    for o in ops {
        writeln!(s, "SYMM {}", o.xyz().to_ascii_uppercase())?
    }
    let mut sfac = m.sfac.clone();
    let c = m.counts();
    for el in c.keys() {
        if !sfac.contains(el) {
            sfac.push(el.clone())
        }
    }
    ensure!(!sfac.is_empty(), "请先指定 SFAC 或添加至少一个原子");
    if m.probe() == crate::radiation::Probe::Neutron {
        writeln!(s, "NEUT")?
    }
    if m.extra.iter().any(|l| key(l) == "SFAC") {
        for el in &sfac {
            if let Some(card) = m.extra.iter().find(|l| {
                key(l) == "SFAC"
                    && l.split_whitespace()
                        .nth(1)
                        .is_some_and(|e| e.eq_ignore_ascii_case(el))
            }) {
                let mut line = String::new();
                for t in card.split_whitespace() {
                    if line.len() + t.len() > 74 {
                        writeln!(s, "{line} =")?;
                        line = "   ".into()
                    }
                    if !line.is_empty() {
                        line.push(' ')
                    }
                    line += t;
                }
                writeln!(s, "{line}")?
            } else {
                writeln!(s, "SFAC {el}")?
            }
        }
    } else {
        writeln!(s, "SFAC {}", sfac.join(" "))?
    }
    // SHELXL reads DISP while building the scattering-factor table. UNIT
    // closes it. A two-value anomalous correction also needs the cross section.
    for l in m.cards.iter().filter(|q| key(q) == "DISP") {
        let tokens = l.split_whitespace().collect::<Vec<_>>();
        if tokens.len() == 4 {
            let element = strict_symbol(tokens[1])?;
            let mu = crate::radiation::absorption(m, &element)
                .with_context(|| format!("请在 {l} 后补充吸收截面 (barn)"))?;
            writeln!(s, "{l} {mu:.5}")?;
        } else {
            writeln!(s, "{l}")?
        }
    }
    let unit = sfac
        .iter()
        .enumerate()
        .map(|(i, e)| {
            m.unit
                .get(i)
                .copied()
                .unwrap_or_else(|| c.get(e).copied().unwrap_or(0.))
                .to_string()
        })
        .collect::<Vec<_>>();
    writeln!(s, "UNIT {}", unit.join(" "))?;
    if !m
        .cards
        .iter()
        .any(|l| matches!(key(l).as_str(), "L.S." | "CGLS"))
    {
        writeln!(s, "L.S. 6")?
    }
    for &(i, j, n) in &m.bond_orders {
        writeln!(
            s,
            "REM AS1 BONDORDER {n} {} {}",
            m.atoms[i].key(),
            m.atoms[j].key()
        )?
    }
    let mut cards = crate::native::shared::olex_cards(m)?;
    if !m.measurements.is_empty() {
        cards = Some(crate::measure::write_shelx(
            m,
            cards.unwrap_or_else(|| m.cards.clone()),
        )?)
    }
    let (extra, before) = super::same::plan(m, false)?;
    for l in cards.as_deref().unwrap_or(&m.cards).iter().chain(&extra) {
        if matches!(key(l).as_str(), "NEUT" | "DISP" | "SAME") {
            continue;
        }
        if studio(l) {
            let mut line = "REM AS1".to_string();
            for v in l.split_whitespace() {
                ensure!(v.len() <= 67, "扩展指令字段过长");
                if line.len() + 1 + v.len() > 77 {
                    writeln!(s, "{line} =")?;
                    line = "REM AS1".into()
                }
                line.push(' ');
                line.push_str(v);
            }
            writeln!(s, "{line}")?
        } else {
            writeln!(s, "{l}")?
        }
    }
    for [h, k, l] in &m.omit {
        writeln!(s, "OMIT {h} {k} {l}")?
    }
    if !m.fvar.is_empty() {
        writeln!(
            s,
            "FVAR {}",
            m.fvar
                .iter()
                .map(|t| format!("{t:.8}"))
                .collect::<Vec<_>>()
                .join(" ")
        )?
    }
    let headers = m
        .extra
        .iter()
        .filter_map(|x| {
            let (idx, l) = x.strip_prefix("AFIX@")?.split_once(' ')?;
            Some((
                (
                    idx.parse::<usize>().ok()?,
                    l.split_whitespace().nth(1)?.parse::<i32>().ok()?,
                ),
                l,
            ))
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    let (mut afix, mut part, mut resi) = (0, 0, String::new());
    for (i, a) in m.atoms.iter().enumerate().filter(|(_, a)| !a.is_q()) {
        ensure!(
            a.label.is_ascii() && a.label.len() <= 16,
            "SHELX 原子名需为 ASCII 且至多 16 位，收到 {}",
            a.label
        );
        let restart = afix != 0 && headers.contains_key(&(i, afix));
        if afix != 0 && (a.afix != afix || a.part != part || a.resi != resi || restart) {
            writeln!(s, "AFIX 0")?;
            afix = 0
        }
        if resi != a.resi {
            resi = a.resi.clone();
            writeln!(s, "RESI {}", if resi.is_empty() { "0" } else { &resi })?
        }
        if part != a.part {
            part = a.part;
            writeln!(s, "PART {part}")?
        }
        if afix != a.afix {
            afix = a.afix;
            if let Some(l) = headers.get(&(i, afix)) {
                writeln!(s, "{l}")?
            } else {
                writeln!(s, "AFIX {afix}")?
            }
        }
        if let Some(group) = before.get(&i) {
            for card in group {
                writeln!(s, "{card}")?
            }
        }
        let idx = sfac.iter().position(|e| e == &a.el).context("没有 SFAC")? + 1;
        let xyz = [0, 1, 2].map(|j| {
            a.coord_code[j]
                .filter(|&x| decode(x, &m.fvar).is_ok_and(|y| (y - a.p[j]).abs() < 1e-7))
                .unwrap_or_else(|| encode(a.p[j], a.fixed[j]))
        });
        let mut line = format!(
            "{:<5} {:>2} {} {:.7}",
            a.label,
            idx,
            xyz.map(|x| format!("{x:.8}")).join(" "),
            sof(m, a)
        );
        let thermal = |k: usize, x: f64| {
            a.u_code[k]
                .filter(|&code| decode(code, &m.fvar).is_ok_and(|v| (v - x).abs() < 1e-7))
                .unwrap_or_else(|| encode(x, a.fixed[4]))
        };
        let u = if let Some(t) = a.aniso {
            [0, 1, 2, 5, 4, 3].map(|k| thermal(k, t[k])).to_vec()
        } else {
            vec![a.u_link.unwrap_or_else(|| thermal(0, a.u))]
        };
        for n in u {
            if line.len() + 13 > 77 {
                writeln!(s, "{line} =")?;
                line = "  ".into()
            }
            write!(line, " {n:.8}")?;
        }
        writeln!(s, "{line}")?;
    }
    if afix != 0 {
        writeln!(s, "AFIX 0")?
    }
    if part != 0 {
        writeln!(s, "PART 0")?
    }
    if !resi.is_empty() {
        writeln!(s, "RESI 0")?
    }
    writeln!(
        s,
        "{}\nEND",
        if m.hklf.is_empty() { "HKLF 4" } else { &m.hklf }
    )?;
    if peaks {
        if let Some(next) = crate::weighting::proposed(m) {
            writeln!(s, "\n{next}")?
        }
        for a in m.atoms.iter().filter(|a| a.is_q()) {
            writeln!(
                s,
                "{} 1 {:.7} {:.7} {:.7} 11 0.05 {:.5}",
                a.label,
                a.p.x,
                a.p.y,
                a.p.z,
                a.peak.unwrap_or(0.)
            )?
        }
        let x = &m.metrics;
        if let Some(t) = &x.threshold
            && t.len() <= 60
            && !t.contains(['\r', '\n'])
        {
            writeln!(s, "REM Threshold = {t}")?
        }
        if let Some(t) = &x.flack
            && t.len() <= 60
            && !t.contains(['\r', '\n'])
        {
            writeln!(s, "REM Flack = {t}")?
        }
        for (name, f) in [
            ("Rint", x.r_int),
            ("Rsig", x.r_sigma),
            ("Rmeas", x.r_meas),
            ("Rpim", x.r_pim),
            ("Reflections_measured", x.measured.map(|v| v as f64)),
            ("Reflections_unique", x.unique.map(|v| v as f64)),
            ("Theta_min", x.theta_min),
            ("Theta_max", x.theta_max),
            ("Theta_full", x.theta_full),
            ("Completeness_full", x.completeness_full),
            ("Restrained_GOF", x.gof_restrained),
            ("wR2_gt", x.wr2_gt),
            ("Delta_rho_rms", x.residual_rms),
            ("Completeness", x.completeness),
            ("Shift_max", x.shift),
            ("Shift_mean", x.mean_shift),
            ("Reflections_all", x.reflections.map(|n| n as f64)),
            ("Reflections_gt", x.observed.map(|n| n as f64)),
            ("Parameters", x.parameters.map(|n| n as f64)),
            ("Restraints", x.restraints.map(|n| n as f64)),
            ("R1_gt", m.metrics.r1),
            ("R1_all", m.metrics.r1_all),
            ("wR_ref", m.metrics.wr2),
            ("GOOF", m.metrics.gof),
            ("Peak", m.metrics.residual[1]),
            ("Hole", m.metrics.residual[0]),
        ] {
            if let Some(f) = f {
                writeln!(s, "REM {name} = {f:.6}")?
            }
        }
    }
    let mut result = String::new();
    for line in s.lines() {
        if line.len() <= 79 {
            writeln!(result, "{line}")?;
            continue;
        }
        let kind = key(line);
        if matches!(kind.as_str(), "TITL" | "REM") {
            let mut rem = line;
            while rem.len() > 79 {
                let mut i = 75;
                while !rem.is_char_boundary(i) {
                    i -= 1
                }
                writeln!(result, "{}", &rem[..i])?;
                rem = &rem[i..];
                result.push_str("REM ");
            }
            writeln!(result, "{rem}")?;
        } else {
            let mut buf = String::new();
            for word in line.split_whitespace() {
                ensure!(word.len() <= 74, "SHELX 字段超过列宽 {word}");
                if buf.len() + 1 + word.len() > 77 {
                    writeln!(result, "{buf} =")?;
                    buf = "  ".into()
                }
                if !buf.is_empty() {
                    buf.push(' ')
                }
                buf.push_str(word)
            }
            writeln!(result, "{buf}")?;
        }
    }
    Ok(result)
}
pub fn validate_external(text: &str) -> Result<()> {
    // A file selected as experimental data must never become a file-system instruction.
    for line in logical(text) {
        if line.trim_start().starts_with(['+', '@', '$'])
            || line.contains('\0')
            || line.contains("..\\")
            || line.contains("../")
        {
            bail!("请先在编辑器中展开外部包含文件，当前行为 {line}");
        }
    }
    Ok(())
}
