use crate::crystal::*;
use anyhow::{Context, Result, bail, ensure};
use std::{collections::BTreeMap, fmt::Write};

#[derive(Debug, Default)]
pub struct Block {
    pub name: String,
    pub cols: BTreeMap<String, Vec<String>>,
    pub loops: Vec<Vec<String>>,
    pub duplicates: Vec<String>,
}
impl Block {
    pub fn site_count(&self) -> usize {
        [
            "atom_site_label",
            "atom_site_label_atom_id",
            "atom_site_auth_atom_id",
            "atom_site_id",
        ]
        .iter()
        .map(|k| self.col(k).len())
        .max()
        .unwrap_or_default()
    }
    pub fn col(&self, k: &str) -> &[String] {
        self.cols.get(k).map(Vec::as_slice).unwrap_or_default()
    }
    pub fn row<'a>(&'a self, ks: &[&str], i: usize) -> &'a str {
        ks.iter()
            .find_map(|k| {
                self.col(k)
                    .get(i)
                    .filter(|x| !matches!(x.as_str(), "" | "." | "?"))
            })
            .map(|s| s.as_str())
            .unwrap_or_default()
    }
    pub fn val(&self, ks: &[&str]) -> &str {
        self.row(ks, 0)
    }
    pub fn num(&self, k: &str) -> Option<f64> {
        number(self.val(&[k])).ok()
    }
    pub fn cell(&self) -> Result<Cell> {
        let mut p = [0.; 6];
        for (i, k) in [
            "cell_length_a",
            "cell_length_b",
            "cell_length_c",
            "cell_angle_alpha",
            "cell_angle_beta",
            "cell_angle_gamma",
        ]
        .iter()
        .enumerate()
        {
            p[i] = self
                .num(k)
                .with_context(|| format!("data_{} 缺少 _{k}", self.name))?;
        }
        Cell::new(p)
    }
}
struct Token<'a> {
    s: &'a str,
    quoted: bool,
}
fn tokens(s: &str) -> Result<Vec<Token<'_>>> {
    let b = s.as_bytes();
    let mut i = 0;
    let mut out = vec![];
    while i < b.len() {
        if b[i].is_ascii_whitespace() {
            i += 1;
            continue;
        }
        if b[i] == b'#' {
            while i < b.len() && b[i] != b'\n' {
                i += 1
            }
            continue;
        }
        if b[i] == b';' && (i == 0 || b[i - 1] == b'\n') {
            i += 1;
            let start = i;
            while i + 1 < b.len() && !(b[i] == b'\n' && b[i + 1] == b';') {
                i += 1
            }
            ensure!(i + 1 < b.len(), "CIF 多行文本未闭合");
            out.push(Token {
                s: s[start..i].trim_end_matches('\r'),
                quoted: true,
            });
            i += 2;
        } else if matches!(b[i], b'\'' | b'"') {
            let q = b[i];
            i += 1;
            let start = i;
            while i < b.len()
                && !(b[i] == q && (i + 1 == b.len() || b[i + 1].is_ascii_whitespace()))
            {
                i += 1
            }
            ensure!(i < b.len(), "CIF 引号未闭合");
            out.push(Token {
                s: &s[start..i],
                quoted: true,
            });
            i += 1;
        } else {
            let start = i;
            while i < b.len() && !b[i].is_ascii_whitespace() {
                i += 1
            }
            out.push(Token {
                s: &s[start..i],
                quoted: false,
            });
        }
    }
    Ok(out)
}
fn key(t: &str) -> String {
    t.trim_start_matches('_')
        .to_ascii_lowercase()
        .replace('.', "_")
}
fn tag(t: &Token<'_>) -> bool {
    !t.quoted && t.s.starts_with('_')
}
fn stop(t: &Token<'_>) -> bool {
    !t.quoted
        && (tag(t)
            || t.s.eq_ignore_ascii_case("loop_")
            || t.s.eq_ignore_ascii_case("stop_")
            || t.s.get(..5).is_some_and(|x| {
                x.eq_ignore_ascii_case("data_") || x.eq_ignore_ascii_case("save_")
            }))
}
pub fn blocks(text: &str) -> Result<Vec<Block>> {
    let ts = tokens(text.trim_start_matches('\u{feff}'))?;
    let mut b = Block::default();
    let mut out = vec![];
    let mut i = 0;
    while i < ts.len() {
        let t = &ts[i];
        i += 1;
        if !t.quoted
            && t.s
                .get(..5)
                .is_some_and(|x| x.eq_ignore_ascii_case("data_"))
        {
            if !b.cols.is_empty() {
                out.push(std::mem::take(&mut b))
            }
            b.name = t.s[5..].into();
        } else if !t.quoted && t.s.eq_ignore_ascii_case("loop_") {
            let mut keys = vec![];
            while i < ts.len() && tag(&ts[i]) {
                keys.push(key(ts[i].s));
                i += 1
            }
            ensure!(!keys.is_empty(), "CIF loop_ 中没有数据项");
            let start = i;
            while i < ts.len() && !stop(&ts[i]) {
                i += 1
            }
            ensure!(
                (i - start) % keys.len() == 0,
                "_{} 所在的 loop_ 有 {} 个值，无法分为 {} 列",
                keys[0],
                i - start,
                keys.len()
            );
            for (j, k) in keys.iter().enumerate() {
                if i > start
                    && b.cols
                        .insert(
                            k.clone(),
                            ts[start + j..i]
                                .iter()
                                .step_by(keys.len())
                                .map(|v| v.s.to_owned())
                                .collect(),
                        )
                        .is_some()
                {
                    b.duplicates.push(k.clone())
                }
            }
            if i > start {
                b.loops.push(keys);
            }
        } else if tag(t) {
            ensure!(i < ts.len() && !stop(&ts[i]), "CIF 项 {} 缺值", t.s);
            if b.cols.insert(key(t.s), vec![ts[i].s.into()]).is_some() {
                b.duplicates.push(key(t.s))
            }
            i += 1;
        }
    }
    if !b.cols.is_empty() {
        out.push(b)
    }
    ensure!(!out.is_empty(), "找不到 CIF 数据块");
    Ok(out)
}
pub fn su(s: &str) -> f64 {
    let Some((v, e)) = s.split_once('(') else {
        return 0.;
    };
    let Some((digits, exponent)) = e.split_once(')') else {
        return 0.;
    };
    let decimals = v.split_once('.').map_or(0, |x| x.1.len());
    let power = exponent
        .trim_start_matches(['e', 'E'])
        .parse::<i32>()
        .unwrap_or(0);
    let err = digits.parse::<f64>().unwrap_or_default()
        * 10f64.powi(power.saturating_sub(decimals as i32).clamp(-300, 300));
    if err.is_finite() && err > 0. { err } else { 0. }
}
fn positive(x: f64) -> Option<f64> {
    (x > 0. && x.is_finite()).then_some(x)
}
/// Use two significant digits of the standard uncertainty. Set full=true for
/// CIF data interchange, retaining extra decimals for downstream calculations.
pub fn with_su(x: f64, error: f64, fallback: usize, full: bool) -> String {
    if !(error > 0. && error.is_finite()) {
        return format!("{x:.fallback$}");
    }
    let digits = (1. - error.log10().floor()).clamp(0., 14.) as usize;
    let digits = if full {
        digits.max(fallback.min(8))
    } else {
        digits
    };
    let e = (error * 10f64.powi(digits as i32)).round();
    if e < 1. {
        return format!("{x:.fallback$}");
    }
    format!("{x:.digits$}({e:.0})")
}
pub(crate) fn reported(b: &Block, wavelength: f64) -> Metrics {
    let mut v = Metrics {
        fit_parameters: crate::quality::parameters::from_cif(b),
        r1: b
            .num("refine_ls_r_factor_gt")
            .or_else(|| b.num("refine_ls_r_factor_obs")),
        r1_all: b.num("refine_ls_r_factor_all"),
        wr2: b
            .num("refine_ls_wr_factor_ref")
            .or_else(|| b.num("refine_ls_wr_factor_all")),
        gof: b
            .num("refine_ls_goodness_of_fit_ref")
            .or_else(|| b.num("refine_ls_goodness_of_fit_all")),
        residual: [
            b.num("refine_diff_density_min"),
            b.num("refine_diff_density_max"),
        ],
        completeness: b
            .num("diffrn_measured_fraction_theta_max")
            .or_else(|| b.num("diffrn_reflns_laue_measured_fraction_max")),
        point_completeness: b.num("diffrn_reflns_point_group_measured_fraction_max"),
        completeness_full: b
            .num("diffrn_measured_fraction_theta_full")
            .or_else(|| b.num("diffrn_reflns_laue_measured_fraction_full")),
        theta_full: b.num("diffrn_reflns_theta_full"),
        theta_min: b.num("diffrn_reflns_theta_min"),
        theta_max: b.num("diffrn_reflns_theta_max"),
        threshold: Some(b.val(&["reflns_threshold_expression", "reflns_observed_criterion"]))
            .filter(|s| !s.is_empty())
            .map(str::to_owned),
        wr2_gt: b
            .num("refine_ls_wr_factor_gt")
            .or_else(|| b.num("refine_ls_wr_factor_obs")),
        friedel_coverage: b.num("reflns_friedel_fraction_max"),
        reflections: b.num("refine_ls_number_reflns").map(|t| t as usize),
        parameters: b.num("refine_ls_number_parameters").map(|t| t as usize),
        shift: b
            .num("refine_ls_shift/su_max")
            .or_else(|| b.num("refine_ls_shift/esd_max")),
        flack: b
            .col("refine_ls_abs_structure_flack")
            .first()
            .filter(|s| !matches!(s.as_str(), "." | "?"))
            .cloned(),
        r_int: b.num("diffrn_reflns_av_r_equivalents"),
        r_sigma: b.num("diffrn_reflns_av_sigmai/neti"),
        residual_rms: b.num("refine_diff_density_rms"),
        gof_restrained: b.num("refine_ls_restrained_s_all"),
        mean_shift: b
            .num("refine_ls_shift/su_mean")
            .or_else(|| b.num("refine_ls_shift/esd_mean")),
        restraints: b.num("refine_ls_number_restraints").map(|n| n as usize),
        measured: b.num("diffrn_reflns_number").map(|n| n as usize),
        unique: b.num("reflns_number_total").map(|n| n as usize),
        observed: b
            .num("reflns_number_gt")
            .or_else(|| b.num("reflns_number_observed"))
            .map(|n| n as usize),
        d_min: b
            .num("diffrn_reflns_theta_max")
            .filter(|&a| a > 0. && a <= 90.)
            .map(|a| wavelength / (2. * a.to_radians().sin())),
        d_max: b
            .num("diffrn_reflns_theta_min")
            .filter(|&a| a > 0. && a <= 90.)
            .map(|a| wavelength / (2. * a.to_radians().sin())),
        ..Default::default()
    };
    if v.r_int.is_some() || v.r_sigma.is_some() {
        v.data_source = Some("CIF".into())
    }
    if v.residual.iter().any(Option::is_some) || v.residual_rms.is_some() {
        v.residual_source = Some("CIF".into())
    }
    if v.r1.is_some() || v.wr2.is_some() || v.gof.is_some() || v.r1_all.is_some() {
        v.result_source = Some("CIF".into())
    }
    v
}
fn embedded(b: &Block) -> Result<Model> {
    let mut inner = super::records::read_shelx(b)?;
    let mut v = reported(b, inner.wavelength);
    v.supplement(&inner.metrics);
    inner.metrics = v;
    super::records::read_fields(&mut inner, b)?;
    Ok(inner)
}
pub fn model(b: &Block) -> Result<Model> {
    if b.cell().is_err() && !super::records::instructions(b).is_empty() {
        return embedded(b);
    }
    let cell = b.cell()?;
    let name = b.val(&[
        "space_group_name_h-m_alt",
        "symmetry_space_group_name_h-m",
        "space_group_name_h-m_ref",
        "space_group_name_h-m",
        "space_group_it_number",
        "symmetry_int_tables_number",
    ]);
    let hall = b.val(&["space_group_name_hall", "symmetry_space_group_name_hall"]);
    let g = GROUPS
        .iter()
        .find(|g| g.hall.trim() == hall.trim())
        .or_else(|| group(name));
    let mut ops = vec![];
    for s in b
        .col("space_group_symop_operation_xyz")
        .iter()
        .chain(b.col("symmetry_equiv_pos_as_xyz"))
    {
        let op = Op::parse(s)?.canonical();
        if !ops.iter().any(|x: &Op| x.eq_mod(&op)) {
            ops.push(op)
        }
    }
    let mut notes = vec![];
    if ops.is_empty() {
        if let Some(g) = g {
            ops = group_ops(g)
        } else if name.is_empty() && hall.is_empty() {
            ops.push(Op::identity());
            notes.push("文件未指定空间群，按 P 1 读取".into())
        } else {
            bail!("找不到空间群 {name} {hall}，请补充对称操作")
        }
    }
    if let Some(g) = g
        && g.ops.len() != ops.len()
    {
        notes.push(format!(
            "{} 的标准操作数为 {}。按文件中的 {} 个显式操作计算",
            g.xhm,
            g.ops.len(),
            ops.len()
        ));
    }
    let mut m = Model::new(&b.name, cell, ops);
    m.notes = notes;
    m.z = b
        .num("cell_formula_units_z")
        .or_else(|| b.num("cell_z_pdb"))
        .filter(|z| *z > 0.)
        .unwrap_or(1.);
    let errors = [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ]
    .map(|k| su(b.val(&[&format!("cell_{k}")])));
    if errors.iter().any(|x| *x > 0.) {
        m.extra.push(format!(
            "ZERR {} {}",
            m.z,
            errors.map(|e| e.to_string()).join(" ")
        ));
    }
    m.wavelength = b
        .num("diffrn_radiation_wavelength")
        .or_else(|| b.num("diffrn_radiation_wavelength_wavelength"))
        .filter(|l| *l > 0.)
        .unwrap_or(0.71073);
    let coord = if !b.col("atom_site_fract_x").is_empty() {
        "fract"
    } else {
        "cartn"
    };
    let axis = ["x", "y", "z"].map(|s| format!("atom_site_{coord}_{s}"));
    let mut part_codes = BTreeMap::<String, i32>::new();
    let pdbx = b.col("atom_site_label").is_empty() && b.site_count() > 0;
    let frame = super::pdb::Frame::from_cif(b, &m.cell)?;
    let first_model = b.val(&["atom_site_pdbx_pdb_model_num"]);
    let mut skipped = 0;
    let mut pdb_ids = BTreeMap::new();
    for i in 0..b.site_count() {
        let read = |k: &str| b.row(&[k], i);
        if pdbx && read("atom_site_pdbx_pdb_model_num") != first_model {
            skipped += 1;
            continue;
        }
        let site = pdbx.then(|| super::pdb::Site::from_cif(b, i));
        let generated;
        let label = if let Some(site) = &site {
            ensure!(
                pdb_ids.insert(site.id.clone(), m.atoms.len()).is_none(),
                "mmCIF 原子序号重复 {}",
                site.id
            );
            generated = site.label();
            &generated
        } else {
            read("atom_site_label")
        };
        let sym = read("atom_site_type_symbol");
        let el = symbol(if sym.is_empty() { label } else { sym })?;
        let xyz = axis.each_ref().map(|k| read(k));
        let mut p = vector(&xyz).with_context(|| format!("原子 {label} 的坐标错误"))?;
        if coord == "cartn" {
            p = frame.fractional(&m.cell, p)
        }
        let mut a = Atom::new(label, &el, p);
        if coord == "fract" && xyz.iter().any(|s| s.contains('(')) {
            a.sigma = Some(V::from(xyz.map(su)))
        }
        if !read("atom_site_occupancy").is_empty() {
            a.occ = number(read("atom_site_occupancy"))?
        }
        a.u = number(read("atom_site_u_iso_or_equiv"))
            .ok()
            .or_else(|| {
                number(read("atom_site_b_iso_or_equiv"))
                    .ok()
                    .map(|x| x / (8. * std::f64::consts::PI.powi(2)))
            })
            .unwrap_or(0.04);
        a.occ_su = positive(su(read("atom_site_occupancy")));
        a.u_su = positive(su(read("atom_site_u_iso_or_equiv"))).or_else(|| {
            positive(su(read("atom_site_b_iso_or_equiv")) / (8. * std::f64::consts::PI.powi(2)))
        });
        a.assembly = read("atom_site_disorder_assembly").into();
        let part = read("atom_site_disorder_group");
        if !part.is_empty() {
            let n = part_codes.len() as i32 + 1;
            a.part = part
                .parse()
                .unwrap_or_else(|_| *part_codes.entry(part.into()).or_insert(n))
        }
        a.charge = b
            .row(&["atom_site_charge", "atom_site_pdbx_formal_charge"], i)
            .parse()
            .unwrap_or(0);
        if let Some(site) = site {
            site.decorate(&mut a)
        }
        m.atoms.push(a);
    }
    if skipped != 0 {
        m.notes.push(format!(
            "mmCIF 载入模型 {first_model}，其余模型另有 {skipped} 条坐标"
        ))
    }
    if pdbx {
        super::pdb::read_tensors(b, &mut m, &pdb_ids, &frame, skipped > 0)?
    }
    let ids: BTreeMap<_, _> = m
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.label.to_ascii_uppercase(), i))
        .collect();
    let (tag, factor) = if b.col("atom_site_aniso_u_11").is_empty() {
        ("b", 1. / (8. * std::f64::consts::PI.powi(2)))
    } else {
        ("u", 1.)
    };
    for (i, k) in b.col("atom_site_aniso_label").iter().enumerate() {
        if let Some(&j) = ids.get(&k.to_ascii_uppercase()) {
            let mut u = [0.; 6];
            let mut err = [0.; 6];
            let mut good = true;
            for (c, ij) in ["11", "22", "33", "12", "13", "23"].iter().enumerate() {
                let value = b.row(&[&format!("atom_site_aniso_{tag}_{ij}")], i);
                if let Ok(x) = number(value) {
                    u[c] = x * factor;
                    err[c] = su(value) * factor
                } else {
                    good = false
                }
            }
            if good {
                if err.iter().any(|x| *x > 0.) {
                    m.atoms[j].aniso_su = Some(err)
                }
                m.atoms[j].aniso = Some(u);
                m.atoms[j].u = m.cell.cart_u(u).trace() / 3.;
            } else {
                m.notes.push(format!("{k} 缺少部分 Uij，使用 Uiso"))
            }
        }
    }
    if m.atoms.is_empty() {
        if !super::records::instructions(b).is_empty() {
            return embedded(b);
        }
        let formula = b.val(&["chemical_formula_sum"]);
        if !formula.is_empty() {
            match crate::chemistry::Formula::parse(formula) {
                Ok(f) => f.declare(&mut m),
                Err(e) => m.notes.push(format!("无法从组成建立 UNIT · {e}")),
            }
        }
    }
    m.metrics = reported(b, m.wavelength);
    for (k, val) in &b.cols {
        if val.len() == 1
            && val[0].len() < 4096
            && !k.starts_with("atom_site_")
            && !k.starts_with("shelx_")
            && !k.starts_with("refln_")
            && !k.starts_with("geom_")
        {
            m.metadata.insert(k.clone(), val[0].clone());
        }
    }
    super::records::read_fields(&mut m, b)?;
    if m.probe() != crate::radiation::Probe::Xray {
        m.probe().set(&mut m)
    }
    m.fix_unit();
    if !super::records::instructions(b).is_empty() {
        match super::records::restore(&m, b) {
            Ok(x) => m = x,
            Err(e) => m
                .notes
                .push(format!("使用 CIF 原子表，未合并内嵌精修记录。{e}")),
        }
    }
    let site_indices = m
        .atoms
        .iter()
        .enumerate()
        .map(|(i, a)| (a.key().to_ascii_uppercase(), i))
        .collect::<BTreeMap<_, _>>();
    for (row, a) in b.col("geom_bond_atom_site_label_1").iter().enumerate() {
        let order = match b
            .row(&["ccdc_geom_bond_type", "geom_bond_type"], row)
            .to_ascii_uppercase()
            .as_str()
        {
            "1" | "S" | "SING" => 1,
            "2" | "D" | "DOUB" => 2,
            "3" | "T" | "TRIP" => 3,
            "4" | "A" | "AROM" => 4,
            _ => continue,
        };
        let sym = [
            b.row(&["geom_bond_site_symmetry_1"], row),
            b.row(&["geom_bond_site_symmetry_2"], row),
        ];
        if sym.iter().any(|s| !s.is_empty() && *s != "1_555") {
            continue;
        }
        let c = b.row(&["geom_bond_atom_site_label_2"], row);
        if let (Some(&i), Some(&j)) = (
            site_indices.get(&a.to_ascii_uppercase()),
            site_indices.get(&c.to_ascii_uppercase()),
        ) && i != j
        {
            m.bond_order(i, j, order);
        }
    }
    crate::measure::load_cif(&mut m, b);
    m.validate()?;
    Ok(m)
}
pub fn read(text: &str, block: Option<&str>) -> Result<Model> {
    let a = blocks(text)?;
    let b = if let Some(k) = block {
        a.iter().find(|x| x.name.eq_ignore_ascii_case(k))
    } else {
        a.iter().find(|b| b.site_count() > 0).or_else(|| {
            a.iter()
                .find(|b| b.cell().is_ok() || !super::records::instructions(b).is_empty())
        })
    };
    model(b.context("找不到指定的晶体结构数据块")?)
}
pub fn quote(s: &str) -> String {
    if s.is_empty() {
        return "''".into();
    }
    if s.contains('\n') || s.contains('\'') && s.contains('"') {
        return format!("\n;{}\n;", s.replace("\n;", "\n ;"));
    }
    if !s.is_ascii()
        || s.starts_with(['_', '#', '$', ';', '[', ']'])
        || s.contains([' ', '\t', '\'', '"'])
        || ["loop_", "data_", "stop_", "save_", "global_"]
            .iter()
            .any(|x| s.to_ascii_lowercase().starts_with(x))
    {
        if s.contains('\'') {
            format!("\"{s}\"")
        } else {
            format!("'{s}'")
        }
    } else {
        s.into()
    }
}
pub fn order_code(o: Option<u8>) -> &'static str {
    match o {
        Some(1) => "S",
        Some(2) => "D",
        Some(3) => "T",
        Some(4) => "A",
        _ => "?",
    }
}
pub fn write(m: &Model) -> String {
    let mut s = write_sites(m);
    write_summary(m, &mut s);
    let mut header = false;
    for &(i, j, order) in &m.bond_orders {
        let (a, b) = (&m.atoms[i], &m.atoms[j]);
        if a.is_q() || b.is_q() || m.exclude.contains(&(i, j)) {
            continue;
        }
        if !header {
            s += "\nloop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\n_ccdc_geom_bond_type\n";
            header = true
        }
        writeln!(
            s,
            "{} {} {:.6} {}",
            quote(&a.key()),
            quote(&b.key()),
            (m.cell.a * (a.p - b.p)).norm(),
            order_code(Some(order))
        )
        .unwrap()
    }
    s
}
pub(crate) fn write_full_range(v: &Metrics, s: &mut String) {
    if let Some(a) = v.theta_full {
        writeln!(s, "_diffrn_reflns_theta_full {a}").unwrap()
    }
    if let Some(x) = v.completeness_full {
        writeln!(s, "_diffrn_measured_fraction_theta_full {x}").unwrap()
    }
}
pub fn write_summary(m: &Model, s: &mut String) {
    let v = &m.metrics;
    for (tag, x) in [
        ("diffrn_reflns_av_R_equivalents", v.r_int),
        ("diffrn_reflns_av_sigmaI/netI", v.r_sigma),
        ("diffrn_measured_fraction_theta_max", v.completeness),
        (
            "diffrn_reflns_point_group_measured_fraction_max",
            v.point_completeness,
        ),
        ("reflns_Friedel_fraction_max", v.friedel_coverage),
        ("diffrn_reflns_number", v.measured.map(|q| q as f64)),
        ("reflns_number_total", v.unique.map(|q| q as f64)),
    ] {
        if let Some(x) = x {
            writeln!(s, "_{tag} {x}").unwrap()
        }
    }
    if let Some(gt) = v.observed
        && v.unique.is_none_or(|n| gt <= n)
    {
        writeln!(s, "_reflns_number_gt {gt}").unwrap()
    }
    if let Some(t) = &v.threshold {
        writeln!(s, "_reflns_threshold_expression {}", quote(t)).unwrap()
    }
    write_full_range(v, s);
    for (limit, d, theta) in [("min", v.d_max, v.theta_min), ("max", v.d_min, v.theta_max)] {
        if let Some(a) = theta {
            writeln!(s, "_diffrn_reflns_theta_{limit} {a}").unwrap()
        } else if let Some(x) = d
            && m.wavelength <= 2. * x
        {
            writeln!(
                s,
                "_diffrn_reflns_theta_{limit} {:.6}",
                (m.wavelength / (2. * x)).asin().to_degrees()
            )
            .unwrap()
        }
    }
}
pub fn write_sites(m: &Model) -> String {
    let mut s = String::new();
    let title = m
        .title
        .chars()
        .filter(|x| x.is_ascii_alphanumeric() || *x == '_' || *x == '-')
        .take(70)
        .collect::<String>();
    writeln!(
        s,
        "data_{}\n_audit_creation_method 'Ariadne Studio {}'",
        if title.is_empty() {
            "structure"
        } else {
            &title
        },
        env!("CARGO_PKG_VERSION")
    )
    .unwrap();
    for ((k, x), err) in [
        "length_a",
        "length_b",
        "length_c",
        "angle_alpha",
        "angle_beta",
        "angle_gamma",
    ]
    .iter()
    .zip(m.cell.params)
    .zip(m.cell_su())
    {
        writeln!(s, "_cell_{k} {}", with_su(x, err, 8, true)).unwrap();
    }
    writeln!(s,"_cell_volume {}\n_cell_formula_units_Z {}\n_diffrn_radiation_wavelength {:.8}\n_chemical_formula_sum {}",with_su(m.cell.volume,crate::uncertainty::GeometrySu::new(m).volume().unwrap_or(0.),6,true),m.z,m.wavelength,quote(&m.formula())).unwrap();
    if let Some(g) = match_group(&m.ops) {
        writeln!(
            s,
            "_space_group_name_H-M_alt {}\n_space_group_name_Hall {}\n_space_group_IT_number {}",
            quote(&g.hm),
            quote(&g.hall),
            g.no
        )
        .unwrap();
    }
    writeln!(s, "_diffrn_radiation_probe {}", m.probe().cif()).unwrap();
    if let Some(v) = crate::scattering::attenuation(m) {
        writeln!(s, "_exptl_absorpt_coefficient_mu {v:.5}").unwrap()
    }
    super::records::write_fields(m, &mut s);
    for (k, n) in [
        ("ls_R_factor_gt", m.metrics.r1),
        ("ls_R_factor_all", m.metrics.r1_all),
        ("ls_wR_factor_ref", m.metrics.wr2),
        ("ls_wR_factor_gt", m.metrics.wr2_gt),
        ("ls_goodness_of_fit_ref", m.metrics.gof),
        ("ls_number_reflns", m.metrics.reflections.map(|v| v as f64)),
        (
            "ls_number_parameters",
            m.metrics.parameters.map(|v| v as f64),
        ),
        ("ls_shift/su_max", m.metrics.shift),
        ("ls_shift/su_mean", m.metrics.mean_shift),
        ("ls_restrained_S_all", m.metrics.gof_restrained),
        (
            "ls_number_restraints",
            m.metrics.restraints.map(|x| x as f64),
        ),
        ("diff_density_rms", m.metrics.residual_rms),
    ] {
        if let Some(n) = n {
            writeln!(s, "_refine_{k} {n}").unwrap();
        }
    }
    for (k, value) in ["min", "max"].iter().zip(m.metrics.residual) {
        if let Some(v) = value {
            writeln!(s, "_refine_diff_density_{k} {v}").unwrap()
        }
    }
    if let Some(f) = &m.metrics.flack {
        writeln!(s, "_refine_ls_abs_structure_Flack {}", quote(f)).unwrap();
    }
    if let Some(r) = &m.metrics.fit_parameters {
        if let Some(t) = r.find("EXTI") {
            writeln!(
                s,
                "_refine_ls_extinction_coef {}",
                with_su(t.value, t.su.unwrap_or_default(), 10, true)
            )
            .unwrap();
        }
        if let Some(v) = &r.extinction_method {
            writeln!(s, "_refine_ls_extinction_method {}", quote(v)).unwrap()
        }
        if let Some(v) = &r.weighting_details {
            writeln!(s, "_refine_ls_weighting_details {}", quote(v)).unwrap()
        }
        if !m.metadata.contains_key("refine_ls_abs_structure_details")
            && !m.cif_tables.iter().any(|t| {
                t.fields
                    .iter()
                    .any(|k| k == "refine_ls_abs_structure_details")
            })
        {
            if let Some(text) = &r.absolute_details {
                writeln!(s, "_refine_ls_abs_structure_details {}", quote(text)).unwrap()
            } else if let Some(n) = r.quotients
                && r.find("Parsons").is_some()
                && m.metrics.flack.is_some()
            {
                writeln!(s,"_refine_ls_abs_structure_details 'Flack x from {n} selected quotients (Parsons method)'").unwrap()
            }
        }
    }
    s += "\nloop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n";
    for (i, op) in m.ops.iter().enumerate() {
        writeln!(s, "{} '{}'", i + 1, op.xyz()).unwrap()
    }
    let atoms = m.atoms.iter().filter(|a| !a.is_q()).collect::<Vec<_>>();
    if !atoms.is_empty() {
        s += "\nloop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n_atom_site_U_iso_or_equiv\n_atom_site_adp_type\n_atom_site_disorder_assembly\n_atom_site_disorder_group\n_atom_site_site_symmetry_order\n";
        for a in &atoms {
            let sigma = a.sigma.unwrap_or_default();
            let xyz = [0, 1, 2]
                .map(|i| with_su(a.p[i], sigma[i], 10, true))
                .join(" ");
            writeln!(
                s,
                "{} {} {} {} {} {} {} {} {}",
                quote(&a.key()),
                a.el,
                xyz,
                with_su(a.occ, a.occ_su.unwrap_or(0.), 8, true),
                with_su(a.u, a.u_su.unwrap_or(0.), 9, true),
                if a.aniso.is_some() { "Uani" } else { "Uiso" },
                if a.assembly.is_empty() {
                    ".".into()
                } else {
                    quote(&a.assembly)
                },
                if a.part == 0 {
                    ".".into()
                } else {
                    a.part.to_string()
                },
                m.ops.len() / m.mult(a.p)
            )
            .unwrap()
        }
    }
    if atoms.iter().any(|a| a.aniso.is_some()) {
        s += "\nloop_\n_atom_site_aniso_label\n";
        for ij in ["11", "22", "33", "12", "13", "23"] {
            writeln!(s, "_atom_site_aniso_U_{ij}").unwrap()
        }
        for a in atoms {
            if let Some(t) = a.aniso {
                let errors = a.aniso_su.unwrap_or_default();
                writeln!(
                    s,
                    "{} {}",
                    quote(&a.key()),
                    [0, 1, 2, 3, 4, 5]
                        .map(|k| with_su(t[k], errors[k], 9, true))
                        .join(" ")
                )
                .unwrap()
            }
        }
    }
    if !m.measurements.is_empty() {
        s += &crate::measure::write_cif(m, &crate::measure::values(m))
    }
    s
}
