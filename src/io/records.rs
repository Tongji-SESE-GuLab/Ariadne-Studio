//! CIF metadata, publication loops and SHELX archives. Experimental metadata
//! can be carried across a change of model. Calculated items are regenerated.
use super::{
    cif::{self, Block},
    shelx,
};
use crate::crystal::*;
use anyhow::{Context, Result, ensure};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct CifTable {
    pub fields: Vec<String>,
    pub rows: Vec<Vec<String>>,
}
impl CifTable {
    pub fn validate(&self) -> Result<()> {
        ensure!(
            !self.fields.is_empty() && self.fields.iter().all(|k| portable(k)),
            "CIF 表格含无效字段"
        );
        ensure!(
            self.fields.iter().collect::<BTreeSet<_>>().len() == self.fields.len(),
            "CIF 表格有重复字段"
        );
        ensure!(
            self.rows.iter().all(|r| r.len() == self.fields.len()),
            "CIF 表格列数不匹配"
        );
        Ok(())
    }
}

pub fn portable(k: &str) -> bool {
    k.len() <= 120
        && k.bytes()
            .all(|c| c.is_ascii_alphanumeric() || b"_-/[]".contains(&c))
        && ([
            "chemical_name_",
            "chemical_compound_source",
            "diffrn_",
            "exptl_",
            "cell_measurement_",
            "audit_author_",
            "audit_contact_author_",
            "publ_",
            "computing_",
            "citation_",
            "journal_",
            "database_code_",
            "database_depnum_",
            "refine_special_details",
            "refine_ls_hydrogen_treatment",
            "refine_ls_abs_structure_details",
            "chemical_formula_moiety",
            "chemical_melting_point",
            "chemical_properties_physical",
            "chemical_optical_rotation",
            "chemical_absolute_configuration",
            "chemical_enantioexcess_",
            "chemical_identifier_",
            "geom_special_details",
            "geom_publication_",
            "chemical_conn_",
        ]
        .iter()
        .any(|p| k.starts_with(p))
            && ![
                "diffrn_refln_",
                "diffrn_reflns_",
                "diffrn_measured_fraction_",
                "diffrn_radiation_wavelength",
                "diffrn_radiation_probe",
                "exptl_crystal_density_diffrn",
                "exptl_crystal_f_000",
                "exptl_absorpt_coefficient_mu",
            ]
            .iter()
            .any(|p| k.starts_with(p)))
}

fn usable(text: &str) -> bool {
    !matches!(text.trim(), "" | "?" | ".")
}

/// Import whole loops, never splice rows by column number across documents.
pub fn merge(m: &mut Model, b: &Block, replace: bool) -> Result<Vec<String>> {
    let mut changed = vec![];
    let mut looped = BTreeSet::new();
    for keys in &b.loops {
        let fields = keys
            .iter()
            .filter(|k| portable(k))
            .cloned()
            .collect::<Vec<_>>();
        if fields.is_empty() {
            continue;
        }
        let n = b.col(&fields[0]).len();
        if n == 0 || !fields.iter().all(|k| b.col(k).len() == n) {
            continue;
        }
        looped.extend(fields.iter().cloned());
        let overlap = |t: &CifTable| t.fields.iter().any(|k| fields.contains(k));
        if !replace
            && (m.cif_tables.iter().any(overlap)
                || fields
                    .iter()
                    .any(|k| m.metadata.get(k).is_some_and(|x| usable(x))))
        {
            continue;
        }
        let rows = (0..n)
            .map(|i| fields.iter().map(|k| b.col(k)[i].clone()).collect())
            .collect();
        for k in &fields {
            m.metadata.remove(k);
        }
        m.cif_tables.retain(|t| !overlap(t));
        changed.extend(fields.iter().cloned());
        let t = CifTable { fields, rows };
        t.validate()?;
        m.cif_tables.push(t);
    }
    for (k, v) in &b.cols {
        if !portable(k) || looped.contains(k) || v.len() != 1 || !usable(&v[0]) {
            continue;
        }
        if m.cif_tables.iter().any(|t| t.fields.contains(k)) {
            continue;
        }
        if !replace && m.metadata.get(k).is_some_and(|s| usable(s)) {
            continue;
        }
        if m.metadata.get(k) != Some(&v[0]) {
            changed.push(k.clone())
        }
        m.metadata.insert(k.clone(), v[0].clone());
    }
    Ok(changed)
}

pub fn read_fields(m: &mut Model, b: &Block) -> Result<()> {
    merge(m, b, true)?;
    m.metadata.insert("studio.cif_block".into(), b.name.clone());
    if !b.duplicates.is_empty() {
        m.notes.push(format!(
            "重复的 CIF 字段按最后一项读取。{}",
            b.duplicates.join("，")
        ));
    }
    for k in ["hkl", "fab"] {
        if let Some(false) = matches_embedded(b, k) {
            m.notes.push(format!(
                "内嵌 {k} 与文件记录的 SHELX 检查数不符，请核对原始数据"
            ))
        }
    }
    Ok(())
}

pub fn write_fields(m: &Model, text: &mut String) {
    let mut seen = BTreeSet::new();
    for table in &m.cif_tables {
        if table.rows.is_empty()
            || table.validate().is_err()
            || table.fields.iter().any(|k| seen.contains(k))
        {
            continue;
        }
        text.push_str("\nloop_\n");
        for k in &table.fields {
            writeln!(text, "_{k}").unwrap();
            seen.insert(k.clone());
        }
        for row in &table.rows {
            for v in row {
                writeln!(text, "{}", cif::quote(v)).unwrap()
            }
        }
    }
    for (k, v) in &m.metadata {
        if portable(k) && !seen.contains(k) && usable(v) {
            writeln!(text, "_{k} {}", cif::quote(v)).unwrap();
            seen.insert(k.clone());
        }
    }
    let mut field = |key: &str, value: f64| {
        if value.is_finite() && !seen.contains(key) {
            writeln!(text, "_{key} {value:.5}").unwrap();
            seen.insert(key.to_string());
        }
    };
    for card in &m.cards {
        let tokens = card.split_whitespace().skip(1).collect::<Vec<_>>();
        match shelx::key(card).as_str() {
            "TEMP" => {
                if let Some(v) = tokens.first().and_then(|q| number(q).ok()) {
                    field("diffrn_ambient_temperature", v + 273.15)
                }
            }
            "SIZE" => {
                if let Ok(mut size) = values(&tokens)
                    && size.len() == 3
                {
                    size.sort_by(f64::total_cmp);
                    for (k, x) in ["min", "mid", "max"].iter().zip(size) {
                        field(&format!("exptl_crystal_size_{k}"), x)
                    }
                }
            }
            _ => (),
        }
    }
}
pub fn metadata_cif(m: &Model) -> String {
    let mut s = String::from("data_experiment\n");
    write_fields(m, &mut s);
    s
}

/// SHELXL's whitespace-independent five-digit record check, documented in
/// Olex2 xlib/xmacro.cpp. This is part of the embedded SHELX data format.
pub fn shelx_check(text: &str) -> u32 {
    let sum = text
        .bytes()
        .filter(|&x| x > b' ')
        .fold(0u32, |n, x| (n + u32::from(x)) % 714025);
    ((sum * 1366 + 150889) % 714025) % 100000
}
pub fn embed(s: &mut String, kind: &str, text: &str) -> Result<()> {
    ensure!(
        !text.lines().any(|l| l.starts_with(';')),
        "{kind} 的行首含有 CIF 文本分隔符"
    );
    let raw = text.trim_end_matches(['\r', '\n']);
    writeln!(s, "\n_shelx_{kind}_file\n;\n{raw}\n;")?;
    if raw.is_ascii() {
        writeln!(s, "_shelx_{kind}_checksum {}", shelx_check(raw))?
    }
    Ok(())
}
pub fn matches_embedded(block: &Block, kind: &str) -> Option<bool> {
    let text = block.val(&[&format!("shelx_{kind}_file")]);
    let v = block
        .val(&[&format!("shelx_{kind}_checksum")])
        .parse::<u32>()
        .ok()?;
    if !text.is_ascii() || text.is_empty() {
        return None;
    }
    Some(v == shelx_check(text))
}
pub fn instructions(block: &Block) -> &str {
    block.val(&[
        "shelx_res_file",
        "shelx_ins_file",
        "iucr_refine_instructions_details",
    ])
}
pub fn read_shelx(block: &Block) -> Result<Model> {
    let raw = instructions(block);
    ensure!(
        matches_embedded(block, "res") != Some(false),
        "内嵌 RES 的 SHELX 检查数与原记录不符"
    );
    shelx::read(raw)
}

/// Take the instruction order and native precision only if the public atom
/// table describes that same model. Keep the CIF's reported uncertainties.
pub fn restore(outer: &Model, b: &Block) -> Result<Model> {
    let mut inner = read_shelx(b)?;
    ensure!(
        inner
            .cell
            .params
            .iter()
            .zip(outer.cell.params)
            .all(|(a, b)| (a - b).abs() < 0.001_f64.max(b.abs() * 1e-5)),
        "晶胞参数不一致"
    );
    ensure!(
        inner.ops.len() == outer.ops.len()
            && inner
                .ops
                .iter()
                .all(|op| outer.ops.iter().any(|x| x.eq_mod(op))),
        "空间群操作不一致"
    );
    let lookup = outer
        .atoms
        .iter()
        .filter(|a| !a.is_q())
        .map(|a| (a.key().to_ascii_uppercase(), a))
        .collect::<BTreeMap<_, _>>();
    ensure!(
        lookup.len() == inner.atoms.iter().filter(|a| !a.is_q()).count(),
        "原子数不一致"
    );
    for a in inner.atoms.iter_mut().filter(|a| !a.is_q()) {
        let key = a.key().to_ascii_uppercase();
        let v = lookup
            .get(&key)
            .with_context(|| format!("CIF 中缺少 {key}"))?;
        ensure!(
            v.el == a.el
                && (outer.cell.a * (v.p - a.p)).norm() < 0.008
                && (v.occ - a.occ).abs() < 0.002,
            "{key} 的坐标、类型或占位不一致"
        );
        ensure!(
            a.aniso.is_some() == v.aniso.is_some()
                && (a.u_cart(&inner.cell) - v.u_cart(&outer.cell)).norm() < 0.004,
            "{key} 的热参数不一致"
        );
        a.sigma = v.sigma;
        a.u_su = v.u_su;
        a.aniso_su = v.aniso_su;
        a.occ_su = v.occ_su;
        a.assembly = v.assembly.clone();
        a.charge = v.charge;
    }
    inner.metadata.extend(outer.metadata.clone());
    inner.cif_tables = outer.cif_tables.clone();
    inner.notes.extend(outer.notes.clone());
    inner
        .notes
        .push("已按 CIF 原子表核对并恢复内嵌 SHELX 指令、自由变量和位点顺序".into());
    let mut metrics = outer.metrics.clone();
    metrics.supplement(&inner.metrics);
    inner.metrics = metrics;
    if b.num("cell_formula_units_z").is_some() {
        inner.z = outer.z
    }
    if b.num("diffrn_radiation_wavelength").is_some() {
        inner.wavelength = outer.wavelength
    }
    inner.validate()?;
    Ok(inner)
}

pub fn embedded(b: &Block) -> Vec<(&'static str, &str)> {
    [
        ("res", instructions(b)),
        (
            "hkl",
            b.val(&["shelx_hkl_file", "iucr_refine_reflections_details"]),
        ),
        ("fab", b.val(&["shelx_fab_file"])),
        ("fcf", b.val(&["shelx_fcf_file", "iucr_refine_fcf_details"])),
    ]
    .into_iter()
    .filter(|(_, s)| !s.is_empty())
    .collect()
}
pub fn inspect(b: &Block) -> Value {
    json!({"name":b.name,"atoms":b.site_count(),"cell":b.cell().is_ok(),"loops":b.loops.len(),
        "tables":b.loops.iter().filter(|keys|keys.iter().all(|k|portable(k))).collect::<Vec<_>>(),
        "duplicates":b.duplicates,"attachments":embedded(b).iter().map(|(k,v)|json!({"kind":k,"bytes":v.len(),"matches":matches_embedded(b,k)})).collect::<Vec<_>>()})
}
