//! Tables have a single data source for printable HTML, editable Word and CSV.
use crate::{
    crystal::*,
    edit::{Session, analyze},
    geometry,
    io::{self, cif},
    project::{self, Bundle},
    scattering,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::fmt::Write;

fn escaped(s: &str) -> String {
    s.chars()
        .filter(|c| *c >= ' ' || matches!(c, '\t' | '\n' | '\r'))
        .collect::<String>()
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
        .replace('"', "&quot;")
        .replace('\'', "&apos;")
}
fn txt(v: &Value) -> String {
    match v {
        Value::String(t) => t.to_owned(),
        Value::Null => "—".into(),
        _ => v.to_string(),
    }
}
fn fixed(v: &Value, n: usize) -> String {
    v.as_f64()
        .map(|x| format!("{x:.n$}"))
        .unwrap_or_else(|| "—".into())
}
fn formatted(r: &Value, k: &str, precision: usize) -> String {
    if let Some(x) = r[k].as_f64() {
        cif::with_su(x, r["su"].as_f64().unwrap_or_default(), precision, false)
    } else {
        "—".into()
    }
}
fn img(v: &Value) -> String {
    v["code"].as_str().unwrap_or_default().into()
}
fn atom(v: &Value, p: &Value) -> String {
    let name = txt(v);
    if p["operation"] == "x,y,z" && p["translation"] == json!([0, 0, 0]) {
        name
    } else {
        format!("{name} [{}]", img(p))
    }
}
fn field(s: &str) -> String {
    let s = if s.trim_start().starts_with(['+', '=', '@', '-']) && s.parse::<f64>().is_err() {
        format!("'{s}")
    } else {
        s.into()
    };
    format!("\"{}\"", s.replace('"', "\"\""))
}
fn line(row: &[String]) -> String {
    row.iter().map(|x| field(x)).collect::<Vec<_>>().join(",") + "\r\n"
}
#[derive(serde::Serialize)]
pub struct Table {
    pub name: String,
    pub columns: Vec<String>,
    pub rows: Vec<Vec<String>>,
}
impl Table {
    fn new(name: &str, cols: &str) -> Self {
        Self {
            name: name.to_owned(),
            columns: cols.split('|').map(str::to_owned).collect(),
            rows: vec![],
        }
    }
    fn pair(&mut self, key: &str, val: impl ToString) {
        self.rows.push(vec![key.into(), val.to_string()]);
    }
    fn csv(&self) -> String {
        let mut s = String::from("\u{feff}");
        s += &line(&self.columns);
        for row in &self.rows {
            s += &line(row)
        }
        s
    }
}
fn geometric(m: &Model) -> Result<Value> {
    analyze::bang(m, &(0..m.atoms.len()).collect::<Vec<_>>())
}
pub fn tables(s: &Session) -> Result<Vec<Table>> {
    let m = &s.state.model;
    let c = analyze::composition(m);
    let mut t = Table::new("Crystal data", "Property|Value");
    t.pair("Chemical formula", m.formula());
    t.pair("Formula mass (g mol⁻¹)", fixed(&c["mass"], 3));
    t.pair(
        "Crystal system",
        match_group(&m.ops).map_or("—", |g| &g.system),
    );
    t.pair("Space group", &m.group);
    t.pair("Radiation", m.probe().cif());
    t.pair("Wavelength (Å)", m.wavelength);
    if let Some(v) = m
        .metadata
        .get("diffrn_ambient_temperature")
        .or(m.metadata.get("cell_measurement_temperature"))
    {
        t.pair("Temperature (K)", v)
    }
    for ((label, x), su) in ["a (Å)", "b (Å)", "c (Å)", "α (°)", "β (°)", "γ (°)"]
        .iter()
        .zip(m.cell.params)
        .zip(m.cell_su())
    {
        t.pair(label, cif::with_su(x, su, 5, false))
    }
    let propagate = crate::uncertainty::GeometrySu::new(m);
    t.pair(
        "Volume (Å³)",
        cif::with_su(m.cell.volume, propagate.volume().unwrap_or(0.), 3, false),
    );
    t.pair("Z", m.z);
    t.pair("Calculated density (g cm⁻³)", format!("{:.4}", m.density()));
    t.pair(
        match m.probe() {
            crate::radiation::Probe::Neutron => "F(000) (fm)",
            crate::radiation::Probe::Electron => "F(000) (Å)",
            _ => "F(000), neutral atoms",
        },
        fixed(&c["F000"], 2),
    );
    if let Some(mu) = c["mu_mm"].as_f64() {
        t.pair("Linear attenuation μ (mm⁻¹)", format!("{mu:.4}"))
    }
    let mut all = vec![t];
    if let Ok(d) = s.state.data() {
        let mut t = Table::new("Diffraction data", "Property|Value");
        t.pair("Data file", &d.name);
        t.pair("HKLF", d.format);
        if let Ok(s) = d.stats(m, crate::quality::friedel(m)) {
            for (k, label, n) in [
                ("all", "Input rows", 0),
                ("used", "Rows used", 0),
                ("observed", "I > 2σ(I)", 0),
                ("unique", "Unique reflections", 0),
                ("r_int", "Rint", 5),
                ("r_sigma", "Rσ", 5),
                ("r_meas", "Rmeas", 5),
                ("r_pim", "Rpim", 5),
                ("cc_half", "CC½", 6),
                ("merged_i_sigma", "Merged mean I / σ(I)", 3),
                ("mean_i_sigma", "Mean I / σ(I)", 3),
                ("redundancy", "Multiplicity", 3),
                ("d_min", "Minimum d (Å)", 4),
                ("d_max", "Maximum d (Å)", 4),
                ("laue_completeness", "Completeness, Laue group", 5),
                ("point_completeness", "Completeness, point group", 5),
                ("friedel_coverage", "Friedel pair coverage", 5),
                ("overlap_groups", "Observation groups", 0),
            ] {
                if !s[k].is_null() {
                    t.pair(label, fixed(&s[k], n))
                }
            }
            for (i, k) in ["h", "k", "l"].iter().enumerate() {
                t.pair(k, format!("{} … {}", s["limits"][i][0], s["limits"][i][1]))
            }
        } else {
            t.pair("Input rows", d.rows.len())
        }
        all.push(t)
    }
    let mut t = Table::new("Refinement results", "Indicator|Reported value");
    let x = &m.metrics;
    for (k, v) in [
        ("R1 (gt)", x.r1),
        ("R1 (all)", x.r1_all),
        ("wR2", x.wr2),
        ("wR2 (gt)", x.wr2_gt),
        ("Goodness of fit", x.gof),
        ("Intensity residual RMS / σ(I)", x.sigma_rmse),
        ("R1 (free)", x.r1_free),
        ("wR2 (free)", x.wr2_free),
        ("Restrained goodness of fit", x.gof_restrained),
        ("Max. shift / s.u.", x.shift),
        ("Mean shift / s.u.", x.mean_shift),
    ] {
        if let Some(q) = v {
            t.pair(k, format!("{q:.5}"))
        }
    }
    for (name, value) in [
        ("Rint", x.r_int),
        ("Rσ", x.r_sigma),
        ("Completeness", x.completeness),
        ("Diffraction χ²", x.chi_squared),
    ] {
        if let Some(v) = value {
            t.pair(name, format!("{v:.5}"))
        }
    }
    for (name, value) in [
        ("Max peak, Δρ max", x.residual[1]),
        ("Min hole, Δρ min", x.residual[0]),
        ("Δρ RMS", x.residual_rms),
    ] {
        if let Some(v) = value {
            t.pair(
                &format!("{name} ({})", m.probe().units()),
                format!("{v:.5}"),
            )
        }
    }
    if let Some(k) = &x.shift_parameter {
        t.pair("Largest shift / s.u. parameter", k)
    }
    if let Some(k) = &x.threshold {
        t.pair("Observation threshold", k.replace("\\s", "σ"))
    }
    if let Some(n) = x.rank {
        t.pair("Jacobian rank", n)
    }
    if let Some(n) = x.dof {
        t.pair("Degrees of freedom", n)
    }
    if let Some(n) = x.n_free {
        t.pair("Free reflections", n)
    }
    if let (Some(k), Some(x)) = (&x.correlated_parameters, x.max_correlation) {
        t.pair("Strongest parameter correlation", format!("{k} ({x:.5})"))
    }
    if let Some(n) = x.reflections {
        t.pair("Reflections", n)
    }
    if let Some(n) = x.observed {
        t.pair("Observed reflections", n)
    }
    if let Some(n) = x.restraints {
        t.pair("Restraints", n)
    }
    if let Some(n) = x.parameters {
        t.pair("Parameters", n)
    }
    if let (Some(n), Some(p)) = (x.reflections, x.parameters)
        && p > 0
    {
        t.pair("Data / parameters", format!("{:.3}", n as f64 / p as f64))
    }
    if let Some(n) = x.npd {
        t.pair("Non-positive definite ADPs", n)
    }
    for (name, source) in [
        ("Refinement source", &x.result_source),
        ("Merging source", &x.data_source),
        ("Residual source", &x.residual_source),
    ] {
        if let Some(v) = source {
            t.pair(name, v)
        }
    }
    for (i, k) in [(1, "Peak"), (0, "Hole")] {
        if let Some(loc) = &x.residual_sites[i] {
            t.pair(
                &format!("{k} (x, y, z)"),
                format!("{:.5}, {:.5}, {:.5}", loc.frac.x, loc.frac.y, loc.frac.z),
            );
            t.pair(
                &format!("{k}, nearest atom"),
                format!("{} ({:.3} Å)", loc.near, loc.distance),
            );
        }
    }
    if let Some(flack) = &x.flack {
        t.pair("Flack x", flack)
    }
    if let Some(r) = &x.fit_parameters {
        for (label, s) in [
            ("Weighting instruction", &r.weighting),
            ("Weighting details", &r.weighting_details),
            ("Suggested weighting instruction", &r.suggested),
            ("Twin law", &r.twin),
            ("Extinction method", &r.extinction_method),
            ("Absolute structure", &r.absolute_details),
            ("Covariance scaling", &r.covariance_scaling),
        ] {
            if let Some(text) = s {
                t.pair(label, text)
            }
        }
        if let Some(n) = r.quotients {
            t.pair("Parsons quotients", n)
        }
        if let Some(v) = r.jacobian_condition {
            t.pair("Jacobian condition number", format!("{v:.5}"))
        }
        if let Some(v) = r.scaled_jacobian_condition {
            t.pair("Scaled Jacobian condition number", format!("{v:.5}"))
        }
        if let Some(v) = r.final_weight_relative_change {
            t.pair("Final relative weight change", format!("{v:.6e}"))
        }
    }
    if let Some(engine) = m.metadata.get("computing_structure_refinement") {
        t.pair("Program", engine)
    }
    if m.xyz_cov.is_some() {
        t.pair(
            "Geometry uncertainties",
            "Coordinate covariance and independent cell parameters",
        )
    } else if m.atoms.iter().any(|a| a.sigma.is_some()) {
        t.pair(
            "Geometry uncertainties",
            "Independent coordinate s.u. and independent cell parameters",
        )
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    if let Some(r) = &x.fit_parameters {
        let mut t = Table::new(
            "Global refinement parameters",
            "Parameter|Value|Standard uncertainty|Status|Source",
        );
        for item in &r.terms {
            let label = match item.name.as_str() {
                "k" => "Intensity scale k",
                "OSF" => "Amplitude scale OSF",
                "DOMAIN1" => "Reference domain fraction",
                "EXTI" => "Extinction coefficient",
                "SWAT.U" => "SWAT U (Å²)",
                "Parsons" => "Parsons x",
                "Flack" => "Flack x",
                "FlackClassical" => "Flack x (classical)",
                q => q,
            };
            let source = item.line.map_or_else(
                || item.source.clone(),
                |i| format!("{}, line {i}", item.source),
            );
            t.rows.push(vec![
                label.into(),
                format!("{:.9}", item.value),
                item.su.map_or_else(|| "—".into(), |x| format!("{x:.7e}")),
                item.state.clone(),
                source,
            ]);
        }
        if !t.rows.is_empty() {
            all.push(t)
        }
        let mut t = Table::new(
            "Parameter correlations",
            "First parameter|Second parameter|Correlation",
        );
        for (a, b, rho) in &r.correlations {
            t.rows.push(vec![a.clone(), b.clone(), format!("{rho:.6}")])
        }
        if !t.rows.is_empty() {
            all.push(t)
        }
    }
    if let Some(record) = &s.state.mask {
        let mut t = Table::new("Solvent mask", "Property|Value");
        t.pair("Source", record.source.name());
        t.pair(
            "ABIN in current model",
            if crate::solvent::active(m) {
                "Yes"
            } else {
                "No"
            },
        );
        t.pair("Volume per unit cell (Å³)", format!("{:.4}", record.volume));
        t.pair(
            "Electrons per unit cell",
            format!("{:.4}", record.electrons),
        );
        if !record.details.is_empty() {
            t.pair("Method", record.details.replace('\n', " "))
        }
        all.push(t);
        let mut t = Table::new(
            "Solvent regions",
            "Region|Fractional centre|Volume (Å³)|Electrons|Assigned content",
        );
        for r in &record.components {
            t.rows.push(vec![
                r.region.to_string(),
                r.centroid
                    .map_or_else(|| "—".into(), |v| v.map(|x| format!("{x:.4}")).join(", ")),
                format!("{:.4}", r.volume),
                format!("{:.4}", r.electrons),
                r.content.clone().unwrap_or_else(|| "—".into()),
            ]);
        }
        all.push(t);
    }
    let mut t = Table::new(
        "Fractional coordinates",
        "Site|Type|x|y|z|Ueq (Å²)|Occ.|Part",
    );
    let mut u = Table::new(
        "Anisotropic displacement parameters (Å²)",
        "Site|U11|U22|U33|U12|U13|U23",
    );
    for a in m.atoms.iter().filter(|a| !a.is_q()) {
        let mut row = vec![a.key(), a.el.clone()];
        let su = a.sigma.unwrap_or_default();
        row.extend(
            a.p.iter()
                .enumerate()
                .map(|(i, &v)| cif::with_su(v, su[i], 6, false)),
        );
        row.extend([
            cif::with_su(a.u, a.u_su.unwrap_or(0.), 5, false),
            cif::with_su(a.occ, a.occ_su.unwrap_or(0.), 4, false),
            a.part.to_string(),
        ]);
        t.rows.push(row);
        if let Some(arr) = a.aniso {
            let mut v = vec![a.key()];
            let esd = a.aniso_su.unwrap_or_default();
            v.extend(
                arr.into_iter()
                    .enumerate()
                    .map(|(i, x)| cif::with_su(x, esd[i], 5, false)),
            );
            u.rows.push(v)
        }
    }
    all.push(t);
    if !u.rows.is_empty() {
        all.push(u)
    }
    let mut t = Table::new("Symmetry operations", "ID|Operation");
    for (k, o) in m.ops.iter().enumerate() {
        t.pair(&(k + 1).to_string(), o.xyz())
    }
    t.pair(
        "Image code",
        "i_abc denotes operation i followed by (a−5, b−5, c−5).",
    );
    all.push(t);
    let g = geometric(m)?;
    let mut t = Table::new("Bond distances", "A|B|Distance (Å)");
    for r in g["bonds"].as_array().unwrap() {
        t.rows.push(vec![
            txt(&r["a"]),
            atom(&r["b"], &r["image"]),
            formatted(r, "length", 4),
        ])
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    let mut t = Table::new("Bond angles", "A|B|C|Angle (°)");
    for r in g["angles"].as_array().unwrap() {
        t.rows.push(vec![
            atom(&r["a"], &r["image_a"]),
            txt(&r["b"]),
            atom(&r["c"], &r["image_c"]),
            formatted(r, "angle", 2),
        ])
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    let mut t = Table::new(
        "Hydrogen-bond contacts (D···A ≤ 3.6 Å, angle ≥ 120°)",
        "D|H|A|D–H (Å)|H···A (Å)|D···A (Å)|Angle (°)",
    );
    for r in geometry::h_bonds(m, 3.6, 120.) {
        t.rows.push(vec![
            atom(&r["D"], &r["donor"]),
            txt(&r["H"]),
            atom(&r["A"], &r["acceptor"]),
            fixed(&r["D_H"], 3),
            fixed(&r["H_A"], 3),
            fixed(&r["D_A"], 3),
            fixed(&r["angle"], 1),
        ])
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    let mut t = Table::new(
        "Recorded geometry",
        "ID|Quantity|Objects|Value|Unit|Uncertainty source",
    );
    for r in crate::measure::values(m)
        .into_iter()
        .filter(|v| v["publish"] == true)
    {
        let source = match r["uncertainty"].as_str() {
            Some("coordinate_covariance") => "Coordinate covariance",
            Some("marginal_su") => "Individual uncertainties",
            Some("cell_su_only") => "Cell parameters only",
            _ => "—",
        };
        t.rows.push(vec![
            txt(&r["name"]),
            txt(&r["kind"]),
            txt(&r["sites"]),
            r["error"]
                .as_str()
                .map_or_else(|| txt(&r["formatted"]), str::to_owned),
            txt(&r["unit"]),
            source.into(),
        ])
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    let mut t = Table::new("Model checks", "Level|Code|Sites|Observation");
    for r in analyze::validation(m)? {
        t.rows.push(
            ["level", "code", "atoms", "message"]
                .map(|k| txt(&r[k]))
                .to_vec(),
        )
    }
    if !t.rows.is_empty() {
        all.push(t)
    }
    Ok(all)
}
fn html(s: &Session, t: &[Table]) -> String {
    let title = escaped(&s.name);
    let mut out = format!(
        r#"<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>{title}</title>
<style>body{{font:15px/1.6 system-ui,sans-serif;color:#263639;max-width:1040px;margin:auto;padding:5%}}h1{{font-size:34px;letter-spacing:-.02em;margin:8px 0}}h2{{font-size:19px;margin-top:36px;break-after:avoid}}header{{color:#3d666b;font-weight:700;letter-spacing:.12em}}section{{overflow:auto}}table{{width:100%;border-collapse:collapse;white-space:nowrap;font-variant-numeric:tabular-nums}}td,th{{padding:6px 10px;border-bottom:1px solid #d6dfe6;text-align:right}}tr{{break-inside:avoid}}td:first-child,th:first-child{{text-align:left}}td:last-child{{white-space:normal}}th{{background:#f0f3f3;border-top:2px solid #3d666b}}@media print{{body{{font-size:9pt;padding:0}}section{{overflow:visible}}td,th{{padding:3pt}}}}</style><header>ARIADNE STUDIO · SINGLE-CRYSTAL DIFFRACTION</header><h1>{title}</h1><div>Revision {} · {}</div>"#,
        s.revision,
        escaped(&s.state.model.formula())
    );
    for (i, table) in t.iter().enumerate() {
        write!(
            out,
            "<section><h2>Table {}. {}</h2><table><thead><tr>",
            i + 1,
            escaped(&table.name)
        )
        .unwrap();
        for c in &table.columns {
            write!(out, "<th>{}</th>", escaped(c)).unwrap()
        }
        out += "</tr></thead><tbody>";
        for r in &table.rows {
            out += "<tr>";
            for c in r {
                write!(out, "<td>{}</td>", escaped(c)).unwrap()
            }
            out += "</tr>"
        }
        out += "</tbody></table></section>";
    }
    out + "</html>"
}
fn docx(s: &Session, t: &[Table]) -> Result<Vec<u8>> {
    let mut zip = Bundle::default();
    zip.add("[Content_Types].xml",r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/word/document.xml" ContentType="application/vnd.openxmlformats-officedocument.wordprocessingml.document.main+xml"/></Types>"#)?;
    zip.add("_rels/.rels",r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="r1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="word/document.xml"/></Relationships>"#)?;
    let mut x = String::from(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main"><w:body>"#,
    );
    fn paragraph(text: &str, sz: u32, heading: bool) -> String {
        let k = if heading { "<w:keepNext/>" } else { "" };
        let b = if heading { "<w:b/>" } else { "" };
        let before = if sz >= 24 { 240 } else { 20 };
        let c = if heading { "3D666B" } else { "263639" };
        format!(
            r#"<w:p><w:pPr>{k}<w:spacing w:before="{before}" w:after="55"/></w:pPr><w:r><w:rPr><w:rFonts w:ascii="Arial" w:hAnsi="Arial" w:eastAsia="Microsoft YaHei"/>{b}<w:color w:val="{c}"/><w:sz w:val="{sz}"/></w:rPr><w:t>{}</w:t></w:r></w:p>"#,
            escaped(text)
        )
    }
    x += &paragraph(&s.name, 34, true);
    x += &paragraph(
        &format!(
            "Ariadne Studio  ·  {}  ·  revision {}",
            s.state.model.formula(),
            s.revision
        ),
        19,
        false,
    );
    for (i, tab) in t.iter().enumerate() {
        x += &paragraph(&format!("Table {}. {}", i + 1, tab.name), 24, true);
        x += r#"<w:tbl><w:tblPr><w:tblW w:w="10000" w:type="dxa"/><w:tblBorders><w:top w:val="single" w:sz="10" w:color="3D666B"/><w:bottom w:val="single" w:sz="8" w:color="4B6465"/><w:insideH w:val="single" w:sz="4" w:color="D5DDDD"/></w:tblBorders></w:tblPr><w:tblGrid>"#;
        let w = 10000 / tab.columns.len();
        for _ in &tab.columns {
            write!(x, r#"<w:gridCol w:w="{w}"/>"#)?
        }
        x += "</w:tblGrid>";
        for (k, row) in std::iter::once(&tab.columns).chain(&tab.rows).enumerate() {
            x += "<w:tr><w:trPr><w:cantSplit/>";
            if k == 0 {
                x += "<w:tblHeader/>"
            }
            x += "</w:trPr>";
            for col in row {
                write!(x, r#"<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/>"#)?;
                if k == 0 {
                    x += r#"<w:shd w:fill="F0F3F3"/>"#
                }
                x += "</w:tcPr>";
                x += &paragraph(col, 17, k == 0);
                x += "</w:tc>"
            }
            x += "</w:tr>";
        }
        x += "</w:tbl>";
    }
    x += r#"<w:sectPr><w:pgSz w:w="11906" w:h="16838"/><w:pgMar w:top="1080" w:bottom="1080" w:left="940" w:right="940" w:header="480" w:footer="480" w:gutter="0"/></w:sectPr></w:body></w:document>"#;
    zip.add("word/document.xml", x)?;
    zip.bytes()
}
pub(crate) fn composition_cif(m: &Model) -> Result<String> {
    let mut text = cif::write_sites(m);
    let c = analyze::composition(m);
    writeln!(
        text,
        "_chemical_formula_weight {}\n_exptl_crystal_density_diffrn {:.6}\n_exptl_crystal_F_000 {}",
        c["mass"],
        m.density(),
        c["F000"]
    )?;
    Ok(text)
}
pub fn full_cif(s: &Session, embed: bool) -> Result<String> {
    let m = &s.state.model;
    let mut text = composition_cif(m)?;
    let g = geometric(m)?;
    let q = |v: &Value| cif::quote(&txt(v));
    if let Some(rows) = g["bonds"].as_array().filter(|r| !r.is_empty()) {
        text += "\nloop_\n_geom_bond_atom_site_label_1\n_geom_bond_atom_site_label_2\n_geom_bond_distance\n_geom_bond_site_symmetry_2\n";
        if !m.bond_orders.is_empty() {
            text += "_ccdc_geom_bond_type\n"
        }
        let index = m
            .atoms
            .iter()
            .enumerate()
            .map(|(i, a)| (a.key(), i))
            .collect::<std::collections::BTreeMap<_, _>>();
        for r in rows {
            let image = img(&r["image"]);
            write!(
                text,
                "{} {} {} {}",
                q(&r["a"]),
                q(&r["b"]),
                formatted(r, "length", 5),
                image
            )?;
            if !m.bond_orders.is_empty() {
                let order = index
                    .get(&txt(&r["a"]))
                    .zip(index.get(&txt(&r["b"])))
                    .filter(|_| matches!(image.as_str(), "." | "1_555"))
                    .and_then(|(&i, &j)| m.order(i, j));
                write!(text, " {}", cif::order_code(order))?
            }
            text.push('\n')
        }
    }
    if let Some(rows) = g["angles"].as_array().filter(|r| !r.is_empty()) {
        text += "\nloop_\n_geom_angle_atom_site_label_1\n_geom_angle_atom_site_label_2\n_geom_angle_atom_site_label_3\n_geom_angle\n_geom_angle_site_symmetry_1\n_geom_angle_site_symmetry_3\n";
        for r in rows {
            writeln!(
                text,
                "{} {} {} {} {} {}",
                q(&r["a"]),
                q(&r["b"]),
                q(&r["c"]),
                formatted(r, "angle", 3),
                img(&r["image_a"]),
                img(&r["image_c"])
            )?
        }
    }
    crate::publication::contacts(m, &mut text)?;
    crate::publication::diffraction(s, &mut text)?;
    if let Some(record) = &s.state.mask {
        record.write(m, &mut text)?
    }
    if embed {
        io::records::embed(&mut text, "res", &io::write(m, "res")?)?;
        if let Some(d) = &s.state.data {
            io::records::embed(&mut text, "hkl", &d.archive_hkl()?)?
        }
        if let Some(f) = &s.state.fab {
            io::records::embed(&mut text, "fab", f)?
        }
    }
    Ok(text)
}
pub fn export(s: &Session, kind: &str) -> Result<Vec<u8>> {
    let m = &s.state.model;
    let text = match kind {
        "project" | "ariadne" | "arx" => return project::serialize(s),
        "report" | "html" => html(s, &tables(s)?),
        "docx" | "cif2doc" => return docx(s, &tables(s)?),
        "tables" | "table" | "cif2tab" => {
            let mut a = Bundle::default();
            for (i, t) in tables(s)?.iter().enumerate() {
                a.add(
                    &format!(
                        "{:02}-{}.csv",
                        i + 1,
                        t.name.split('(').next().unwrap().trim().replace(' ', "-")
                    ),
                    t.csv(),
                )?
            }
            if let Some(r) = &m.metrics.fit_parameters
                && !r.shifts.is_empty()
            {
                let mut t = Table::new(
                    "Independent parameters",
                    "Parameter|Final step|Standard uncertainty|Shift / su",
                );
                for x in &r.shifts {
                    t.rows.push(vec![
                        x.name.clone(),
                        x.delta.to_string(),
                        x.su.to_string(),
                        x.shift_su.to_string(),
                    ])
                }
                a.add("Independent-parameters.csv", t.csv())?
            }
            return a.bytes();
        }
        "validation" => serde_json::to_string_pretty(&analyze::validation(m)?)?,
        "deposit" => return crate::publication::deposit(s),
        "metacif" => io::records::metadata_cif(m),
        "publication" => serde_json::to_string_pretty(&crate::publication::summary(s)?)?,
        "cifextract" => return crate::publication::extracted(s, None, None),
        "full-cif" | "cifcreate" => full_cif(s, true)?,
        "geometry-cif" => full_cif(s, false)?,
        "har-cif" => crate::engine::har::input_cif(m),
        "cluster-xyz" => crate::engine::har::cluster(m, &s.state.selection, 12.)?,
        "tsc" => m.tsc.as_ref().context("请载入散射表")?.text(),
        "tscb" => return Ok(m.tsc.as_ref().context("请载入散射表")?.binary()),
        "mtz" => return io::mtz::write(m, s.state.data()?),
        "unmerged-mtz" => return io::mtz::unmerged(m, s.state.data()?),
        "hkl" | "hklcreate" => s.state.data()?.archive_hkl()?,
        "reflections" => s.state.data()?.csv(),
        "fcf" | "fcfcreate" => scattering::fcf(
            m,
            &scattering::evaluate(
                m,
                s.state.data()?,
                true,
                s.state.fab.as_deref().map(String::as_str),
            )?,
        ),
        "fab" => s.state.fab.as_deref().context("尚未计算溶剂掩膜")?.clone(),
        "map" | "mrc" | "ccp4" => return Ok(s.grid.as_deref().context("尚未生成网格")?.ccp4(m)),
        "grid" => {
            return Ok(s
                .grid
                .as_deref()
                .context("尚未生成网格")?
                .values
                .iter()
                .flat_map(|v| v.to_le_bytes())
                .collect());
        }
        "visible-xyz" => {
            let mut out = String::new();
            let v = &s.state.view;
            let scene = geometry::scene(m, &v.packing)?;
            let visible = scene
                .atoms
                .iter()
                .filter(|q| {
                    let a = &m.atoms[q.site];
                    !v.hidden.contains(&q.site)
                        && !a.is_q()
                        && (v.hydrogen || !a.is_h())
                        && (v.parts.is_empty() || v.parts.contains(&a.part))
                })
                .collect::<Vec<_>>();
            writeln!(
                out,
                "{}\n{}",
                visible.len(),
                m.title.replace(['\r', '\n'], " ")
            )?;
            for a in visible {
                writeln!(
                    out,
                    "{} {:.8} {:.8} {:.8}",
                    m.atoms[a.site].el, a.pos.x, a.pos.y, a.pos.z
                )?
            }
            out
        }
        "session" => serde_json::to_string_pretty(&s.describe()?)?,
        "history" => serde_json::to_string_pretty(&s.history)?,
        "ata" => serde_json::to_string_pretty(&s.state.library)?,
        "macros" => serde_json::to_string_pretty(
            &json!({"macros":s.state.macros,"aliases":s.state.aliases,"variables":s.state.variables}),
        )?,
        "bundle" => {
            let mut a = Bundle::default();
            a.add("model.cif", full_cif(s, false)?)?;
            a.add("report.html", export(s, "html")?)?;
            a.add("tables.docx", export(s, "docx")?)?;
            a.add("coordinates.csv", io::write(m, "csv")?)?;
            if let Ok(res) = io::write(m, "res") {
                a.add("model.res", res)?
            }
            if s.state.data.is_some() {
                a.add("model.hkl", s.state.data()?.archive_hkl()?)?
            }
            if let Ok(f) = export(s, "fcf") {
                a.add("model.fcf", f)?
            }
            if let Some(g) = &s.grid {
                a.add("model.ccp4", g.ccp4(m))?
            }
            if let Some(f) = &s.state.fab {
                a.add("model.fab", f.as_bytes())?
            }
            if let Some(t) = &m.tsc {
                a.add("model.tscb", t.binary())?
            }
            a.add("history.json", export(s, "history")?)?;
            return a.bytes();
        }
        "crs" | "p4p" | "cif" | "mcif" | "mmcif" | "ins" | "res" | "xyz" | "csv" | "pdb"
        | "mol" | "mol2" | "sdf" | "json" => io::write(m, kind)?,
        _ => bail!("未知的导出格式 {kind}"),
    };
    ensure!(!text.is_empty(), "导出内容为空");
    Ok(text.into_bytes())
}
