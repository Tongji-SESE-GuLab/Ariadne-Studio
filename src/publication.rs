//! Publication workflows use the active model and revision. Extraction, in
//! contrast, must use the original CIF block even after editing that model.
use crate::{
    crystal::*,
    edit::{Answer, Session, analyze, suffix},
    geometry,
    io::{
        self,
        cif::{self, Block},
        records,
    },
    project::Bundle,
    report,
};
use anyhow::{Context, Result, bail, ensure};
use serde_json::{Value, json};
use std::{collections::BTreeSet, fmt::Write};

pub fn inputs(s: &Session) -> impl Iterator<Item = &str> {
    s.originals
        .keys()
        .filter(|n| {
            matches!(
                suffix(n).as_str(),
                "cif" | "mmcif" | "mcif" | "metacif" | "cif_od"
            )
        })
        .map(|n| n.as_str())
}
pub fn active<'a>(s: &'a Session) -> Option<&'a str> {
    inputs(s)
        .find(|&name| name == s.name)
        .or_else(|| inputs(s).next())
}
fn source(s: &Session, file: Option<&str>, block: Option<&str>) -> Result<Block> {
    let name = file
        .or_else(|| active(s))
        .context("请先打开或附加 CIF 文件")?;
    let bytes = s
        .originals
        .get(name)
        .with_context(|| format!("请先将 {name} 添加为项目附件"))?;
    let mut blocks = cif::blocks(&String::from_utf8_lossy(bytes))?;
    let expected = block
        .or_else(|| {
            s.state
                .model
                .metadata
                .get("studio.cif_block")
                .map(String::as_str)
        })
        .unwrap_or(&s.state.model.title);
    let index = blocks
        .iter()
        .position(|b| b.name.eq_ignore_ascii_case(expected))
        .or_else(|| (blocks.len() == 1 && block.is_none()).then_some(0))
        .with_context(|| {
            format!(
                "用 -dn= 指定数据块。可选 {}",
                blocks
                    .iter()
                    .map(|b| b.name.clone())
                    .collect::<Vec<_>>()
                    .join("，")
            )
        })?;
    Ok(blocks.swap_remove(index))
}
pub fn merge(s: &mut Session, t: &[&str]) -> Result<Answer> {
    let mut filter = vec![];
    let mut names = vec![];
    let mut dn = None;
    let mut replace = false;
    for &x in t {
        if let Some(k) = x.strip_prefix("-dn=") {
            dn = Some(k)
        } else if let Some(fields) = x.strip_prefix("-fields=") {
            filter.extend(
                fields
                    .split(',')
                    .map(|k| k.trim_start_matches('_').to_ascii_lowercase()),
            )
        } else if matches!(x, "-f" | "-u") {
            replace = true
        } else if x.starts_with('-') {
            bail!("cifmerge [文件] [-f] [-dn=块名] [-fields=字段,字段]")
        } else {
            names.push(x)
        }
    }
    if names.is_empty() {
        names = inputs(s).collect();
    }
    ensure!(!names.is_empty(), "请先添加包含实验信息的 CIF 附件");
    let docs = names
        .iter()
        .map(|n| Ok((n.to_string(), source(s, Some(n), dn)?)))
        .collect::<Result<Vec<_>>>()?;
    let mut log = vec![];
    let mut count = 0;
    for (name, mut b) in docs {
        if let Ok(c) = b.cell()
            && c.params
                .iter()
                .zip(s.state.model.cell.params)
                .any(|(x, y)| (x - y).abs() > 0.005 * x.abs())
        {
            ensure!(
                !filter.is_empty(),
                "{name} 与当前晶胞相差超过 0.5%，请用 -fields= 指定要合入的实验字段"
            );
        }
        if !filter.is_empty() {
            for q in &filter {
                ensure!(
                    records::portable(q.trim_end_matches('*')),
                    "_{q} 需根据当前模型和衍射数据生成"
                );
            }
            let mut keys = b
                .cols
                .keys()
                .filter(|k| {
                    filter
                        .iter()
                        .any(|p| p.strip_suffix('*').map_or(*k == p, |p| k.starts_with(p)))
                })
                .cloned()
                .collect::<BTreeSet<_>>();
            // A request for a single author column also retains its associated address.
            for row in &b.loops {
                if row.iter().any(|k| keys.contains(k)) {
                    keys.extend(row.iter().cloned())
                }
            }
            b.cols.retain(|k, _| keys.contains(k));
            b.loops.retain(|row| row.iter().all(|k| keys.contains(k)));
        }
        let keys = records::merge(&mut s.state.model, &b, replace)?;
        count += keys.len();
        log.push(json!({"file":name,"block":b.name,"changed":keys}))
    }
    let a = Answer::data(format!("已合入 {count} 项实验与出版记录"), log);
    Ok(if count == 0 { a } else { a.remember() })
}
pub fn extracted(s: &Session, file: Option<&str>, block: Option<&str>) -> Result<Vec<u8>> {
    let b = source(s, file, block)?;
    let mut a = Bundle::default();
    // Collect metadata without requiring that the source block is a valid model.
    let mut m = Model::new(
        "experiment",
        s.state.model.cell.clone(),
        vec![Op::identity()],
    );
    records::merge(&mut m, &b, true)?;
    a.add("experiment.cif", records::metadata_cif(&m))?;
    for (kind, txt) in records::embedded(&b) {
        let contents = txt
            .trim_start_matches(['\n', '\r'])
            .trim_end_matches(['\n', '\r'])
            .to_owned()
            + "\n";
        a.add(&format!("source.{kind}"), contents)?
    }
    a.add(
        "source.json",
        serde_json::to_vec_pretty(&records::inspect(&b))?,
    )?;
    a.bytes()
}

pub fn summary(s: &Session) -> Result<Value> {
    let m = &s.state.model;
    let fields = cif::blocks(&cif::write(m))?.remove(0);
    let names = [
        ("diffrn_ambient_temperature", "实验温度 (K)"),
        ("exptl_crystal_description", "晶体形貌"),
        ("exptl_crystal_colour", "晶体颜色"),
        ("exptl_crystal_size_max", "最大尺寸 (mm)"),
        ("exptl_crystal_size_mid", "中间尺寸 (mm)"),
        ("exptl_crystal_size_min", "最小尺寸 (mm)"),
        ("diffrn_measurement_device_type", "衍射仪型号"),
        ("diffrn_measurement_method", "采集方式"),
        ("diffrn_radiation_type", "辐射类型"),
        ("exptl_absorpt_correction_type", "吸收校正"),
        ("exptl_absorpt_correction_t_min", "最小透射率"),
        ("exptl_absorpt_correction_t_max", "最大透射率"),
        ("computing_data_collection", "采集软件"),
        ("computing_data_reduction", "数据还原程序"),
        ("computing_structure_solution", "解结构程序"),
        ("computing_structure_refinement", "精修程序"),
        ("refine_ls_hydrogen_treatment", "氢原子处理"),
        ("refine_special_details", "精修说明"),
    ];
    let edit=names.iter().map(|(k,label)|json!({"key":k,"name":label,"value":fields.val(&[k]),"loop":m.cif_tables.iter().any(|t|t.fields.iter().any(|x|x==k))})).collect::<Vec<_>>();
    let mut alerts = analyze::validation(m)?;
    let mut note = |code: &str, message: &str| {
        alerts.push(json!({"level":"warning","code":code,"message":message,"atoms":[]}))
    };
    if s.state.data.is_none() {
        note("CIF.DATA", "缺少原始反射数据")
    }
    if m.metrics.r1.is_none() {
        note("CIF.R1", "请完成精修或核对精修指标")
    }
    if !m.atoms.iter().any(|a| a.sigma.is_some()) {
        note("CIF.SU", "位点坐标没有标准不确定度")
    }
    if match_group(&m.ops).is_none() {
        note("CIF.GROUP", "请核对当前设置的空间群符号")
    }
    if s.state.fab.is_none() && m.cards.iter().any(|l| io::shelx::key(l) == "ABIN") {
        note("CIF.FAB", "ABIN 对应的 FAB 尚未附加")
    }
    let sizes = ["max", "mid", "min"].map(|a| fields.num(&format!("exptl_crystal_size_{a}")));
    if let [Some(a), Some(b), Some(c)] = sizes
        && !(a >= b && b >= c && c > 0.)
    {
        note("CIF.SIZE", "晶体尺寸应按正值从大到小排列")
    }
    let tr = ["min", "max"].map(|a| fields.num(&format!("exptl_absorpt_correction_t_{a}")));
    if let [Some(a), Some(b)] = tr
        && !(a > 0. && a <= b && b <= 1.)
    {
        note("CIF.TRANS", "请核对透射率范围")
    }
    if fields
        .num("diffrn_ambient_temperature")
        .is_some_and(|k| k <= 0.)
    {
        note("CIF.TEMP", "实验温度应为正数，单位 K")
    }
    let mut sources = vec![];
    for name in inputs(s) {
        let bytes = &s.originals[name];
        if let Ok(blocks) = cif::blocks(&String::from_utf8_lossy(bytes)) {
            for b in blocks {
                let mut info = records::inspect(&b);
                info["file"] = json!(name);
                for a in info["attachments"].as_array().into_iter().flatten() {
                    if a["matches"] == false {
                        note(
                            "CIF.SOURCE",
                            &format!(
                                "{} · data_{} 的内嵌 {} 与记录不一致",
                                name,
                                b.name,
                                a["kind"].as_str().unwrap_or_default().to_uppercase()
                            ),
                        )
                    }
                }
                sources.push(info)
            }
        }
    }
    let stats = s.state.data.as_ref().and_then(|d| d.stats(m, false).ok());
    let res = io::write(m, "res").err().map(|e| e.to_string());
    if let Some(e) = &res {
        note("CIF.RES", e)
    }
    Ok(
        json!({"file":s.name,"fields":edit,"alerts":alerts,"sources":sources,"tables":m.cif_tables,"reflections":stats,
        "res":res.is_none(),"hkl":s.state.data.is_some(),"fab":s.state.fab.is_some(),"fcf":can_calculate_fcf(s),"revision":s.revision}),
    )
}

/// Report measured limits and agreement indicators for the selected reflection
/// set. Keep the numerical refinement indicators supplied by its engine.
pub fn diffraction(s: &Session, text: &mut String) -> Result<()> {
    diffraction_fields(&s.state.model, s.state.data.as_deref(), text).map(|_| ())
}
pub(crate) fn diffraction_fields(
    m: &Model,
    data: Option<&crate::reflections::Data>,
    text: &mut String,
) -> Result<Value> {
    let Some(data) = data.filter(|d| d.format != 5) else {
        crate::io::cif::write_summary(m, text);
        return Ok(Value::Null);
    };
    let Ok(d) = data.stats(m, crate::quality::friedel(m)) else {
        crate::io::cif::write_summary(m, text);
        return Ok(Value::Null);
    };
    writeln!(text, "\n_diffrn_reflns_number {}", d["used"])?;
    for (i, h) in ["h", "k", "l"].iter().enumerate() {
        writeln!(
            text,
            "_diffrn_reflns_limit_{h}_min {}\n_diffrn_reflns_limit_{h}_max {}",
            d["limits"][i][0], d["limits"][i][1]
        )?;
    }
    for (k, dist) in [("max", "d_min"), ("min", "d_max")] {
        if let Some(x) = d[dist].as_f64()
            && m.wavelength <= 2. * x
        {
            writeln!(
                text,
                "_diffrn_reflns_theta_{k} {:.5}",
                (m.wavelength / (2. * x)).asin().to_degrees()
            )?
        }
    }
    for (tag, v) in [
        (
            "diffrn_reflns_av_R_equivalents",
            m.metrics.r_int.or_else(|| d["r_int"].as_f64()),
        ),
        (
            "diffrn_reflns_av_sigmaI/netI",
            m.metrics.r_sigma.or_else(|| d["r_sigma"].as_f64()),
        ),
    ] {
        if let Some(x) = v {
            writeln!(text, "_{tag} {x:.7}")?
        }
    }
    for (key, tag) in [
        ("laue_completeness", "diffrn_measured_fraction_theta_max"),
        (
            "laue_completeness",
            "diffrn_reflns_Laue_measured_fraction_max",
        ),
        (
            "point_completeness",
            "diffrn_reflns_point_group_measured_fraction_max",
        ),
        ("friedel_coverage", "reflns_Friedel_fraction_max"),
    ] {
        if let Some(x) = d[key].as_f64() {
            writeln!(text, "_{tag} {x:.6}")?
        }
    }
    let n = &d["unique"];
    let gt = m
        .metrics
        .observed
        .filter(|&v| {
            m.metrics.reflections == d["unique"].as_u64().map(|x| x as usize)
                && v <= m.metrics.reflections.unwrap_or_default()
        })
        .map_or_else(|| d["unique_gt"].clone(), |v| json!(v));
    crate::io::cif::write_full_range(&m.metrics, text);
    let threshold = m
        .metrics
        .threshold
        .as_deref()
        .filter(|_| {
            m.metrics
                .observed
                .is_some_and(|v| Some(v as u64) == gt.as_u64())
        })
        .unwrap_or("I>2\\s(I)");
    writeln!(
        text,
        "_reflns_number_total {n}\n_reflns_number_gt {gt}\n_reflns_threshold_expression {}",
        crate::io::cif::quote(threshold)
    )?;
    Ok(d)
}
pub fn contacts(m: &Model, text: &mut String) -> Result<()> {
    let contacts = geometry::h_bonds(m, 3.6, 120.);
    if contacts.is_empty() {
        return Ok(());
    }
    text.push_str("\nloop_\n");
    for k in [
        "atom_site_label_D",
        "atom_site_label_H",
        "atom_site_label_A",
        "distance_DH",
        "distance_HA",
        "distance_DA",
        "angle_DHA",
        "site_symmetry_D",
        "site_symmetry_A",
    ] {
        writeln!(text, "_geom_hbond_{k}")?
    }
    for row in contacts {
        let name = |k: &str| cif::quote(row[k].as_str().unwrap_or("?"));
        let measured = |k: &str, p: usize| {
            cif::with_su(
                row[k].as_f64().unwrap_or(0.),
                row[format!("{k}_su")].as_f64().unwrap_or(0.),
                p,
                false,
            )
        };
        let code = |k: &str| row[k]["code"].as_str().unwrap_or(".");
        writeln!(
            text,
            "{} {} {} {} {} {} {} {} {}",
            name("D"),
            name("H"),
            name("A"),
            measured("D_H", 4),
            measured("H_A", 4),
            measured("D_A", 4),
            measured("angle", 2),
            code("donor"),
            code("acceptor")
        )?
    }
    Ok(())
}
pub fn can_calculate_fcf(s: &Session) -> bool {
    let has = |k: &str| s.state.model.cards.iter().any(|l| io::shelx::key(l) == k);
    s.state
        .data()
        .is_ok_and(|d| (d.format != 5 && !has("TWIN")) || has("BASF"))
        && (!has("ABIN") || s.state.fab.is_some())
        && s.state.model.atoms.iter().any(|a| !a.is_q())
}

pub fn deposit(s: &Session) -> Result<Vec<u8>> {
    let mut out = Bundle::default();
    let archive = report::full_cif(s, true)?;
    let blocks = cif::blocks(&archive)?;
    let b = &blocks[0];
    ensure!(
        b.duplicates.is_empty(),
        "生成的 CIF 中有重复字段 {}",
        b.duplicates.join(", ")
    );
    let mut details = summary(s)?;
    details["embedded"] = records::inspect(b)["attachments"].clone();
    for (kind, body) in records::embedded(b) {
        ensure!(
            records::matches_embedded(b, kind) != Some(false),
            "CIF 附件 {kind} 写入失败"
        );
        out.add(
            &format!("structure.{kind}"),
            body.trim_start_matches(['\n', '\r']).to_string() + "\n",
        )?;
    }
    out.add("structure.cif", archive)?;
    if let Some(t) = &s.state.model.tsc {
        out.add("structure.tscb", t.binary())?;
        details["scattering_table"] = t.describe();
    }
    if can_calculate_fcf(s) {
        match report::export(s, "fcf") {
            Ok(bytes) => {
                out.add("structure.fcf", bytes)?;
                details["fcf_source"] = json!(
                    "Calculated by Ariadne Studio. See the FCF header for corrections and model-dependent detwinning."
                )
            }
            Err(e) => {
                details["fcf"] = json!(false);
                details["fcf_error"] = json!(e.to_string())
            }
        }
    }
    out.add("review.json", serde_json::to_vec_pretty(&details)?)?;
    out.add("tables.docx", report::export(s, "docx")?)?;
    out.bytes()
}

/// Extract a linked refinement set from the original, selected CIF block.
/// The current model and its (possibly edited) reflection table are never
/// used to reconstruct a previous version of either file.
pub fn export_set(s: &mut Session, args: &[&str]) -> Result<Answer> {
    use crate::reflections::Data;
    let mut source_file = None;
    let mut selected = None;
    let mut target = None;
    for &arg in args {
        if let Some(x) = arg.strip_prefix("-from=") {
            source_file = Some(x)
        } else if let Some(x) = arg.strip_prefix("-dn=") {
            selected = Some(x)
        } else {
            ensure!(
                !arg.starts_with('-') && target.is_none(),
                "@export [文件名] [-dn=数据块] [-from=输入文件]"
            );
            target = Some(arg)
        }
    }
    let b = source(s, source_file, selected)?;
    let stem = target.unwrap_or(&b.name);
    if target.is_none() {
        ensure!(
            crate::edit::safe_name(stem),
            "请指定文件名，例如 @export model"
        )
    }
    let filename = if stem.to_ascii_lowercase().ends_with(".hkl") {
        stem.to_owned()
    } else {
        format!("{stem}.hkl")
    };
    let prefix = filename.get(..filename.len() - 4).context("缺少文件名")?;
    ensure!(
        !prefix.is_empty() && !prefix.ends_with(['\\', '/']),
        "缺少文件名"
    );
    let d = Data::from_cif(&filename, &b)?.context("该 CIF 数据块中没有实测衍射强度")?;
    let mut files = vec![];
    let row = |s: &str| s.trim_matches(['\r', '\n']).to_owned() + "\n";
    let hkl = if d.name == "embedded.hkl" {
        row(b.val(&["shelx_hkl_file", "iucr_refine_reflections_details"]))
    } else {
        d.archive_hkl()?
    };
    files.push(("hkl", hkl));
    let mut messages = vec![];
    let raw = records::instructions(&b);
    if !raw.is_empty() && io::shelx::read(raw).is_ok() {
        let text = if d.name == "embedded.hkl" {
            row(raw)
        } else {
            // CIF loops are converted to intensities, even for F-meas input.
            row(&raw
                .lines()
                .map(|l| {
                    if io::shelx::key(l) == "HKLF" {
                        format!("HKLF {}", d.format)
                    } else {
                        l.to_owned()
                    }
                })
                .collect::<Vec<_>>()
                .join("\n"))
        };
        files.push(("res", text));
    } else if let Ok(mut m) = cif::model(&b) {
        m.hklf = format!("HKLF {}", d.format);
        if let Ok(out) = io::write(&m, "res") {
            files.push(("res", out));
            messages.push("按原 CIF 位点表生成 RES".into());
        }
    }
    for (kind, text) in records::embedded(&b) {
        if matches!(kind, "fab" | "fcf") {
            files.push((kind, row(text)))
        }
        if records::matches_embedded(&b, kind) == Some(false) {
            messages.push(format!("CIF 中 {kind} 的 SHELX 检查数与记录不同"));
        }
    }
    let mut paths = vec![];
    for (ext, body) in files {
        paths.push(s.write_product(
            &format!("{prefix}.{ext}"),
            std::sync::Arc::new(body.into_bytes()),
        )?);
    }
    let mut result = s.project_index()?;
    result["kind"] = json!("file-index");
    result["entries"]
        .as_array_mut()
        .unwrap()
        .retain(|e| paths.iter().any(|name| name == &e["path"]));
    result["extracted"] =
        json!({"block":b.name,"observations":d.rows.len(),"files":paths,"notes":messages});
    Ok(Answer::data(
        format!(
            "从 data_{} 提取 {} 条反射，生成 {} 个项目文件",
            b.name,
            d.rows.len(),
            paths.len()
        ),
        result,
    )
    .remember())
}
