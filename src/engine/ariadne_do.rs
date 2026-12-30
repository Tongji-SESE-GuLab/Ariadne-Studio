//! Ariadne Do CLI, schema 1.0. All paths are generated inside the job.
//! An invocation can read a submitted model and write local results only.
mod fit;
use super::*;
use crate::{edit::State, project::Bundle};
use std::sync::Arc;

pub const ACTIONS: &[&str] = &[
    "check",
    "report",
    "review",
    "inspect",
    "analyze",
    "reflections",
    "xprep",
    "map",
    "patterson",
    "void",
    "table",
    "geometry",
    "coordination",
    "stereo",
    "symmetry",
    "twin",
    "absolute",
    "powder",
    "reduce",
    "prepare",
    "refine",
    "joint-refine",
    "doctor",
];

fn schema(action: &str) -> Value {
    let choice = |names: &[&str]| json!({"type":"string","enum":names});
    let number = |min: f64, max: f64| json!({"type":"number","minimum":min,"maximum":max});
    let integer = |min: u32, max: u32| json!({"type":"integer","minimum":min,"maximum":max});
    let boolean = json!({"type":"boolean"});
    let mut p = json!({});
    let title = match action {
        "check" | "report" | "review" => {
            p["mode"] = choice(&["model", "experiment"]);
            p["rules"] = choice(&["scientific", "current", "archive"]);
            p["deep"] = boolean;
            match action {
                "report" => "检查报告",
                "review" => "告警复核",
                _ => "检查结构",
            }
        }
        "inspect" => "数据就绪情况",
        "analyze" => "综合分析",
        "reflections" => "反射与拟合",
        "xprep" => "合并统计",
        "map" => {
            p["map_type"] = choice(&["difference", "fo", "fc", "2fo-fc", "patterson"]);
            p["selection"] = choice(&["auto", "all", "observed", "validation"]);
            "电子密度图"
        }
        "patterson" => "Patterson 图",
        "void" => {
            p["probe"] = number(0., 10.);
            p["grid"] = number(0.05, 2.);
            "孔隙与通道"
        }
        "geometry" => {
            p["hbond_ha"] = number(0.1, 6.);
            p["hbond_da"] = number(0.1, 8.);
            p["hbond_angle"] = number(0., 180.);
            "几何与氢键"
        }
        "table" => "结构表格",
        "coordination" => "配位环境",
        "stereo" => "立体化学",
        "symmetry" => "附加对称性",
        "twin" => "双晶分析",
        "absolute" => "绝对结构",
        "powder" => "粉末衍射",
        "reduce" => "晶胞约化",
        "prepare" => {
            p["target"] = choice(&["ariadnexl", "shelx", "twins"]);
            "准备输入"
        }
        "refine" | "joint-refine" => {
            p["cycles"] = integer(1, 500);
            p["backend"] = choice(&[
                "auto",
                "cpu",
                "cpu-mixed",
                "cuda",
                "cuda-mixed",
                "ariadnexl",
            ]);
            p["controls"] = boolean.clone();
            p["weighting"] = choice(&["auto", "reported", "sigma"]);
            p["weight_cycles"] = integer(1, 16);
            p["post_check"] = choice(&["model", "experiment", "none"]);
            p["same_phase"] = boolean.clone();
            p["fit_fractions"] = boolean.clone();
            p["fractions"] =
                json!({"type":"array","items":{"type":"number","minimum":0,"maximum":1}});
            if action == "joint-refine" {
                p["strategy"] = choice(&["direct", "profile", "multistart"]);
                "联合精修"
            } else {
                p["shelx_reduction"] = boolean;
                "精修"
            }
        }
        "doctor" => "引擎信息",
        _ => "",
    };
    json!({"title":title,"type":"object","properties":p,"additionalProperties":false})
}
pub fn schemas() -> Value {
    let mut entries = json!({});
    for a in ACTIONS {
        entries[*a] = schema(a)
    }
    entries
}
pub fn options(action: &str, given: &Value) -> Result<Value> {
    ensure!(ACTIONS.contains(&action), "Ariadne Do 未注册 {action}");
    let mut p = Plugin::default();
    p.schemas.insert(action.into(), schema(action));
    let o = plugin::options(&p, action, given)?;
    if let Some(row) = o["fractions"].as_array() {
        ensure!(
            (2..=128).contains(&row.len())
                && row
                    .iter()
                    .all(|x| x.as_f64().is_some_and(|v| (0.0..=1.).contains(&v)))
                && (row.iter().filter_map(Value::as_f64).sum::<f64>() - 1.).abs() < 1e-6,
            "请按原畴、附加畴顺序填写分数，总和应为 1"
        );
    }
    if action == "joint-refine" {
        ensure!(
            o["same_phase"] == true,
            "HKLF 5 联合精修需要明确确认同相模型 · joint-refine do -same"
        )
    }
    Ok(o)
}
fn read(path: &Path) -> Result<Value> {
    let m = path
        .symlink_metadata()
        .with_context(|| format!("Ariadne Do 未写出 {}", path.display()))?;
    ensure!(
        m.is_file() && m.len() <= crate::project::MAX_BYTES as u64,
        "Ariadne Do 文件类型或大小异常"
    );
    serde_json::from_slice(&fs::read(path)?)
        .with_context(|| format!("Ariadne Do JSON 无效 · {}", path.display()))
}
fn artifacts(path: &Path, prefix: &str, zip: &mut Bundle) -> Result<()> {
    for f in fs::read_dir(path)? {
        let f = f?;
        let name = f.file_name().to_string_lossy().to_string();
        ensure!(crate::edit::safe_name(&name), "Ariadne Do 文件名无效");
        let key = format!("{prefix}{name}");
        if f.file_type()?.is_dir() {
            ensure!(key.matches('/').count() < 8, "计算输出目录过深");
            artifacts(&f.path(), &format!("{key}/"), zip)?;
        } else if f.file_type()?.is_file() {
            ensure!(
                f.metadata()?.len() <= crate::project::MAX_BYTES as u64,
                "Ariadne Do 文件过大 · {name}"
            );
            zip.add(&key, fs::read(f.path())?)?;
        }
    }
    Ok(())
}

fn inputs(
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    action: &str,
    dir: &Path,
    cmd: &mut Command,
) -> Result<Value> {
    let fit = matches!(action, "refine" | "joint-refine" | "prepare");
    let wants_data = fit
        || matches!(
            action,
            "check"
                | "review"
                | "report"
                | "inspect"
                | "analyze"
                | "reflections"
                | "xprep"
                | "map"
                | "patterson"
                | "symmetry"
                | "twin"
                | "absolute"
        );
    let data = d.filter(|_| wants_data);
    if fit
        || matches!(
            action,
            "reflections" | "xprep" | "map" | "patterson" | "twin" | "absolute"
        )
    {
        ensure!(
            data.is_some(),
            "Ariadne Do · 请先载入配套的 HKL 或 FCF 反射"
        );
    }
    let mut model = m.clone();
    if let Some(d) = data {
        // HKLF 3 amplitudes are already converted to intensities by Data::parse.
        let hklf = if d.format == 5 { 5 } else { 4 };
        model.hklf = format!("HKLF {hklf}");
    }
    let checked = matches!(action, "check" | "review" | "report" | "analyze");
    let mut input =
        json!({"model":"input.cif","sites":m.atoms.iter().filter(|a|!a.is_q()).count()});
    let fcf = data.is_some_and(|d| {
        d.format != 5
            && !fit
            && action != "xprep"
            && d.rows.iter().any(|r| !r.excluded)
            && d.rows
                .iter()
                .filter(|r| !r.excluded)
                .all(|r| r.fc.is_some())
    });
    let mut cif = if checked {
        let mut text = crate::report::composition_cif(&model)?;
        let measured = data.filter(|_| !fcf);
        let stats = crate::publication::diffraction_fields(&model, measured, &mut text)?;
        input["r_int"] = json!(model.metrics.r_int.or_else(|| stats["r_int"].as_f64()));
        input["r_sigma"] = json!(model.metrics.r_sigma.or_else(|| stats["r_sigma"].as_f64()));
        input["completeness"] = json!(
            stats["laue_completeness"]
                .as_f64()
                .or(model.metrics.completeness)
        );
        if let Some(d) = measured {
            io::records::embed(&mut text, "hkl", &d.archive_hkl()?)?;
        }
        if let Some(raw) = fab {
            io::records::embed(&mut text, "fab", raw)?;
        }
        text
    } else {
        io::cif::write(&model)
    };
    let res = io::write(&model, "res");
    if fit || !model.cards.is_empty() || !model.fvar.is_empty() {
        match res {
            Ok(s) => {
                io::records::embed(&mut cif, "res", &s)?;
                fs::write(dir.join("input.res"), s)?;
            }
            Err(e) if fit => return Err(e.context("导出 SHELX 参数失败")),
            _ => (),
        }
    }
    fs::write(dir.join("input.cif"), cif)?;
    cmd.arg("input.cif");
    if let Some(d) = data {
        let kind = if d.format == 5 { "5" } else { "4" };
        if fcf {
            let mut state = State::new(model, None);
            state.fcf = Some(Arc::new(d.clone()));
            let list = if d
                .rows
                .iter()
                .filter(|r| !r.excluded)
                .all(|r| r.phase.is_some())
            {
                6
            } else {
                4
            };
            let file =
                io::fcf::export(&state, &json!({"list":list,"convert":true,"scale":"none"}))?;
            fs::write(dir.join("input.fcf"), file)?;
            cmd.args(["--fcf", "input.fcf"]);
            input["source"] = json!(format!("FCF · LIST {list}"));
        } else {
            fs::write(dir.join("input.hkl"), d.hkl()?)?;
            cmd.args(["--hkl", "input.hkl", "--hklf", kind]);
            input["source"] = json!(format!("HKLF {kind}"));
        }
        input["rows"] = json!(d.rows.iter().filter(|r| !r.excluded).count());
        input["name"] = json!(d.name);
    }
    if let Some(f) = fab.filter(|_| fit) {
        fs::write(dir.join("input.fab"), f)?;
        cmd.args(["--solvent-factors", "input.fab", "--solvent-fit", "fixed"]);
    }
    Ok(input)
}

// Keep the complete, original report on disk. The job API returns only
// data useful for the current command and small previews of larger tables.
fn summary(action: &str, raw: &Value, r: &Value, input: Value) -> Value {
    let mut result = json!({"tool":raw["tool"],"version":raw["version"],"schema_version":raw["schema_version"],
        "input":input,"info":r["info"],"metrics":r["metrics"],"counts":r["counts"],"data":{},"sizes":{}});
    if let Some(all) = r["findings"].as_array() {
        result["finding_count"] = json!(all.len());
        result["findings"] = json!(
            all.iter()
                .take(2500)
                .map(|f| {
                    let mut row = json!({});
                    for k in [
                        "level",
                        "code",
                        "id",
                        "message",
                        "subject",
                        "signature",
                        "quantity",
                        "source",
                    ] {
                        if !f[k].is_null() {
                            row[k] = f[k].clone()
                        }
                    }
                    row
                })
                .collect::<Vec<_>>()
        );
    }
    let fields = &r["data"];
    let tables: &[&str] = match action {
        "doctor" => &["commands", "joint_backends"],
        "inspect" => &["decision", "observations", "workload", "experiment"],
        "xprep" => &[
            "merging",
            "resolution_shells",
            "laue_tests",
            "space_group_candidates",
            "missing_hkl",
            "merge_outliers",
            "wilson",
        ],
        "map" | "patterson" => &["grid", "peaks", "patterson_peaks", "map_grid"],
        "geometry" => &[
            "bonds",
            "angles",
            "torsions",
            "hydrogen_bonds",
            "contacts",
            "rings",
        ],
        "table" => &[
            "cell_table",
            "atoms",
            "bonds",
            "angles",
            "hbonds",
            "torsions",
            "uij",
            "symm",
        ],
        "void" => &["voids", "pockets", "mask_regions", "void_grid"],
        "powder" => &["powder_peaks", "powder_pattern"],
        "coordination" => &[
            "coordination",
            "bond_valences",
            "polyhedra",
            "ligands_and_guests",
        ],
        "symmetry" => &[
            "additional_symmetry",
            "partial_symmetry",
            "metric_rotations",
            "symmetry_operations",
        ],
        "reduce" => &["cell", "reduction", "bravais_candidates"],
        "twin" => &[
            "metric_twin_laws",
            "twin_models",
            "observed_twin_laws",
            "noninteger_trials_IAM",
        ],
        "absolute" => &["absolute_structure", "bijvoet_pairs", "validation_shells"],
        "stereo" => &["stereocentres"],
        "reflections" => &[
            "validation_shells",
            "strong_missing",
            "peaks",
            "weight_recommendation",
        ],
        "prepare" | "refine" | "joint-refine" => &[
            "decision",
            "shelx_translation",
            "reflection_counts",
            "observation_roles",
            "post_check",
            "measurement_treatment",
            "job_timing_ms",
        ],
        _ => &[
            "review_groups",
            "triage",
            "validation_shells",
            "peaks",
            "coordination",
            "hydrogen_bonds",
            "additional_symmetry",
        ],
    };
    for &k in tables {
        let value = &fields[k];
        match value {
            Value::Array(v) if !v.is_empty() => {
                result["sizes"][k] = json!(v.len());
                let limit = match k {
                    "powder_pattern" => 12000,
                    "review_groups" => 300,
                    "peaks" => 100,
                    _ => 80,
                };
                result["data"][k] = json!(&v[..v.len().min(limit)]);
            }
            Value::Object(o) if !o.is_empty() => result["data"][k] = value.clone(),
            _ => (),
        }
    }
    result
}

pub(super) fn run(
    binary: &Path,
    out: &mut Outcome,
    m: &Model,
    d: Option<&Data>,
    fab: Option<&str>,
    o: &Value,
    dir: &Path,
    cancel: &AtomicBool,
    timeout: u64,
) -> Result<()> {
    let action = out.action.clone();
    let action = action.as_str();
    let o = options(action, o)?;
    let mut cmd = Command::new(binary);
    cmd.arg(if action == "joint-refine" {
        "refine"
    } else {
        action
    });
    let input = if action == "doctor" {
        Value::Null
    } else {
        inputs(m, d, fab, action, dir, &mut cmd)?
    };
    let fitting = matches!(action, "refine" | "joint-refine");
    let map = matches!(action, "map" | "patterson");
    if matches!(action, "check" | "report" | "review") {
        let default = if action == "report" && d.is_some() {
            "experiment"
        } else {
            "model"
        };
        cmd.args([
            "--mode",
            o["mode"].as_str().unwrap_or(default),
            "--rules",
            o["rules"].as_str().unwrap_or("scientific"),
        ]);
        if o["deep"] != false {
            cmd.arg("--deep");
        }
        if action == "report" {
            cmd.args(["--out-dir", "review"]);
        }
    }
    if action == "prepare" {
        cmd.args([
            "--target",
            o["target"].as_str().unwrap_or("ariadnexl"),
            "--out-dir",
            "prepared",
        ]);
    }
    if map {
        cmd.args(["--map", "density.ccp4"]);
        if action == "map" {
            cmd.args([
                "--map-type",
                o["map_type"].as_str().unwrap_or("difference"),
                "--map-selection",
                o["selection"].as_str().unwrap_or("auto"),
            ]);
        }
    }
    for (k, flag) in [
        ("probe", "--probe"),
        ("grid", "--grid"),
        ("hbond_ha", "--hbond-ha"),
        ("hbond_da", "--hbond-da"),
        ("hbond_angle", "--hbond-angle"),
    ] {
        if let Some(x) = o[k].as_f64() {
            cmd.arg(flag).arg(x.to_string());
        }
    }
    if fitting {
        fit::configure(&mut cmd, m, d.context("缺少反射")?, action, &o)?
    }
    cmd.args(["--fail-on", "none", "--full", "--json", "-o", "do.json"]);
    let args = cmd
        .get_args()
        .map(|v| v.to_string_lossy())
        .collect::<Vec<_>>();
    fs::write(
        dir.join("arguments.json"),
        serde_json::to_vec_pretty(&args)?,
    )?;
    let log = invoke(cmd, dir, cancel, timeout, None);
    let raw = read(&dir.join("do.json"));
    if let Ok(v) = &raw
        && v["reports"][0]["error"] == true
    {
        let r = &v["reports"][0];
        bail!(
            "Ariadne Do · {}",
            r["findings"][0]["message"]
                .as_str()
                .or_else(|| r["notes"][0].as_str())
                .or_else(|| r["info"]["error"].as_str())
                .unwrap_or("计算未完成，请查看运行日志")
        )
    }
    let log = log?;
    let raw = raw.with_context(|| tail(&log, 600))?;
    ensure!(
        raw["tool"] == "ariadne-do" && raw["reports"].as_array().is_some_and(|v| v.len() == 1),
        "Ariadne Do 返回的报告格式无效"
    );
    let r = &raw["reports"][0];
    ensure!(
        r["error"] == false && r["counts"].is_object() && r["metrics"].is_object(),
        "Ariadne Do 返回了不完整的报告"
    );
    ensure!(!cancel.load(Ordering::Relaxed), "任务已取消");
    out.details = json!({"ariadne_do":summary(action,&raw,r,input)});
    if let Some(notes) = r["notes"].as_array() {
        out.notes
            .extend(notes.iter().filter_map(Value::as_str).map(str::to_owned))
    }
    if map {
        let raw = fs::read(dir.join("density.ccp4")).context("Ariadne Do 未写出电子密度图")?;
        let grid = crate::density::Grid::from_ccp4(m, &raw)?;
        out.details["ariadne_do"]["grid"] =
            json!({"name":"density.ccp4","dims":grid.dims,"sigma":grid.sigma});
    }
    if fitting {
        fit::finish(out, m, &o, dir)?;
    }
    let files = if action == "report" {
        Some("review")
    } else if fitting {
        Some("fit/validation")
    } else {
        None
    };
    if let Some(files) = files {
        if fitting && dir.join(files).join("report.json").is_file() {
            let validated = read(&dir.join(files).join("report.json"))?;
            let check = &validated["reports"][0];
            if check["findings"].is_array() {
                let report = summary("check", &validated, check, Value::Null);
                for k in ["findings", "finding_count", "counts"] {
                    out.details["ariadne_do"][k] = report[k].clone();
                }
                out.details["ariadne_do"]["data"]["review_groups"] =
                    report["data"]["review_groups"].clone();
            }
        }
        for name in [
            "report.html",
            "report.json",
            "alerts.csv",
            "responses.json",
            "reply.cif",
        ] {
            let file = dir.join(files).join(name);
            if file.is_file() {
                fs::copy(file, dir.join(name))?;
            }
        }
    }
    if fitting || action == "prepare" {
        let folder = if fitting { "fit" } else { "prepared" };
        let mut zip = Bundle::default();
        artifacts(&dir.join(folder), "", &mut zip)?;
        fs::write(dir.join(format!("{folder}.zip")), zip.bytes()?)?;
    }
    Ok(())
}

/// The short form uses typed arguments. Advanced clients may use the same
/// schema via run or engine ariadne-do <action> { ... }.
pub fn command(t: &[&str]) -> Result<crate::edit::Answer> {
    let action = t.first().unwrap_or(&"check").to_ascii_lowercase();
    let mut o = json!({});
    let spec = schema(&action);
    for v in t.iter().skip(1) {
        let x = v.trim_start_matches('-').to_ascii_lowercase();
        if let Some((name, value)) = x.split_once('=') {
            let key = name.replace('-', "_");
            ensure!(o.get(&key).is_none(), "参数 {key} 重复");
            o[&key] = match spec["properties"][&key]["type"].as_str() {
                Some("number") => json!(value.parse::<f64>().context("需要数值参数")?),
                Some("integer") => json!(value.parse::<u64>().context("需要整数参数")?),
                Some("boolean") => json!(value.parse::<bool>().context("开关请用 true 或 false")?),
                Some("array") => json!(
                    value
                        .split(',')
                        .map(str::parse::<f64>)
                        .collect::<Result<Vec<_>, _>>()?
                ),
                _ => json!(value),
            };
        } else {
            let key = match x.as_str() {
                "model" | "experiment" => "mode",
                "scientific" | "current" | "archive" => "rules",
                "auto" if action == "map" => "selection",
                "all" | "observed" | "validation" => "selection",
                "difference" | "fo" | "fc" | "2fo-fc" | "patterson" => "map_type",
                "same" => "same_phase",
                "deep" => "deep",
                "sigma" | "reported" => "weighting",
                "auto" | "cpu" | "cpu-mixed" | "cuda" | "cuda-mixed" | "ariadnexl" => "backend",
                _ => "cycles",
            };
            ensure!(o.get(key).is_none(), "参数 {key} 重复");
            o[key] = match key {
                "cycles" => json!(
                    v.parse::<u64>()
                        .with_context(|| format!("未知 Ariadne Do 选项 {v}"))?
                ),
                "same_phase" | "deep" => json!(true),
                _ => json!(x),
            };
        }
    }
    let o = options(&action, &o)?;
    Ok(crate::edit::Answer::event(
        "engine",
        json!({"action":action,"engine":"ariadne-do","options":o}),
    ))
}
