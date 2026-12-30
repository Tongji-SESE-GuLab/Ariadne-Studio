use anyhow::{Result, ensure};
use ariadne_studio::{
    edit::Session,
    engine::{Config, Run, ariadne_do},
    jobs, project,
    service::Studio,
};
use serde_json::{Value, json};
use std::{fs, path::PathBuf};

#[test]
fn local_actions_are_typed_and_never_submit_files() -> Result<()> {
    let cfg = Config::default();
    let reg = cfg.list();
    assert_eq!(reg["default"]["analysis"], "ariadne-do");
    assert_eq!(reg["default"]["refine"], "ariadne-pro");
    let entry = reg["engines"]
        .as_array()
        .unwrap()
        .iter()
        .find(|v| v["id"] == "ariadne-do")
        .unwrap();
    assert_eq!(entry["kind"], "local");
    let mut s = Session::example()?;
    for (line, other) in [
        ("用 Do 精修 8 轮", "refine do 8"),
        ("用 Do 检查结构", "do check"),
        ("用 Do 生成报告", "do report"),
        ("用 Do 计算差值图", "do map"),
        ("用 Do 检查反射", "do xprep"),
    ] {
        let v = s.command(line)?;
        assert_eq!(v.kind, "engine");
        assert_eq!(v.payload, s.command(other)?.payload);
        assert_eq!(v.payload["engine"], "ariadne-do");
    }
    assert_eq!(
        s.command("do void -probe=1.25 -grid=0.3")?.payload["options"]["probe"],
        1.25
    );
    assert_eq!(
        s.command("refine Ariadne Do 8")?.payload,
        s.command("refine do 8")?.payload
    );
    assert_eq!(
        s.command("do map auto")?.payload["options"]["selection"],
        "auto"
    );
    assert_eq!(
        s.command("joint-refine do 4 -same")?.payload["options"]["same_phase"],
        true
    );
    for line in [
        "do official --submit",
        "do mcp",
        "do report -out-dir=bad",
        "do map -map-type=xxx",
        "do void -probe=-2",
        "refine do -5",
        "refine do 5 8",
        "refine do 5 -cycles=10",
        "do map observed all",
        "joint-refine do 8",
        "refine do 10 -fractions=0.1,0.3",
    ] {
        assert!(s.command(line).is_err(), "{line}")
    }
    assert!(ariadne_do::options("check", &json!({"submit":true})).is_err());
    assert!(ariadne_do::options("report", &json!({"out_dir":"here"})).is_err());
    Ok(())
}
fn run(app: &mut Studio, action: &str, opts: Value) -> Result<Value> {
    let j = app.call(
        "run",
        &json!({"engine":"ariadne-do","action":action,"options":opts,"wait":true}),
    )?["result"]
        .clone();
    ensure!(
        j["status"] == "succeeded",
        "{action} · {} · {}",
        j["error"],
        j["log"]
    );
    assert_eq!(j["details"]["ariadne_do"]["tool"], "ariadne-do");
    Ok(j)
}
#[test]
#[ignore = "installed Ariadne Do CLI"]
fn analysis_uses_the_active_snapshot_and_returns_real_attachments() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        root.path().into(),
        true,
    )?;
    let req = Run {
        engine: "default".into(),
        action: "check".into(),
        options: json!({}),
    };
    assert_eq!(jobs::resolve(&app.config, req)?.engine, "ariadne-do");
    app.session.command("name CO Co99")?;
    let version = app.session.revision;
    let job = run(&mut app, "report", json!({"mode":"experiment"}))?;
    let raw = |app: &mut Studio, name: &str| {
        app.download(&json!({"format":"job","name":name,"id":job["id"]}))
    };
    let text = String::from_utf8(raw(&mut app, "input.cif")?)?;
    assert!(text.contains("Co99"));
    for tag in [
        "_chemical_formula_weight",
        "_exptl_crystal_F_000",
        "_exptl_crystal_density_diffrn",
        "_diffrn_reflns_theta_max",
        "_diffrn_measured_fraction_theta_max",
        "_shelx_hkl_file",
    ] {
        assert_eq!(
            text.lines()
                .filter(|l| l.split_whitespace().next() == Some(tag))
                .count(),
            1,
            "{tag}"
        );
    }
    let data: Value = serde_json::from_slice(&raw(&mut app, "report.json")?)?;
    let report = &data["reports"][0];
    let q = &job["details"]["ariadne_do"];
    assert_eq!(report["counts"], q["counts"]);
    assert_eq!(q["metrics"]["Fc_rows"], 11963.0);
    assert!(q["input"]["r_int"].is_number() && q["input"]["r_sigma"].is_number());
    assert!(!q["findings"].as_array().unwrap().iter().any(|v| {
        [
            "Missing _chemical_formula_weight",
            "Missing _diffrn_reflns_theta_max",
            "Missing reflection completeness",
        ]
        .iter()
        .any(|x| v["message"] == *x)
    }));
    assert_eq!(
        report["findings"].as_array().unwrap().len(),
        q["findings"].as_array().unwrap().len()
    );
    assert!(!q["findings"].as_array().unwrap().is_empty());
    for f in ["report.html", "alerts.csv", "reply.cif", "responses.json"] {
        assert!(!raw(&mut app, f)?.is_empty(), "{f}")
    }
    let a = run(&mut app, "xprep", json!({}))?;
    let rint = a["details"]["ariadne_do"]["metrics"]["merge_Rint"]
        .as_f64()
        .unwrap();
    assert!((rint - 0.02895322913).abs() < 0.000001);
    let map = run(
        &mut app,
        "map",
        json!({"map_type":"difference","selection":"observed"}),
    )?;
    let target = json!({"id":map["id"]});
    assert!(app.session.grid.is_none());
    app.call("job-map", &target)?;
    let g = app.session.grid.as_ref().unwrap();
    assert_eq!(g.kind, "difference");
    assert!(
        (g.max
            - map["details"]["ariadne_do"]["metrics"]["map_max"]
                .as_f64()
                .unwrap())
        .abs()
            < 1e-5
    );
    assert!(g.min < 0. && g.max > 0. && !g.peaks.is_empty());
    assert_eq!(version, app.session.revision);
    app.session.command("name Co99 Co98")?;
    assert!(app.call("job-map", &target).is_err());
    Ok(())
}
#[test]
#[ignore = "installed Ariadne Do CLI"]
fn module_contracts_and_cif_without_reflections() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        root.path().into(),
        true,
    )?;
    let mut faults = vec![];
    for action in ariadne_do::ACTIONS
        .iter()
        .copied()
        .filter(|a| !matches!(*a, "refine" | "joint-refine" | "report" | "xprep" | "map"))
    {
        match run(&mut app, action, json!({})) {
            Ok(j) => {
                let q = &j["details"]["ariadne_do"];
                assert!(q["version"].is_string());
                if action == "coordination" {
                    assert_eq!(q["metrics"]["CN_CO"], 4.0)
                }
                if action == "prepare" {
                    let zip =
                        app.download(&json!({"format":"job","name":"prepared.zip","id":j["id"]}))?;
                    assert!(project::Bundle::unpack(&zip)?.contains_key("model.cif"));
                }
            }
            Err(e) => faults.push(format!("{e:#}")),
        }
    }
    app.session.state.data = None;
    run(&mut app, "check", json!({"mode":"model"}))?;
    assert!(run(&mut app, "xprep", json!({})).is_err());
    ensure!(faults.is_empty(), "{}", faults.join("\n"));
    Ok(())
}
#[test]
#[ignore = "installed Ariadne Do CLI"]
fn real_fit_uses_frozen_weights_and_keeps_the_original_model_until_apply() -> Result<()> {
    let root = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        root.path().into(),
        true,
    )?;
    let before = json!(app.session.state.model.atoms);
    let job = run(&mut app, "refine", json!({"cycles":8,"backend":"cpu"}))?;
    let q = &job["model"]["metrics"];
    assert_eq!(q["result_source"], "Ariadne Do");
    assert_eq!(q["reflections"], 4897);
    assert!(q["r1"].as_f64().is_some_and(|r| r > 0. && r < 0.04));
    assert!(q["r_int"].is_number() && q["residual"][0].is_number() && q["residual"][1].is_number());
    assert_eq!(
        job["details"]["quality"]["fit_rows"], true,
        "{}",
        job["notes"]
    );
    assert_eq!(json!(app.session.state.model.atoms), before);
    let page = app.call("refinement-residuals", &json!({"preview_id":job["id"]}))?;
    assert_eq!(page["result"]["exact"], true);
    assert_eq!(page["result"]["source"], "Ariadne Do");
    let archive = app.download(&json!({"format":"job","name":"fit.zip","id":job["id"]}))?;
    let files = project::Bundle::unpack(&archive)?;
    let fit: Value = serde_json::from_slice(&files["result.json"])?;
    assert_eq!(fit["metrics"]["r1_gt"], q["r1"]);
    assert_eq!(fit["metrics"]["wr2"], q["wr2"]);
    assert_eq!(fit["metrics"]["gof"], q["gof"]);
    app.call("apply", &json!({"id":job["id"]}))?;
    let m = &app.session.state.model;
    assert!(m.xyz_cov.is_some() && m.atoms[0].sigma.is_some() && m.atoms[0].aniso_su.is_some());
    assert_eq!(json!(m.metrics), *q);
    assert!(
        project::restore(&project::serialize(&app.session)?)?
            .state
            .agreement
            .is_some()
    );
    app.session.command("undo")?;
    assert_eq!(json!(app.session.state.model.atoms), before);
    eprintln!(
        "Do · Co110 · R1 {} wR2 {} GoF {} Rint {} residuals {}",
        q["r1"], q["wr2"], q["gof"], q["r_int"], q["residual"]
    );
    Ok(())
}
#[test]
#[ignore = "installed Ariadne Do CLI and its published Ni HKLF5 example"]
fn overlap_is_one_observation_per_group() -> Result<()> {
    let path = std::env::var_os("ARIADNE_DO_NI")
        .map(PathBuf::from)
        .unwrap_or_else(|| {
            ariadne_studio::engine::home().join("CrystallographyPrograms/ariadne-do/examples/hklf5")
        });
    let root = tempfile::tempdir()?;
    let s = Session::open(
        vec![
            ("model.cif".into(), fs::read(path.join("model.cif"))?),
            ("overlap.hkl".into(), fs::read(path.join("overlap.hkl"))?),
        ],
        None,
    )?;
    assert_eq!(s.state.data()?.format, 5);
    let mut app = Studio::new(s, Config::default(), root.path().into(), false)?;
    let j = run(
        &mut app,
        "joint-refine",
        json!({"cycles":4,"same_phase":true,"fractions":[0.58962,0.41038],"backend":"cpu","fit_fractions":true}),
    )?;
    assert_eq!(j["model"]["metrics"]["reflections"], 11492);
    assert_eq!(j["details"]["ariadne_do"]["input"]["rows"], 14574);
    assert_eq!(j["details"]["quality"]["fit_rows"], true, "{}", j["notes"]);
    let fractions = &j["details"]["domain_fractions"];
    assert!((fractions[0].as_f64().unwrap() + fractions[1].as_f64().unwrap() - 1.).abs() < 1e-8);
    app.call("apply", &json!({"id":j["id"]}))?;
    assert!(
        app.session
            .state
            .model
            .cards
            .iter()
            .any(|s| s.starts_with("BASF "))
    );
    eprintln!("Do · Ni · fractions {fractions}");
    Ok(())
}
