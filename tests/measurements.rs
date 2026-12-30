use anyhow::Result;
use ariadne_studio::{edit::Session, io, measure, report};
use serde_json::{Value, json};

fn rows(s: &Session) -> Vec<Value> {
    measure::values(&s.state.model)
}

#[test]
fn calcvars_matches_olex2c_and_preserves_cif_symmetry_and_normal_properties() -> Result<()> {
    let example = include_str!("../examples/Co110.res").replace(
        "CO    7 ",
        &format!("{}CO    7 ", include_str!("data/measurements.rem")),
    );
    let m = io::read("variables.res", &example)?;
    // Olex2c 1.5 CalcVars -cif with ZERR, no coordinate covariance.
    // Each result is compared within the last displayed digit.
    let reference = [
        ("D1", 1.97230, 4e-5, 1e-5),
        ("D2", 10.0454, 2e-4, 1e-4),
        ("D3", -2.43846, 6e-5, 1e-5),
        ("D4", -2.69359, 6e-5, 1e-5),
        ("D5", 3.92163, 9e-5, 1e-5),
        ("S1", 6.4872, 2e-4, 1e-4),
        ("S2", 6.3855, 2e-4, 1e-4),
        ("S3", 3.92144, 9e-5, 1e-5),
        ("A1", 129.3309, 0.0014, 1e-4),
        ("A2", 90.1577, 0.0019, 1e-4),
        ("A3", 89.8423, 0.0019, 1e-4),
        ("A4", 121.1762, 6e-4, 1e-4),
        ("A5", 58.8238, 6e-4, 1e-4),
    ];
    for source in [
        &m,
        &io::read("saved.res", &io::write(&m, "res")?)?,
        &io::read("saved.cif", &io::write(&m, "cif")?)?,
    ] {
        let values = measure::values(source);
        assert_eq!(values.len(), 13, "{:?}", source.notes);
        for (id, x, e, eps) in reference {
            let r = values.iter().find(|v| v["name"] == id).unwrap();
            assert_eq!(r["uncertainty"], "cell_su_only");
            assert!((r["value"].as_f64().unwrap() - x).abs() <= eps, "{id} {r}");
            assert!((r["su"].as_f64().unwrap() - e).abs() < eps, "{id} {r}")
        }
        let row = values.iter().find(|v| v["name"] == "D2").unwrap();
        assert_eq!(row["references"][1]["op"], 1);
        assert!(row["sites"].as_str().unwrap().contains("N21@2_555"));
    }
    Ok(())
}

#[test]
fn measurements_survive_coordinate_edit_and_follow_frame_and_site_changes() -> Result<()> {
    let mut s = Session::example()?;
    s.command("measure CO N21@2_565 >> calcvars save D0")?;
    let first = rows(&s)[0]["value"].as_f64().unwrap();
    assert!(s.command("calcvars add D0 CO N11").is_err());
    s.command("move 0.05 0 0 N21 >> name N21 N31 >> calcvars show D0")?;
    let changed = rows(&s)[0]["value"].as_f64().unwrap();
    assert!((first - changed).abs() > 0.02);
    assert!(rows(&s)[0]["sites"].as_str().unwrap().contains("N31@2_565"));
    assert_eq!(s.state.view.lines.len(), 1);
    s.command("origin 0.25 0 0 >> inv >> reindex 0 1 0 1 0 0 0 0 1")?;
    assert!((rows(&s)[0]["value"].as_f64().unwrap() - changed).abs() < 1e-9);
    s.command("kill N31")?;
    assert!(rows(&s).is_empty());
    s.command("undo")?;
    assert_eq!(rows(&s).len(), 1);
    let data = report::export(&s, "ariadne")?;
    let restored = ariadne_studio::project::restore(&data)?;
    assert_eq!(rows(&restored), rows(&s));
    Ok(())
}

#[test]
fn new_variables_do_not_change_metrics_and_retain_torsion_fourth_atom() -> Result<()> {
    let mut s = Session::example()?;
    let before = json!(s.state.model.metrics);
    s.command(
        "mpln C13 C14 C15 C16 >> calcvars add 高度 height CO plane.1 >> calcvars add D1 CO N21",
    )?;
    s.command("calcvars add T1 torsion C13 C14 C15 C16 >> calcvars add A1 angle normal(C13,C14,C15,C16) line(CO,N21)")?;
    s.command("calcvars publish A1 off >> calcvars rename T1 tau")?;
    s.command("calcvars set D1 CO N11")?;
    assert_eq!(before, json!(s.state.model.metrics));
    assert!(
        report::tables(&s)?
            .iter()
            .any(|t| t.name == "Recorded geometry" && t.rows.len() == 3)
    );
    let result = s.command("calcvars -cif")?.payload;
    assert!(
        result["cif"]
            .as_str()
            .unwrap()
            .contains("_geom_measure_angle_object_3")
    );
    assert!(
        result["cif"]
            .as_str()
            .unwrap()
            .contains("\n'高度' distance ")
    );
    for id in ["All", "all", "."] {
        assert!(s.command(&format!("calcvars add {id} CO N21")).is_err())
    }
    assert!(s.command("calcvars set ghost CO N11").is_err());
    s.command("calcvars set A1 CO C13 N21")?;
    assert_eq!(rows(&s)[3]["publish"], false);
    for fmt in ["res", "cif"] {
        let text = io::write(&s.state.model, fmt)?;
        let m = io::read(&format!("model.{fmt}"), &text)?;
        let v = measure::values(&m);
        assert_eq!(v.len(), 4, "{:?}", m.notes);
        for old in rows(&s) {
            let now = v.iter().find(|q| q["name"] == old["name"]).unwrap();
            assert_eq!(old["kind"], now["kind"]);
            assert_eq!(old["publish"], now["publish"]);
            assert!(
                (old["value"].as_f64().unwrap() - now["value"].as_f64().unwrap()).abs() < 1e-6,
                "{old} {now}"
            );
            if now["name"] == "tau" {
                assert_eq!(now["references"][3]["label"], "C16")
            }
        }
    }
    s.command("calcvars remove tau")?;
    assert_eq!(rows(&s).len(), 3);
    Ok(())
}
#[test]
fn full_covariance_accounts_for_shared_site_and_correlated_parameters() -> Result<()> {
    use ariadne_studio::crystal::*;
    let mut m = Model::new(
        "Covariance",
        Cell::new([10., 11., 12., 90., 90., 90.])?,
        vec![Op::identity(), Op::parse("-x,-y,-z")?],
    );
    m.atoms.push(Atom::new("C1", "C", V::new(0.1, 0., 0.)));
    m.atoms.push(Atom::new("C2", "C", V::new(0.3, 0., 0.)));
    let mut cov = vec![0.; 21];
    cov[0] = 1e-6;
    cov[6] = 1e-6;
    cov[9] = 4e-6;
    m.xyz_cov = Some(std::sync::Arc::new(cov));
    let mut s = Session::new("cov.res", m, None);
    s.command("calcvars add D1 C1 C1@2_555 >> calcvars add D2 C1 C2")?;
    let v = rows(&s);
    assert_eq!(v[0]["uncertainty"], "coordinate_covariance");
    assert!((v[0]["su"].as_f64().unwrap() - 0.02).abs() < 1e-9);
    assert!((v[1]["su"].as_f64().unwrap() - 3f64.sqrt() * 0.01).abs() < 1e-9);
    Ok(())
}

#[test]
fn natural_geometry_and_refinement_status_match_the_exported_model() -> Result<()> {
    use ariadne_studio::{
        engine::{Config, Run},
        jobs::Job,
    };
    let mut s = Session::example()?;
    s.command("记录 CO 和 N21 的键长为 键长1 >> 保存 C13 C14 C15 C16 的扭转角为 T1")?;
    assert_eq!(rows(&s)[0]["name"], "键长1");
    s.command("move 0.007 0.002 0 CO")?;
    let first = rows(&s)[0]["value"].as_f64().unwrap();
    let tmp = tempfile::tempdir()?;
    let run = |s: &Session, cycles| {
        Job::start(
            &Config::default(),
            Run {
                engine: "rust".into(),
                action: "refine".into(),
                options: json!({"cycles":cycles}),
            },
            s,
            "c",
            tmp.path().to_owned(),
            false,
        )
    };
    let check = run(&s, 0)?;
    check.outcome()?;
    assert_eq!(check.info(false)["refinement"]["state"], "evaluation");
    assert_eq!(check.info(false)["refinement"]["converged"], Value::Null);
    let mut fit = run(&s, 10)?;
    fit.outcome()?;
    fit.apply(&mut s, "c", None)?;
    assert_eq!(fit.info(false)["applied"], true);
    let v = rows(&s);
    assert_eq!(v[0]["uncertainty"], "coordinate_covariance");
    assert!((first - 1.945788).abs() < 1e-5);
    assert!((v[0]["value"].as_f64().unwrap() - 1.9723).abs() < 1e-3);
    assert!(v[0]["su"].as_f64().unwrap() > 0.001);
    assert_eq!(v[1]["name"], "T1");
    assert_eq!(s.command("查看测量记录")?.payload["rows"], json!(v));
    Ok(())
}

#[test]
fn an_out_of_view_measurement_materializes_exactly_its_symmetry_image() -> Result<()> {
    use ariadne_studio::crystal::{V, six};
    let mut s = Session::example()?;
    let n = s.state.model.atoms.len();
    s.command("calcvars add D1 CO N21@2_565 >> calcvars show D1")?;
    let state = s.state.describe()?;
    let scene = &state["scene"];
    assert_eq!(scene["temporary"], 1);
    assert_eq!(scene["atoms"].as_array().unwrap().len(), n + 1);
    let q = &scene["atoms"][n];
    let m = &s.state.model;
    let a = &m.atoms[q["site"].as_u64().unwrap() as usize];
    let op = &m.ops[1];
    let t = m.cell.a * op.r * m.cell.inv;
    assert_eq!(q["u"], json!(six(t * a.u_cart(&m.cell) * t.transpose())));
    assert_eq!(q["pos"], json!(m.cell.a * (op.apply(a.p) + V::y())));
    assert_eq!(q["shift"], json!([0, 1, 0]));
    let picked = s.state.view.lines[0]["references"]
        .as_array()
        .unwrap()
        .clone();
    s.pick(&picked)?;
    assert_eq!(s.state.describe()?["scene"]["temporary"], 1);
    s.command("clear")?;
    s.pick(&[])?;
    assert_eq!(s.state.describe()?["scene"]["temporary"], 0);
    assert_eq!(s.state.model.atoms.len(), n);
    s.command("measure N21@2_565 CO")?;
    assert_eq!(s.state.describe()?["scene"]["temporary"], 1);
    Ok(())
}
