use anyhow::Result;
use ariadne_studio::{edit::Session, engine::Config, io, project, service::Studio};
use serde_json::{Value, json};
use std::sync::Arc;

#[test]
fn external_row_order_does_not_move_local_instructions_or_view() -> Result<()> {
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        tempfile::tempdir()?.path().to_path_buf(),
        true,
    )?;
    app.session
        .command("DFIX 1.98 0.02 CO N21 >> 记录 CO 和 N21 的键长为 D1 >> sel CO >> hide F12")?;
    let original = app.session.state.clone();
    let mut b = original.model.clone();
    b.atoms[0].p.x += 0.05;
    b.atoms[0].aniso.as_mut().unwrap()[1] += 0.003;
    b.atoms[1].occ = 0.9;
    b.atoms.swap(0, 1);
    b.cards.retain(|l| !l.starts_with("DFIX"));
    b.cards.push("SADI C1 C2 C3 C4".into());
    let n = b.atoms.len() * 3;
    let mut packed = vec![0.; n * (n + 1) / 2];
    for i in 0..n {
        packed[(i + 1) * (i + 2) / 2 - 1] = (i + 1) as f64 * 1e-9;
    }
    packed[6] = 1e-10;
    b.xyz_cov = Some(Arc::new(packed));
    let body = json!({"revision":app.session.revision,"files":[{"name":"external.json","content":io::write(&b,"json")?}]});
    let v = app.call("changes", &Value::Null)?;
    let preview = app.call("update-preview", &body)?["result"].clone();
    assert_eq!(preview["count"], 49);
    assert_eq!(preview["recorded"], json!(original.model.metrics));
    assert_eq!(preview["recorded"]["residual"], json!([null, null]));
    assert_eq!(
        preview["baseline"]["residual"],
        ariadne_studio::quality::readout(&original, true)?["metrics"]["residual"]
    );
    assert_ne!(
        preview["baseline"]["residual"],
        preview["evaluation"]["residual"]
    );
    assert_eq!(preview["changed"], 2);
    assert_eq!(preview["rows"][0]["label"], "CO");
    assert_eq!(preview["covariance"], true);
    assert_eq!(app.call("changes", &Value::Null)?, v);
    let result = app.call("update", &body)?;
    assert_eq!(result["result"]["payload"], preview);
    let current = &app.session.state;
    let m = &current.model;
    assert_eq!(m.atoms[0].key(), "CO");
    assert_eq!(m.atoms[0].p, b.atoms[1].p);
    assert_eq!(m.atoms[1].occ, 0.9);
    assert_eq!(m.atoms[0].aniso, b.atoms[1].aniso);
    let cov = m.xyz_cov.as_ref().unwrap();
    assert_eq!(cov[0], 4e-9);
    assert_eq!(cov[6], 1e-10);
    assert_eq!(cov[9], 1e-9);
    assert_eq!(json!(m.measurements), json!(original.model.measurements));
    assert_eq!(m.cards, original.model.cards);
    assert_eq!(current.view.hidden, original.view.hidden);
    assert_eq!(current.selection, original.selection);
    assert_eq!(current.data()?.rows.len(), 11963);
    assert_ne!(m.metrics.r1, original.model.metrics.r1);
    assert_eq!(
        m.metrics.result_source.as_deref(),
        Some("导入参数 · 当前反射重算")
    );
    let eval = ariadne_studio::quality::readout(current, true)?;
    assert_eq!(eval["metrics"]["r1"], preview["evaluation"]["r1"]);
    assert_eq!(eval["metrics"]["r_int"], preview["evaluation"]["r_int"]);
    assert_eq!(
        eval["metrics"]["residual"],
        preview["evaluation"]["residual"]
    );
    assert!(m.metrics.shift.is_none());
    assert!(m.metrics.gof.is_some());
    assert!(m.metrics.r_int.is_some());
    assert!(m.metrics.residual[1].is_some());
    assert!(app.call("update", &body).is_err());
    let mut restored = project::restore(&project::serialize(&app.session)?)?;
    restored.command("undo")?;
    assert_eq!(json!(restored.state.model), json!(original.model));
    Ok(())
}

#[test]
fn mismatch_rolls_back_entire_update_and_preserves_fvar_links() -> Result<()> {
    let s1 = "TITL X\nCELL 0.71073 8 8 8 90 90 90\nLATT -1\nSFAC C\nUNIT 1\nFVAR 1 0.6\nPART 1\nC1 1 .11 .2 .3 21 0.02\nPART 2\nC2 1 .15 .25 .3 -21 0.03\nPART 0\nHKLF 4\nEND";
    let mut s = Session::new("test.res", io::read("test.res", s1)?, None);
    let new = s1.replace("1 0.6", "1 0.42").replace(".11", ".21");
    for wrong in [
        new.replace("8 8 8", "8 9 8"),
        new.replace("C1 ", "C3 "),
        new.replace("LATT -1", "LATT 1"),
        new.replace("-21 0.03", "10.5 0.03"),
        new.replace("SFAC C", "SFAC O"),
    ] {
        let q = json!(s.state.model);
        s.originals
            .insert("external.res".into(), Arc::new(wrong.into_bytes()));
        assert!(s.command("@update external.res").is_err());
        assert_eq!(json!(s.state.model), q);
        assert!(s.undo.is_empty());
    }
    s.originals
        .insert("external.res".into(), Arc::new(new.into_bytes()));
    s.command("@update external.res -xyz")?;
    assert_eq!(s.state.model.atoms[0].p[0], 0.21);
    assert_eq!(s.state.model.atoms[0].occ, 0.6);
    let before = s.revision;
    let preview = s.command("@update external.res -preview")?.payload;
    assert_eq!(s.revision, before);
    assert_eq!(preview["global"], json!(["FVAR"]));
    s.command("@update external.res")?;
    let m = &s.state.model;
    assert_eq!(m.fvar[1], 0.42);
    assert_eq!(m.atoms[0].occ, 0.42);
    assert!((m.atoms[1].occ - 0.58).abs() < 1e-12);
    let m = io::read("round.res", &io::write(m, "res")?)?;
    assert_eq!(m.atoms[1].sof, Some(-21.));
    Ok(())
}

#[test]
fn return_parameters_from_cif_and_project_files() -> Result<()> {
    let mut s = Session::example()?;
    let mut m = s.state.model.clone();
    m.atoms[0].p.y += 0.04;
    let cif = io::write(&m, "cif")?;
    s.originals
        .insert("relative.cif".into(), Arc::new(cif.into_bytes()));
    s.command("@update relative.cif")?;
    assert!((s.state.model.atoms[0].p.y - m.atoms[0].p.y).abs() < 1e-6);
    let mut q = Session::example()?;
    q.originals
        .insert("test.ariadne".into(), Arc::new(project::serialize(&s)?));
    q.command("@update test.ariadne")?;
    assert_eq!(json!(q.state.model.atoms), json!(s.state.model.atoms));
    let mut bad = m.clone();
    bad.atoms[1].el = "Zn".into();
    let structure = ariadne_studio::engine::pro::structure(&bad, &json!({}), &[]);
    s.originals.insert(
        "incorrect.json".into(),
        Arc::new(json!({"structure":structure}).to_string().into_bytes()),
    );
    assert!(s.command("UpdateJSON incorrect.json").is_err());
    Ok(())
}

#[test]
#[ignore = "requires installed Ariadne Pro"]
fn pro_response_json_retains_fitted_coordinates_and_tensor_units() -> Result<()> {
    use ariadne_studio::{engine::Run, jobs::Job};
    let mut s = Session::example()?;
    let dir = tempfile::tempdir()?;
    let req = Run {
        action: "refine".into(),
        engine: "ariadne-pro".into(),
        options: json!({"cycles":5}),
    };
    let job = Job::start(
        &Config::default(),
        req,
        &s,
        "doc",
        dir.path().to_path_buf(),
        false,
    )?;
    let fit = job.outcome()?;
    let expected = fit.model.as_ref().unwrap();
    s.originals
        .insert("response.json".into(), Arc::new(job.file("response.json")?));
    let v = s.command("UpdateJSON response.json")?.payload;
    assert_eq!(v["recorded"]["residual"], json!([-0.377, 0.635]));
    assert_ne!(v["baseline"]["residual"], v["recorded"]["residual"]);
    assert!(v["evaluation"]["residual"][1].is_number());
    for a in s.state.model.atoms.iter().filter(|a| !a.is_q()) {
        let b = expected.atoms.iter().find(|q| q.key() == a.key()).unwrap();
        assert!((a.p - b.p).norm() < 1e-10);
        assert!((a.u_cart(&s.state.model.cell) - b.u_cart(&expected.cell)).norm() < 1e-8);
    }
    assert_eq!(expected.xyz_cov, s.state.model.xyz_cov);
    Ok(())
}
