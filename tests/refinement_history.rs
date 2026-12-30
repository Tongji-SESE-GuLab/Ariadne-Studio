use anyhow::Result;
use ariadne_studio::{
    edit::Session,
    engine::{Config, Run},
    jobs::Job,
    project,
    service::Studio,
};
use serde_json::{Value, json};
use std::path::Path;

fn fit(s: &mut Session, path: &Path, n: u64) -> Result<u64> {
    let run = Run {
        engine: "rust".into(),
        action: "refine".into(),
        options: json!({"cycles":n}),
    };
    let size = s.refinements.len();
    let mut job = Job::start(&Config::default(), run, s, "case", path.into(), false)?;
    assert_eq!(size, s.refinements.len());
    let info = job.info(true);
    let expected = info["model"]["metrics"].clone();
    job.apply(s, "case", None)?;
    let id = s.revision;
    assert_eq!(s.state.lineage.exact(), Some(id));
    let row = s.refinements.last().unwrap();
    assert_eq!(row.revision, id);
    assert_eq!(json!(row.metrics), expected);
    assert_eq!(row.status, info["refinement"]["state"]);
    assert!(job.apply(s, "case", None).is_err());
    Ok(id)
}
#[test]
fn fitted_versions_branch_after_undo_and_recover_exact_model_and_data() -> Result<()> {
    let mut s = Session::example()?;
    let dir = tempfile::tempdir()?;
    let first = fit(&mut s, dir.path(), 5)?;
    let initial = s.command("查看精修历史")?.payload;
    assert_eq!(initial["records"].as_array().unwrap().len(), 2);
    assert_eq!(
        initial["records"][0]["metrics"]["residual"],
        json!([-0.377, 0.635])
    );
    assert_eq!(
        initial["records"][0]["metrics"]["r_int"],
        initial["records"][1]["metrics"]["r_int"]
    );
    let original = s.state.model.clone();
    let hkl = s.state.data()?.rows[0].i;
    s.command("WGHT 0.07 0.4")?;
    assert_eq!(s.state.lineage.exact(), None);
    let second = fit(&mut s, dir.path(), 3)?;
    assert_eq!(s.refinements[2].parent, Some(first));
    assert_ne!(s.refinements[2].weighting, s.refinements[1].weighting);
    assert_eq!(s.refinements[2].series, s.refinements[1].series);
    s.command("undo")?;
    s.command("undo")?;
    assert_eq!(s.state.lineage.exact(), Some(first));
    s.command("hkledit 1 789 2")?;
    let third = fit(&mut s, dir.path(), 0)?;
    let run = s.command("refstats -history")?.payload;
    assert_eq!(run["current"], third);
    assert_eq!(run["records"][3]["parent"], first);
    assert_eq!(run["records"][3]["status"], "evaluation");
    assert_eq!(
        run["records"][3]["metrics"]["trace"]["rows"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_ne!(run["records"][3]["series"], run["records"][1]["series"]);
    assert!(
        !run["available"]
            .as_array()
            .unwrap()
            .contains(&json!(second))
    );
    let mut s = project::restore(&project::serialize(&s)?)?;
    assert_eq!(s.command("refhistory")?.payload, run);
    assert!(s.command(&format!("refhistory restore {second}")).is_err());
    assert_eq!(s.state.data()?.rows[0].i, 789.);
    s.command(&format!("refhistory restore {first}"))?;
    assert_eq!(s.state.data()?.rows[0].i, hkl);
    assert_eq!(s.state.lineage.exact(), Some(first));
    assert_eq!(s.state.lineage.series, s.refinements[1].series);
    assert_eq!(json!(s.state.model.metrics), json!(original.metrics));
    assert_eq!(json!(s.state.model.atoms), json!(original.atoms));
    s.command("undo")?;
    assert_eq!(s.state.lineage.exact(), Some(third));
    assert_eq!(s.state.data()?.rows[0].i, 789.);
    s.command("redo")?;
    let mut studio = Studio::new(s, Config::default(), dir.path().into(), true)?;
    let v = studio.call("refinement-history", &Value::Null)?;
    assert_eq!(v["result"]["current"], first);
    assert_eq!(v["result"]["records"], run["records"]);
    assert!(
        studio
            .call("refinement-history", &json!({"revision":1}))
            .is_err()
    );
    Ok(())
}

#[test]
fn changing_hkl_selection_keeps_an_explicit_break_in_the_series() -> Result<()> {
    let mut s = Session::example()?;
    let dir = tempfile::tempdir()?;
    fit(&mut s, dir.path(), 0)?;
    let series = s.state.lineage.series;
    s.command("sel CO >> labels on")?;
    assert_eq!(s.state.lineage.series, series);
    s.command("omit 1 0 0")?;
    assert_ne!(s.state.lineage.series, series);
    fit(&mut s, dir.path(), 0)?;
    let a = s.refinements.last().unwrap();
    assert_eq!(a.omitted, 1);
    assert_ne!(a.series, series);
    assert!(a.metrics.reflections.unwrap() < 4897);
    let mut broken = s.clone();
    broken.refinements.last_mut().unwrap().parent = Some(100000);
    assert!(project::restore(&project::serialize(&broken)?).is_err());
    Ok(())
}

#[test]
fn preview_grids_keep_submitted_reflections_and_do_not_replace_the_active_map() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        dir.path().into(),
        true,
    )?;
    let run = json!({"engine":"rust","action":"refine","options":{"cycles":4},"wait":true});
    let job = app.call("run", &run)?["result"].clone();
    let id = &job["id"];
    assert_eq!(job["can_map"], true);
    let quality = json!({"preview_id":id});
    let summary = app.call("refinement-summary", &quality)?["result"].clone();
    assert_eq!(summary["metrics"], job["model"]["metrics"]);
    assert_eq!(summary["preview_id"], *id);
    let group = &summary["stats"]["rint_groups"][0];
    let orbit = json!({"preview_id":id,"equivalent":true,"merge_only":true,"hkl":group["hkl"]});
    let rows = app.call("reflections", &orbit)?["result"].clone();
    assert_eq!(rows["count"], group["n"]);
    assert!(rows["count"].as_u64().unwrap() > 1);
    let shell = json!({"preview_id":id,"shell":10});
    let high = app.call("reflections", &shell)?;
    assert_eq!(
        high["result"]["count"],
        summary["stats"]["shells"][9]["merge_count"]
    );
    let before = app.call("changes", &Value::Null)?;
    assert!(app.session.grid.is_none());
    let query = json!({"id":id,"difference":true});
    let a = app.call("preview", &query)?["result"].clone();
    assert_eq!(a["preview_id"], *id);
    assert_eq!(a["grid"]["kind"], "difference");
    assert_eq!(a["grid"]["sigma"], job["model"]["metrics"]["residual_rms"]);
    assert_eq!(
        a["grid"]["info"]["extrema"],
        job["model"]["metrics"]["residual_sites"]
    );
    assert_eq!(before, app.call("changes", &Value::Null)?);
    assert!(app.session.grid.is_none());
    let mesh =
        json!({"preview_id":id,"format":"surface","level":0.33,"bounds":[0.1,0.4,0.3,0.6,0.2,0.5]});
    let first = app.download(&mesh)?;
    assert!(!first.is_empty());
    assert_eq!(first.len() % 24, 0);
    assert!(
        app.download(&json!({"format":"surface","level":0.33}))
            .is_err()
    );
    app.session.command("SHEL 10 1.1")?;
    let changed = app.call("refinement-summary", &Value::Null)?["result"].clone();
    assert_ne!(changed["stats"]["r_int"], summary["stats"]["r_int"]);
    app.session
        .command(&format!("hkledit {} 30 2", rows["rows"][0]["index"]))?;
    assert_eq!(app.call("reflections", &orbit)?["result"], rows);
    assert_eq!(app.call("reflections", &shell)?, high);
    let other = app.call("run", &run)?["result"].clone();
    let b = app.call("preview", &json!({"id":other["id"],"difference":true}))?;
    assert_ne!(a["grid"]["sigma"], b["result"]["grid"]["sigma"]);
    app.open_document(Session::example()?)?;
    app.session.command("map fc -r=0.3")?;
    let original = app.session.grid.clone().unwrap();
    assert_eq!(first, app.download(&mesh)?);
    assert_eq!(app.call("preview", &query)?["result"], a);
    assert_eq!(app.call("refinement-summary", &quality)?["result"], summary);
    assert!(
        app.call("refinement-summary", &json!({"preview_id":"missing"}))
            .is_err()
    );
    assert!(
        app.call("reflections", &json!({"preview_id":null}))
            .is_err()
    );
    assert!(std::sync::Arc::ptr_eq(
        &original,
        app.session.grid.as_ref().unwrap()
    ));
    assert!(
        app.download(&json!({"preview_id":"missing","format":"surface","level":0.33}))
            .is_err()
    );
    assert!(app.call("apply", &json!({"id":id})).is_err());
    Ok(())
}
