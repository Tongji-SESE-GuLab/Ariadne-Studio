use anyhow::Result;
use ariadne_studio::{adp, crystal::*, edit::Session, engine::Config, project, service::Studio};
use serde_json::{Value, json};

#[test]
fn physical_probability_and_cartesian_axes() -> Result<()> {
    for (p, k) in [
        (50., 1.5381722544550522),
        (90., 2.5002777108094065),
        (95., 2.7954834829151074),
        (99., 3.3682141752187276),
    ] {
        assert!((adp::factor(p) - k).abs() < 1e-12);
    }
    let mut s = Session::example()?;
    s.command("style auto 90 >> adpaxes selected >> adprings off")?;
    let rows = s.command("adpinfo all")?.payload;
    assert_eq!(rows.as_array().unwrap().len(), 49);
    for row in rows.as_array().unwrap() {
        let i = row["site"].as_u64().unwrap() as usize;
        let axes: M = serde_json::from_value(row["principal_axes"].clone())?;
        let semi: V = serde_json::from_value(row["semiaxes"].clone())?;
        assert!(semi.x >= semi.y && semi.y >= semi.z);
        let reconstruct = axes
            * M::from_diagonal(&semi.map(|r| (r / 2.5002777108094065).powi(2)))
            * axes.transpose();
        let m = &s.state.model;
        assert!((reconstruct - m.atoms[i].u_cart(&m.cell)).norm() < 1e-12);
        assert!((reconstruct.trace() / 3. - m.atoms[i].u).abs() < 1e-12);
    }
    assert_eq!(
        rows[0]["Uij"],
        json!([0.01565, 0.01883, 0.01150, 0.00174, -0.00034, -0.00482])
    );
    let a = &mut s.state.model.atoms[0];
    a.aniso = Some([0.1, 0.03, -0.01, 0., 0., 0.]);
    let row = s.command("adpinfo CO")?.payload;
    assert_eq!(row[0]["npd"], true);
    assert!(row[0]["rms"][2].is_null() && row[0]["semiaxes"].is_null());
    assert!(row[0]["eigenvalues"][2].as_f64().unwrap() < 0.);
    Ok(())
}
#[test]
fn reusable_display_preferences_and_saved_projects() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        dir.path().to_path_buf(),
        true,
    )?;
    let initial = app.call("state", &Value::Null)?["result"]["view"].clone();
    assert_eq!(initial["style"], "auto");
    assert_eq!(initial["ellipsoid"], 50.);
    app.call(
        "command",
        &json!({"line":"hide $H >> sel CO >> color C11 #888888"}),
    )?;
    let revision = app.session.revision;
    let source = project::serialize(&app.session)?;
    let p = json!({"colors":{"C":"#acacac","N":"#708ba4"},"finish":"matte","ellipsoid":67.,"adp_axes":"selected","element_scale":{"O":1.1}});
    let r = app.call("appearance", &json!({"settings":p,"save_default":true}))?;
    assert_eq!(r["state"]["view"]["colors"]["C11"], "#888888");
    assert_eq!(r["state"]["view"]["finish"], "matte");
    assert_eq!(app.session.revision, revision);
    for invalid in [
        json!({"ellipsoid":100.}),
        json!({"colors":{"C":"#bad'css"}}),
        json!({"hidden":[0]}),
        json!({"element_scale":{"C":0.}}),
    ] {
        assert!(
            app.call(
                "appearance",
                &json!({"settings":invalid,"save_default":true})
            )
            .is_err()
        );
        assert_eq!(app.call("state", &Value::Null)?["result"], r["state"]);
    }
    app.new_document(Session::example()?)?;
    let v = app.call("state", &Value::Null)?["result"]["view"].clone();
    for (k, x) in p.as_object().unwrap() {
        assert_eq!(v[k], *x)
    }
    assert_eq!(v["hidden"], json!([]));
    app.new_document(project::restore(&source)?)?;
    assert_eq!(app.session.state.view.finish, "satin");
    assert_eq!(app.session.state.view.hidden.len(), 16);
    app.call("appearance", &json!({"reset":true,"save_default":true}))?;
    app.new_document(Session::example()?)?;
    assert_eq!(app.call("state", &Value::Null)?["result"]["view"], initial);
    Ok(())
}
