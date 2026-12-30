use anyhow::Result;
use ariadne_studio::{edit::Session, engine::Config, project, quality::agreement, service::Studio};
use serde_json::{Value, json};
fn eq(a: &Value, b: &Value) {
    let a = a.as_f64().unwrap();
    let b = b.as_f64().unwrap();
    assert!((a - b).abs() < 1e-9 * b.abs().max(1.), "{a} vs {b}")
}
fn check_engine(engine: &str) -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        dir.path().into(),
        true,
    )?;
    let input = app.call(
        "run",
        &json!({"engine":engine,"action":"refine","options":{"cycles":8},"wait":true}),
    )?;
    let j = &input["result"];
    assert_eq!(j["status"], "succeeded", "{}", j["error"]);
    let id = j["id"].clone();
    let metrics = &j["model"]["metrics"];
    let trace = &metrics["trace"];
    let sequence = trace["rows"].as_array().unwrap();
    assert_eq!(sequence[0]["stage"], "initial");
    assert!(sequence.len() > 2);
    // A run may finish before the first UI poll. Read the actual event
    // stream as well, checking every reported observation and accepted point.
    let events = std::fs::read_to_string(
        std::path::Path::new(j["directory"].as_str().unwrap()).join("progress.jsonl"),
    )?;
    let points = events
        .lines()
        .map(serde_json::from_str::<Value>)
        .collect::<Result<Vec<_>, _>>()?;
    assert_eq!(points.len(), sequence.len());
    for (p, row) in points.iter().zip(sequence) {
        for k in ["stage", "step"] {
            assert_eq!(p[k], row[k])
        }
        for k in ["wr2", "gof", "r1_all", "r1_gt", "chi_squared"] {
            eq(&p[k], &row[k])
        }
    }
    let status = app.call("job-progress", &json!({"id":id}))?;
    assert_eq!(status["result"]["status"], "succeeded");
    assert!(status["result"]["model"].is_null());
    assert!(status["result"]["progress"].is_null());
    let last = sequence.last().unwrap();
    for k in ["wr2", "gof", "chi_squared", "r1_all", "shift", "mean_shift"] {
        eq(&last[k], &metrics[k])
    }
    eq(&last["r1_gt"], &metrics["r1"]);
    assert_eq!(last["shift_parameter"], metrics["shift_parameter"]);
    assert!(sequence[0]["shift"].is_null());
    let df = metrics["reflections"].as_f64().unwrap() - metrics["parameters"].as_f64().unwrap();
    for r in sequence {
        eq(
            &json!((r["chi_squared"].as_f64().unwrap() / df).sqrt()),
            &r["gof"],
        );
    }
    if engine == "ariadne-pro" {
        let mut changes = 0;
        for pair in sequence.windows(2) {
            let (a, b) = (&pair[0], &pair[1]);
            if b["stage"] == "weights" {
                changes += 1;
                eq(&a["r1_all"], &b["r1_all"]);
                assert_eq!(b["step"], 0);
                assert!(b["shift"].is_null());
            } else {
                assert!(
                    b["chi_squared"].as_f64().unwrap() <= a["chi_squared"].as_f64().unwrap() + 1e-9
                );
                assert!(b["evaluations"].as_u64() > a["evaluations"].as_u64());
            }
        }
        assert!(changes > 0)
    }
    let args = json!({"preview_id":id,"size":5000,"points":true});
    let q = app.call("refinement-residuals", &args)?["result"].clone();
    assert_eq!(q["exact"], true, "{}", j["notes"]);
    assert_eq!(q["merged"], true);
    let total = &q["total"];
    assert_eq!(total["n"], 4897);
    assert_eq!(q["points"].as_array().unwrap().len(), 4897);
    for key in ["r1", "r1_all", "wr2", "chi_squared", "sigma_rmse"] {
        eq(&total[key], &j["model"]["metrics"][key]);
    }
    let rows = q["rows"].as_array().unwrap();
    let mut sum = 0.;
    let mut norm = 0.;
    let mut prev = f64::INFINITY;
    for r in rows {
        let get = |k: &str| r[k].as_f64().unwrap();
        let err = get("i") - get("ic");
        let x = err * get("weight").sqrt();
        assert!(x.abs() <= prev);
        prev = x.abs();
        eq(&json!(x), &r["weighted"]);
        eq(&json!(err / get("sigma")), &r["standard"]);
        sum += x * x;
        norm += get("weight") * get("i").powi(2);
    }
    eq(&json!((sum / norm).sqrt()), &total["wr2"]);
    for array in ["shells", "amplitudes"] {
        let bins = q[array].as_array().unwrap();
        assert_eq!(
            bins.iter().map(|r| r["n"].as_u64().unwrap()).sum::<u64>(),
            4897
        );
        eq(
            &json!(
                bins.iter()
                    .map(|r| r["share"].as_f64().unwrap())
                    .sum::<f64>()
            ),
            &json!(1.),
        );
    }
    let index = rows[0]["index"].clone();
    let top = json!({"preview_id":id,"index":index});
    let found = app.call("refinement-residuals", &top)?["result"].clone();
    assert_eq!(found["row"], rows[0]);
    let raw = found["originals"].as_array().unwrap();
    assert!(!raw.is_empty());
    for r in raw {
        let k = r["index"].as_u64().unwrap() - 1;
        let orig = &app.session.state.data()?.rows[k as usize];
        assert_eq!(json!(orig.h), r["hkl"]);
        assert_eq!(orig.i, r["i"].as_f64().unwrap());
    }
    eprintln!(
        "{engine}: {total}; largest weighted discrepancy {} raw={raw:?}",
        rows[0]
    );
    app.call("apply", &json!({"id":id}))?;
    let default = app.session.command("查看异常反射")?.payload;
    assert_eq!(default["total"], *total);
    assert_eq!(default["exact"], true);
    let mut s = project::restore(&project::serialize(&app.session)?)?;
    for command in ["refcycles", "查看收敛过程", "refstats -cycles"] {
        let record = s.command(command)?.payload;
        assert_eq!(record["view"], "cycles");
        assert_eq!(record["metrics"]["trace"], *trace);
    }
    let controls = &metrics["fit_parameters"];
    let rows = controls["shifts"].as_array().unwrap();
    let archive = project::Bundle::unpack(&ariadne_studio::report::export(&s, "tables")?)?;
    assert_eq!(
        std::str::from_utf8(&archive["Independent-parameters.csv"])?
            .lines()
            .count(),
        rows.len() + 1
    );
    assert!(
        archive
            .keys()
            .any(|k| k.ends_with("Global-refinement-parameters.csv"))
    );
    assert_eq!(rows.len(), metrics["parameters"].as_u64().unwrap() as usize);
    let mut peak = 0.0_f64;
    let mut sum = 0.;
    for row in rows {
        let z = row["delta"].as_f64().unwrap() / row["su"].as_f64().unwrap();
        eq(&json!(z), &row["shift_su"]);
        peak = peak.max(z.abs());
        sum += z.abs();
    }
    eq(&json!(peak), &metrics["shift"]);
    eq(&json!(sum / rows.len() as f64), &metrics["mean_shift"]);
    let term = |key: &str| {
        controls["terms"]
            .as_array()
            .unwrap()
            .iter()
            .find(|x| x["name"] == key)
            .unwrap()
    };
    let amplitude = term("OSF")["value"].as_f64().unwrap();
    eq(&json!(amplitude.powi(2)), &term("k")["value"]);
    eq(
        &json!(term("OSF")["su"].as_f64().unwrap() * 2. * amplitude),
        &term("k")["su"],
    );
    assert_eq!(controls["weighting"], "WGHT 0.0376 0.5799");
    for cmd in ["refparams", "查看精修参数", "refstats -params"] {
        let answer = s.command(cmd)?.payload;
        assert_eq!(answer["view"], "parameters");
        assert_eq!(&answer["metrics"]["fit_parameters"], controls);
    }
    let other = s.command("outliers 3 -sigma")?.payload;
    assert_eq!(other["exact"], true);
    assert!(
        other["rows"]
            .as_array()
            .unwrap()
            .iter()
            .all(|r| r["weighted"].as_f64().unwrap().abs() >= 3.)
    );
    assert_eq!(other["total"], *total);
    let filter = json!({"shell":2,"size":1,"start":1});
    let subset = agreement::readout(&s.state, &filter)?;
    assert_eq!(subset["selected"]["n"], q["shells"][1]["n"]);
    eq(
        &subset["selected"]["chi_squared"],
        &q["shells"][1]["chi_squared"],
    );
    assert_eq!(subset["rows"][0]["shell"], 2);
    s.command("WGHT 0.09 0.3")?;
    assert!(s.state.agreement.is_none());
    assert!(s.command("refcycles").is_err());
    assert!(s.state.model.metrics.fit_parameters.is_none());
    assert_eq!(
        s.command("refhistory")?.payload["records"][1]["metrics"]["fit_parameters"],
        *controls
    );
    assert_eq!(
        s.command("refhistory")?.payload["records"][1]["metrics"]["trace"],
        *trace
    );
    assert_eq!(s.command("outliers")?.payload["exact"], false);
    s.command("undo")?;
    assert_eq!(s.command("outliers")?.payload, default);
    assert_eq!(s.command("outliers -calc")?.payload["exact"], false);
    app.session.command("hkledit 1 789 0.1")?;
    assert_eq!(app.call("refinement-residuals", &top)?["result"], found);
    Ok(())
}

#[test]
fn rust_fit_weights_and_resolution_partitions_match_report() -> Result<()> {
    check_engine("rust")
}

#[test]
#[ignore = "requires installed Ariadne Pro"]
fn pro_frozen_weights_match_report() -> Result<()> {
    check_engine("ariadne-pro")
}

#[test]
fn raw_backlinks_for_merg_and_signed_domains() -> Result<()> {
    let mut s = Session::example()?;
    for mode in [0, 1, 2, 3, 4] {
        s.command(&format!("MERG {mode}"))?;
        let row = agreement::readout(&s.state, &json!({"index":25}))?;
        assert_eq!(row["merged"], mode >= 2);
        assert!(row["originals"][0]["source_row"].is_number());
        if mode < 2 {
            assert_eq!(row["originals"].as_array().unwrap().len(), 1);
            assert_eq!(row["originals"][0]["i"], row["row"]["i"]);
        }
    }
    s.command("MERG 2 >> TWIN -1 0 0 0 -1 0 0 0 -1 2 >> BASF 0.25")?;
    s.command("hklf5")?;
    let row = agreement::readout(&s.state, &json!({"index":2}))?;
    let originals = &row["originals"];
    assert_eq!(originals.as_array().unwrap().len(), 2);
    assert_eq!(originals[0]["batch"], -2);
    assert_eq!(originals[1]["batch"], 1);
    assert_eq!(row["row"]["i"], originals[1]["i"]);
    assert_eq!(row["overlap"], true);
    Ok(())
}
