use anyhow::Result;
use ariadne_studio::{
    crystal::{Metrics, V},
    edit::Session,
    engine::{Config, Run},
    io,
    jobs::Job,
    project, quality,
    reflections::{Data, Reflection},
    report,
};
use serde_json::{Value, json};
fn close(value: &Value, expected: f64, tolerance: f64) {
    assert!(
        (value.as_f64().unwrap() - expected).abs() < tolerance,
        "{value} != {expected}"
    );
}

#[test]
fn intensity_statistics_use_equivalent_groups_and_omit_singletons() -> Result<()> {
    let mut m = Session::example()?.state.model;
    let make = |k, i| Reflection::new([k, 1, 0], i, 1.);
    let mut ignored = make(1, 500.);
    ignored.excluded = true;
    let mut data = Data {
        rows: vec![
            make(1, 10.),
            make(1, 14.),
            make(2, 8.),
            make(2, 9.),
            make(2, 13.),
            make(3, 1000.),
            ignored,
        ],
        format: 4,
        ..Data::default()
    };
    let v = data.stats(&m, false)?;
    assert_eq!(v["unique"], 3);
    assert_eq!(v["multiple"], 2);
    close(&v["r_int"], 10. / 54., 1e-12);
    close(&v["r_pim"], (4. + 6. / 2f64.sqrt()) / 54., 1e-12);
    close(
        &v["r_meas"],
        (4. * 2f64.sqrt() + 6. * 1.5f64.sqrt()) / 54.,
        1e-12,
    );
    close(
        &v["r_sigma"],
        (1. + 1. / 2f64.sqrt() + 1. / 3f64.sqrt()) / 1022.,
        1e-12,
    );
    data.rows = vec![make(1, 8.), make(2, 10.)];
    m.metrics = Metrics::default();
    quality::populate_data(&mut m, &data)?;
    assert_eq!(m.metrics.r_int, None);
    assert!(m.metrics.r_sigma.is_some());
    data.format = 5;
    m.metrics = Metrics::default();
    quality::populate_data(&mut m, &data)?;
    assert!(m.metrics.r_int.is_none() && m.metrics.r_sigma.is_none());
    Ok(())
}

#[test]
fn readout_preserves_saved_density_and_recalculation_is_non_destructive() -> Result<()> {
    let mut s = Session::example()?;
    let old = json!(s.state.model.metrics);
    let revision = s.revision;
    let q = s.command("查看精修结果")?.payload;
    let m = &q["metrics"];
    assert_eq!(m["residual"], json!([-0.377, 0.635]));
    assert_eq!(m["residual_rms"], 0.069);
    assert_eq!(m["parameters"], 300);
    assert_eq!(m["reflections"], 4897);
    assert_eq!(m["observed"], 4121);
    assert_eq!(m["restraints"], 0);
    assert_eq!(m["measured"], 11963);
    assert_eq!(m["npd"], 0);
    close(&m["r_int"], 0.0289532291, 1e-9);
    close(&m["r_sigma"], 0.0333679254, 1e-9);
    assert!(q["derived"].as_array().unwrap().contains(&json!("wr2")));
    let t = s.command("refstats -calc")?.payload;
    assert_eq!(t["calculated"], true);
    assert!(t["metrics"]["residual"][1].as_f64().unwrap() > 0.66);
    assert!(t["metrics"]["residual"][0].as_f64().unwrap() < -0.35);
    assert_eq!(s.revision, revision);
    assert_eq!(json!(s.state.model.metrics), old);
    let g = s.command("map diff -result")?.payload;
    for (index, sign) in [(0, -1.), (1, 1.)] {
        let p = g["peaks"]
            .as_array()
            .unwrap()
            .iter()
            .find(|p| p["value"].as_f64().unwrap() * sign > 0.)
            .unwrap();
        assert_eq!(p["value"], t["metrics"]["residual"][index]);
        assert_eq!(
            g["info"]["extrema"][index],
            t["metrics"]["residual_sites"][index]
        );
    }
    for cmd in ["Rint", "Max peak", "Min hole", "查看Rint"] {
        assert_eq!(s.command(cmd)?.payload["metrics"], *m);
    }
    Ok(())
}

#[test]
fn symmetry_mate_of_the_peak_is_projected_to_the_asu_site() -> Result<()> {
    let m = Session::example()?.state.model;
    let a = m.atoms.iter().find(|a| a.key() == "C11").unwrap();
    let p = a.p + V::new(0.011, -0.013, 0.003);
    let q = -p + V::new(4., -3., 1.);
    let r = quality::near(&m, q).unwrap();
    assert_eq!(r.near, "C11");
    assert_eq!(r.frac, q);
    assert!((p - r.display_frac.unwrap()).norm() < 1e-12);
    assert!((r.distance - (m.cell.a * (p - a.p)).norm()).abs() < 1e-12);
    Ok(())
}

#[test]
fn only_a_matching_companion_can_supply_missing_shelxl_metrics() -> Result<()> {
    let log = "+ SHELXL - CRYSTAL STRUCTURE REFINEMENT +
11963 Reflections read, of which 0 rejected
4897 Unique reflections, of which 0 suppressed
R(int) = 0.0290 R(sigma) = 0.0369 Friedel opposites merged
wR2 = 0.0819, GooF = S = 1.047, Restrained GooF = 1.047 for all data
R1 = 0.0312 for 4121 Fo > 4sig(Fo) and 0.0410 for all 4897 data
Highest peak 0.63 at 0.2829 0.4569 0.3627
Deepest hole -0.38 at -0.0051 0.7618 0.7188";
    let open = |name: &str, l: &str| {
        Session::open(
            vec![
                (
                    "Co110.res".into(),
                    include_bytes!("../examples/Co110.res").to_vec(),
                ),
                (name.into(), l.as_bytes().to_vec()),
            ],
            None,
        )
    };
    let s = open("Co110.lst", log)?;
    let v = &s.state.model.metrics;
    assert_eq!(v.wr2, Some(0.0819));
    assert_eq!(v.r_int, Some(0.029));
    assert_eq!(v.residual, [Some(-0.377), Some(0.635)]);
    assert_eq!(v.residual_sites[1].as_ref().unwrap().near, "C11");
    assert_eq!(open("another.lst", log)?.state.model.metrics.wr2, None);
    assert_eq!(
        open("Co110.lst", &log.replace("0.0410", "0.1410"))?
            .state
            .model
            .metrics
            .wr2,
        None
    );
    for ext in ["res", "cif"] {
        let text = io::write(&s.state.model, ext)?;
        let m = io::read(ext, &text)?;
        assert_eq!(m.metrics.r_int, v.r_int);
        assert_eq!(m.metrics.r_sigma, v.r_sigma);
        assert_eq!(m.metrics.residual_rms, v.residual_rms);
        assert_eq!(m.metrics.residual, v.residual);
        assert_eq!(m.metrics.observed, v.observed);
    }
    Ok(())
}

#[test]
fn saved_run_baseline_candidate_archives_and_reports_stay_attached() -> Result<()> {
    let mut s = Session::example()?;
    let dir = tempfile::tempdir()?;
    let run = Run {
        engine: "rust".into(),
        action: "refine".into(),
        options: json!({"cycles":8}),
    };
    let mut j = Job::start(&Config::default(), run, &s, "co", dir.path().into(), false)?;
    let before = j.info(true);
    assert_eq!(before["baseline"]["residual"][1], 0.635);
    close(&before["baseline"]["r_int"], 0.0289532291, 1e-9);
    let m = &before["model"]["metrics"];
    let f: Value = serde_json::from_slice(&j.file("quality.json")?)?;
    assert_eq!(&f["metrics"], m);
    assert_eq!(m["observed"], 4143);
    assert_eq!(m["residual_sites"][1]["near"], "C11");
    close(&m["residual"][1], 0.681396, 0.0001);
    close(&m["residual"][0], -0.37512, 0.0001);
    assert!(m["residual_rms"].as_f64().unwrap() > 0.);
    j.apply(&mut s, "co", None)?;
    assert_eq!(before["baseline"], j.info(true)["baseline"]);
    let mut saved = project::restore(&project::serialize(&s)?)?;
    assert_eq!(json!(saved.state.model.metrics), *m);
    let text = report::full_cif(&saved, true)?;
    let v = &io::read("job.cif", &text)?.metrics;
    assert_eq!(v.observed, Some(4143));
    assert_eq!(v.residual, saved.state.model.metrics.residual);
    let html = String::from_utf8(report::export(&saved, "html")?)?;
    for label in [
        "Rint",
        "Rσ",
        "Max peak",
        "Min hole",
        "Δρ RMS",
        "C11",
        "Data / parameters",
    ] {
        assert!(html.contains(label), "{label}")
    }
    saved.command("undo")?;
    assert_eq!(saved.state.model.metrics.residual[1], Some(0.635));
    Ok(())
}

#[test]
fn cif_preserves_both_angles_and_fills_the_missing_fields_from_the_embedded_model() -> Result<()> {
    let res = include_str!("../examples/Co110.res");
    let fields = r#"_diffrn_reflns_av_R_equivalents 0.0316
_diffrn_reflns_av_sigmaI/netI 0.046
_diffrn_measured_fraction_theta_max 0.962
_diffrn_reflns_theta_max 30.42
_diffrn_measured_fraction_theta_full 0.999
_diffrn_reflns_theta_full 25.0
_reflns_threshold_expression 'I > 3\s(I)'
_refine_ls_wR_factor_gt 0.0783
_refine_diff_density_min -0.388
_refine_ls_shift/esd_max 0.024
"#;
    for header in ["data_inner\n".to_owned(), {
        let mut s = Session::example()?;
        s.state.model.metrics = Metrics::default();
        io::write(&s.state.model, "cif")?
    }] {
        let cif = format!("{header}\n{fields}_shelx_res_file\n;\n{res}\n;\n");
        let m = io::read("z.cif", &cif)?;
        for ext in ["cif", "res"] {
            let round = io::read(ext, &io::write(&m, ext)?)?;
            let x = round.metrics;
            assert_eq!(x.r_int, Some(0.0316));
            assert_eq!(x.r_sigma, Some(0.046));
            assert_eq!(x.completeness, Some(0.962));
            assert_eq!(x.completeness_full, Some(0.999));
            assert_eq!(x.theta_full, Some(25.));
            assert_eq!(x.theta_max, Some(30.42));
            assert_eq!(x.shift, Some(0.024));
            assert_eq!(x.threshold.as_deref(), Some(r"I > 3\s(I)"));
            assert_eq!(x.wr2_gt, Some(0.0783));
            assert_eq!(x.residual, [Some(-0.388), Some(0.635)]);
            assert_eq!(x.r1, Some(0.0312));
        }
    }
    Ok(())
}

#[test]
fn partial_difference_density_keeps_recorded_extrema_and_only_computes_omissions() -> Result<()> {
    let mut s = Session::example()?;
    s.state.model.metrics = Metrics {
        residual: [None, Some(0.72)],
        residual_source: Some("CIF".into()),
        ..Default::default()
    };
    let result = quality::readout(&s.state, false)?;
    assert_eq!(result["metrics"]["residual"][1], 0.72);
    assert!(
        result["metrics"]["residual"][0]
            .as_f64()
            .is_some_and(|x| x < -0.35)
    );
    assert!(result["metrics"]["residual_sites"][1].is_null());
    assert!(result["metrics"]["residual_sites"][0]["distance"].is_number());
    let d = result["derived"].as_array().unwrap();
    assert!(
        d.contains(&json!("hole"))
            && d.contains(&json!("residual_rms"))
            && !d.contains(&json!("peak"))
    );
    assert!(
        result["metrics"]["residual_source"]
            .as_str()
            .unwrap()
            .starts_with("CIF")
    );
    assert_eq!(s.state.model.metrics.residual, [None, Some(0.72)]);
    Ok(())
}

#[test]
fn log_and_data_can_be_added_to_the_same_res_in_either_order() -> Result<()> {
    let res = include_bytes!("../examples/Co110.res");
    let log=b"+ SHELXL - CRYSTAL STRUCTURE REFINEMENT +\nR(int) = 0.0290 R(sigma) = 0.0369\nR1 = 0.0312 for 4121 Fo > 4sig(Fo) and 0.0410 for all 4897 data\n";
    for first_log in [true, false] {
        let mut s = Session::open(vec![("Co110.res".into(), res.to_vec())], None)?;
        if first_log {
            s.attach("co110.lst", log.to_vec())?;
        }
        s.attach(
            "Co110.hkl",
            include_bytes!("../examples/Co110.hkl").to_vec(),
        )?;
        if !first_log {
            s.attach("co110.lst", log.to_vec())?;
        }
        assert_eq!(s.state.model.metrics.r_sigma, Some(0.0369));
        assert_eq!(s.state.model.metrics.r_int, Some(0.0290));
        assert_eq!(s.state.model.metrics.residual, [Some(-0.377), Some(0.635)]);
        s.attach("Co110.hkl", b"   1   0   0   12.00    1.00\n".to_vec())?;
        assert!(s.state.model.metrics.r1.is_none());
        s.command("undo")?;
        assert_eq!(s.state.model.metrics.r_int, Some(0.0290));
    }
    Ok(())
}

#[test]
fn phased_fcf_alone_supports_difference_statistics() -> Result<()> {
    let mut s = Session::example()?;
    let f = ariadne_studio::scattering::eval(&s.state.model, s.state.data()?, true)?;
    let fcf = ariadne_studio::scattering::fcf(&s.state.model, &f);
    s.state.data = None;
    s.state.model.atoms.clear();
    s.state.model.metrics = Metrics::default();
    s.attach("Co110.fcf", fcf.into_bytes())?;
    let result = quality::readout(&s.state, false)?;
    assert_eq!(result["map_kind"], "fcf");
    assert_eq!(result["metrics"]["r_int"], Value::Null);
    assert!(
        result["metrics"]["residual"][1]
            .as_f64()
            .is_some_and(|x| x > 0.6)
    );
    assert!(
        result["metrics"]["residual"][0]
            .as_f64()
            .is_some_and(|x| x < -0.3)
    );
    Ok(())
}

#[test]
fn inline_shelx_quality_records_are_recognized() -> Result<()> {
    let m = io::read(
        "z.res",
        "CELL 0.71 9 9 9 90 90 90\nLATT -1\nSFAC C\nUNIT 1\nHKLF 4\nEND\nREM R(int) = 0.0339, R(sigma) = 0.0411\nREM wR2 = 0.0478, GooF = S = 1.01, Restrained GooF = 1.022 for all data\nREM Max peak = 1.74\nREM Min hole = -0.391\n",
    )?;
    let v = m.metrics;
    assert_eq!(v.r_int, Some(0.0339));
    assert_eq!(v.r_sigma, Some(0.0411));
    assert_eq!(v.gof_restrained, Some(1.022));
    assert_eq!(v.residual, [Some(-0.391), Some(1.74)]);
    Ok(())
}

#[test]
fn repeated_groups_are_ranked_by_absolute_contribution_and_cc_requires_variance() -> Result<()> {
    let m = Session::example()?.state.model;
    let make = |k, i| Reflection::new([k, 1, 0], i, 1.);
    let mut d = Data {
        format: 4,
        rows: vec![
            make(1, 8.),
            make(1, 12.),
            make(2, 28.),
            make(2, 22.),
            make(3, 50.),
            make(3, 50.),
            make(4, 90.),
            make(4, 90.),
            make(5, 12345.),
        ],
        ..Data::default()
    };
    let a = d.stats(&m, false)?;
    assert_eq!(a["rint_groups"][0]["hkl"], json!([2, 1, 0]));
    close(&a["rint_groups"][0]["share"], 0.6, 1e-14);
    close(&a["rint_groups"][1]["share"], 0.4, 1e-14);
    assert_eq!(a["multiple"], 4);
    assert!(a["cc_half"].as_f64().is_some_and(|x| x > 0.99 && x < 1.));
    d.rows.reverse();
    assert_eq!(d.stats(&m, false)?["cc_half"], a["cc_half"]);
    for r in &mut d.rows {
        r.i = 5.0
    }
    let equal = d.stats(&m, false)?;
    assert!(equal["cc_half"].is_null());
    assert!(equal["rint_groups"].as_array().unwrap().is_empty());
    assert_eq!(equal["r_int"], 0.);
    Ok(())
}

#[test]
fn shells_and_selected_orbits_drill_back_to_included_observations() -> Result<()> {
    use ariadne_studio::service::Studio;
    let mut s = Session::example()?;
    std::sync::Arc::make_mut(s.state.data.as_mut().unwrap()).rows[10].excluded = true;
    s.state.model.omit.insert([1, 0, 0]);
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(s, Config::default(), dir.path().into(), false)?;
    let summary = app.session.command("分辨率统计")?.payload;
    assert_eq!(summary["view"], "shells");
    let t = &summary["stats"];
    let shells = t["shells"].as_array().unwrap();
    assert_eq!(shells.len(), 10);
    for key in ["merge_count", "unique", "unique_gt", "multiple"] {
        assert_eq!(
            shells.iter().map(|x| x[key].as_u64().unwrap()).sum::<u64>(),
            t[key].as_u64().unwrap()
        );
    }
    for i in 0..2 {
        assert_eq!(
            shells
                .iter()
                .map(|s| s["laue_counts"][i].as_u64().unwrap())
                .sum::<u64>(),
            t["laue_counts"][i].as_u64().unwrap()
        );
    }
    let mut selected = std::collections::BTreeSet::new();
    for (k, b) in shells.iter().enumerate() {
        let data = &app.call("reflections", &json!({"shell":k+1,"size":5000}))?["result"];
        assert_eq!(data["count"], b["merge_count"]);
        for row in data["rows"].as_array().unwrap() {
            assert_eq!(row["absent"], false);
            assert_eq!(row["omitted"], false);
            assert_eq!(row["excluded"], false);
            assert!(selected.insert(row["index"].as_u64().unwrap()));
        }
    }
    assert!(app.call("reflections", &json!({"shell":0})).is_err());
    let groups = app.session.command("哪些反射影响 Rint")?.payload;
    assert_eq!(groups["view"], "groups");
    for q in groups["stats"]["rint_groups"].as_array().unwrap() {
        let data = &app.call(
            "reflections",
            &json!({"hkl":q["hkl"],"equivalent":true,"merge_only":true}),
        )?["result"];
        assert_eq!(data["count"], q["n"]);
        let dev = data["rows"]
            .as_array()
            .unwrap()
            .iter()
            .map(|r| (r["i"].as_f64().unwrap() - q["mean"].as_f64().unwrap()).abs())
            .sum::<f64>();
        close(&q["deviation"], dev, 1e-8);
    }
    Ok(())
}

#[test]
fn premerged_metrics_belong_to_the_data_through_edits_and_refinement() -> Result<()> {
    let mut s = Session::example()?;
    s.command("hklmerge")?;
    assert_eq!(s.state.data()?.rows.len(), 4897);
    let original = s.state.model.metrics.r_int.unwrap();
    assert!((original - 0.0289532291).abs() < 1e-9);
    assert!(s.state.model.metrics.r1.is_none());
    s.command("DFIX 1.97 0.02 CO N21 >> fix xyz CO")?;
    assert_eq!(s.state.model.metrics.r_int, Some(original));
    assert_eq!(s.state.model.metrics.measured, Some(11963));
    let r = s.command("refstats")?.payload;
    assert_eq!(r["stats"]["multiple"], 0);
    assert_eq!(r["metrics"]["r_int"], original);
    assert!(r["metrics"]["residual"][0].is_null());
    let dir = tempfile::tempdir()?;
    let run = Run {
        engine: "rust".into(),
        action: "refine".into(),
        options: json!({"cycles":2}),
    };
    let mut j = Job::start(&Config::default(), run, &s, "co", dir.path().into(), false)?;
    let out = j.outcome()?;
    let m = &out.model.as_ref().unwrap().metrics;
    assert_eq!(m.r_int, Some(original));
    assert_eq!(m.measured, Some(11963));
    assert!(m.residual[1].is_some());
    j.apply(&mut s, "co", None)?;
    assert_eq!(
        s.command("refstats -calc")?.payload["metrics"]["r_int"],
        Value::Null
    );
    assert_eq!(s.state.model.metrics.r_int, Some(original));
    for step in ["omit 1 0 0", "hkledit 1 550 2", "shel 10 1.0"] {
        s.command(step)?;
        assert_eq!(s.state.model.metrics.r_int, None, "{step}");
        assert_eq!(s.state.model.metrics.residual, [None, None]);
        s.command("undo")?;
        assert_eq!(s.state.model.metrics.r_int, Some(original));
    }
    Ok(())
}

#[test]
fn companion_cif_requires_a_single_matching_refinement() -> Result<()> {
    let mut s = Session::example()?;
    s.state.model.metrics.r_int = Some(0.0289);
    s.state.model.metrics.wr2 = Some(0.0824);
    s.state.model.metrics.unique = Some(4897);
    s.state.model.metrics.measured = Some(11963);
    let cif = io::write(&s.state.model, "cif")?;
    let res = include_bytes!("../examples/Co110.res");
    let open = |name: &str, c: &str| {
        Session::open(
            vec![
                ("Co110.res".into(), res.to_vec()),
                (name.into(), c.as_bytes().to_vec()),
            ],
            None,
        )
    };
    assert_eq!(
        open("Co110.cif", &cif)?.state.model.metrics.r_int,
        Some(0.0289)
    );
    assert_eq!(open("foreign.cif", &cif)?.state.model.metrics.r_int, None);
    assert_eq!(
        open("Co110.cif", &cif.replace("0.0312", "0.0422"))?
            .state
            .model
            .metrics
            .r_int,
        None
    );
    assert_eq!(
        open("Co110.cif", &format!("{cif}\n{cif}"))?
            .state
            .model
            .metrics
            .r_int,
        None
    );
    let mut v = Session::open(vec![("Co110.res".into(), res.to_vec())], None)?;
    v.attach("CO110.cif", cif.into_bytes())?;
    s.command("hklmerge")?;
    v.attach("Co110.hkl", s.state.data()?.hkl()?.into_bytes())?;
    assert_eq!(v.state.model.metrics.wr2, Some(0.0824));
    assert_eq!(v.state.model.metrics.residual, [Some(-0.377), Some(0.635)]);
    assert_eq!(v.state.model.metrics.r_int, Some(0.0289));
    let result = v.command("refstats")?.payload;
    assert_eq!(result["metrics"]["measured"], 11963);
    close(&result["metrics"]["redundancy"], 11963. / 4897., 1e-12);
    assert!(result["metrics"]["mean_i_sigma"].is_null());
    assert!(result["metrics"]["merged_i_sigma"].is_number());
    v.attach("Co110.hkl", b"   1   0   0   12.00    1.00\n".to_vec())?;
    assert_eq!(v.state.model.metrics.r_int, None);
    Ok(())
}

#[test]
fn shelxl_globals_correlations_and_cif_su_keep_their_sources() -> Result<()> {
    let mut s = Session::example()?;
    let log = io::listing::parse(
        "case.lst",
        "
 SHELXL-2019/3
 wR2 = 0.0812 before cycle   1 for 4897 data and 300 / 300 parameters
     1     0.43450     0.00054     0.006    OSF
     2     0.87862     0.00681     0.134   FVAR  2
     3     0.15000     0.00120     0.003   BASF  1
 Largest correlation matrix elements
     0.814 x C7B^b / x C7A^a           0.203 U11 C13 / OSF     0.135 U22 N3 / U22 N8
    -0.796 U11 C7B^b / FVAR 2         -0.993 U33 F2 / U33 F1  0.135 U22 N5 / U22 C9
",
    )?;
    quality::from_listing(&mut s.state.model, &log);
    let r = s.state.model.metrics.fit_parameters.as_ref().unwrap();
    assert_eq!(r.correlations.len(), 6);
    assert_eq!(
        r.correlations[0],
        ("U33 F2".into(), "U33 F1".into(), -0.993)
    );
    assert_eq!(
        r.correlations[2],
        ("U11 C7B^b".into(), "FVAR 2".into(), -0.796)
    );
    assert_eq!(r.find("FVAR2").unwrap().su, Some(0.00681));
    assert_eq!(r.find("DOMAIN1").unwrap().su, Some(0.00120));
    assert_eq!(r.find("OSF").unwrap().line, Some(4));
    assert_eq!(r.find("OSF").unwrap().shift_su, Some(0.006));
    assert_eq!(s.state.model.metrics.max_correlation, Some(-0.993));
    let extra = "\n_refine_ls_extinction_coef 0.00217(12)\n_refine_ls_extinction_method 'SHELXL'\n_refine_ls_weighting_details 'w=1/[sigma^2(Fo^2)+(0.1P)^2]'\n_refine_ls_abs_structure_Flack -0.019(21)\n";
    let mut m = Session::example()?.state.model;
    m.metrics = Metrics::default();
    let mut input = io::cif::write(&m) + extra;
    for _ in 0..2 {
        let model = io::cif::read(&input, None)?;
        let r = model.metrics.fit_parameters.as_ref().unwrap();
        assert_eq!(r.find("EXTI").unwrap().value, 0.00217);
        assert!((r.find("EXTI").unwrap().su.unwrap() - 0.00012).abs() < 1e-12);
        assert_eq!(r.find("Flack").unwrap().su, Some(0.021));
        assert_eq!(r.extinction_method.as_deref(), Some("SHELXL"));
        assert_eq!(
            r.weighting_details.as_deref(),
            Some("w=1/[sigma^2(Fo^2)+(0.1P)^2]")
        );
        input = io::cif::write(&model)
    }
    Ok(())
}
