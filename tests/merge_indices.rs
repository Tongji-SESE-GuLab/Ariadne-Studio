use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::Session,
    engine::{Config, Run},
    io,
    jobs::Job,
    reflections::{self, Data, Reflection},
    scattering,
    service::Studio,
};
use serde_json::json;

#[test]
fn shelxl_cobalt_omit_compares_only_the_standard_index_in_the_chosen_mode() -> Result<()> {
    let mut s = Session::example()?;
    let mut m = s.state.model.clone();
    let d = s.state.data()?;
    for (mode, rejected, work) in [
        (0, 2, 11961),
        (1, 3, 11960),
        (2, 3, 4896),
        (3, 3, 4896),
        (4, 3, 4896),
    ] {
        m.cards.retain(|l| io::shelx::key(l) != "MERG");
        m.cards.push(format!("MERG {mode}"));
        m.omit.clear();
        m.omit.insert([1, 0, 0]);
        assert_eq!(
            d.usable_for(&m, true).len(),
            11963 - rejected,
            "mode {mode}"
        );
        assert_eq!(d.fit_rows(&m, true, true).len(), work);
        assert_eq!(scattering::evaluate(&m, d, true, None)?.n, work);
        m.omit.clear();
        m.omit.insert([-1, 0, 0]);
        assert_eq!(d.usable_for(&m, true).len(), 11963 - usize::from(mode == 0));
    }
    let before = s.revision;
    assert!(s.command("OMIT -1 0 0").is_err());
    assert_eq!(s.revision, before);
    s.command("omit -g -1 0 0")?;
    assert!(s.state.model.omit.contains(&[1, 0, 0]));
    let dir = tempfile::tempdir()?;
    let mut studio = Studio::new(s, Config::default(), dir.path().into(), true)?;
    let flagged = studio.call("reflections", &json!({"filter":"omitted"}))?;
    assert_eq!(flagged["result"]["count"], 3);
    for r in flagged["result"]["rows"].as_array().unwrap() {
        assert_eq!(r["omit_hkl"], json!([1, 0, 0]));
    }
    studio.session.command("unomit -g -1 0 0")?;
    assert!(studio.session.state.model.omit.is_empty());
    assert!(studio.session.command("MERG 30").is_err());
    Ok(())
}

#[test]
fn anomalous_pairs_in_p21_and_merg_four_dispersion() -> Result<()> {
    let mut m = Session::example()?.state.model;
    m.ops = vec![Op::identity(), Op::parse("-x,y+1/2,-z")?];
    let indices = [[1, -1, 1], [-1, 1, -1], [-1, -1, -1], [1, 1, 1]];
    let d = Data {
        rows: indices
            .iter()
            .enumerate()
            .map(|(i, h)| Reflection::new(*h, i as f64 + 20., 1.))
            .collect(),
        format: 4,
        ..Default::default()
    };
    for (mode, n) in [(0, 4), (1, 4), (2, 2), (3, 1), (4, 1)] {
        m.omit.clear();
        m.cards.retain(|l| io::shelx::key(l) != "MERG");
        m.cards.push(format!("MERG {mode}"));
        assert_eq!(d.fit_rows(&m, false, true).len(), n);
        assert_eq!(
            reflections::shelx_index(&m, [-1, -1, -1], mode),
            match mode {
                0 => [-1, -1, -1],
                1 | 2 => [1, -1, 1],
                _ => [1, 1, 1],
            }
        );
        let atom = m.atoms.iter().find(|a| a.el == "Co").unwrap();
        let f = scattering::site_dispersion(&m, atom);
        assert_eq!(f[1] == 0., mode == 4);
        let fac = ariadne_studio::radiation::Factor::new(&m, "Co", None)?.at(0.1);
        assert_eq!(fac.im, f[1]);
        assert_eq!(scattering::dispersion(&m, "Co")[0], f[0]);
        m.omit.insert([1, 1, 1]);
        assert_eq!(
            d.usable(&m).len(),
            match mode {
                0 => 3,
                1 | 2 => 2,
                _ => 0,
            }
        );
    }
    Ok(())
}

#[test]
fn override_applies_to_candidate_and_recalculation_only() -> Result<()> {
    let mut s = Session::example()?;
    s.command("OMIT 1 0 0")?;
    let dir = tempfile::tempdir()?;
    let req = Run {
        action: "refine".into(),
        engine: "rust".into(),
        options: json!({"cycles":0,"merge_mode":1}),
    };
    let mut job = Job::start(
        &Config::default(),
        req,
        &s,
        "sample",
        dir.path().into(),
        false,
    )?;
    assert_eq!(
        job.outcome()?.model.as_ref().unwrap().metrics.reflections,
        Some(11960)
    );
    assert_eq!(reflections::merge_mode(&s.state.model), 2);
    job.apply(&mut s, "sample", None)?;
    assert_eq!(reflections::merge_mode(&s.state.model), 1);
    assert_eq!(
        s.command("refstats -calc")?.payload["metrics"]["reflections"],
        11960
    );
    let record = s.refinements.last().unwrap();
    assert_eq!(record.merge_mode, 1);
    assert_eq!(record.metrics.unique, Some(4896));
    s.command("undo")?;
    assert_eq!(reflections::merge_mode(&s.state.model), 2);
    Ok(())
}
