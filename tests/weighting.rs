use anyhow::Result;
use ariadne_studio::{
    edit::Session,
    engine::pro,
    io::shelx,
    native::ls,
    reflections::Reflection,
    scattering,
    weighting::{self, Scheme},
};
use serde_json::json;
use std::sync::atomic::AtomicBool;
#[test]
fn end_card_proposals_are_independent_of_active_wght_and_history() -> Result<()> {
    let mut s = Session::example()?;
    let active = Scheme::from_slice(&[0.0376, 0.5799])?;
    let proposal = Scheme::from_slice(&[0.0376, 0.5789])?;
    assert_eq!(Scheme::active(&s.state.model)?, active);
    assert_eq!(
        weighting::proposed(&s.state.model),
        Some(proposal.card().as_str())
    );
    let res = shelx::write(&s.state.model, true)?;
    let ins = shelx::write(&s.state.model, false)?;
    assert_eq!(res.lines().filter(|l| shelx::key(l) == "WGHT").count(), 2);
    assert_eq!(ins.lines().filter(|l| shelx::key(l) == "WGHT").count(), 1);
    assert_eq!(
        weighting::proposed(&shelx::read(&res)?),
        Some(proposal.card().as_str())
    );
    s.command("采用建议权重")?;
    assert_eq!(Scheme::active(&s.state.model)?, proposal);
    assert!(weighting::proposed(&s.state.model).is_none());
    s.command("undo")?;
    assert_eq!(Scheme::active(&s.state.model)?, active);
    for line in ["WGHT 0.1 2 3 4 5 1.2", "updatewght a b", "asr"] {
        assert!(s.command(line).is_err())
    }
    s.command("updatewght 0.04 2.1")?;
    s.command("p1 >> asr")?;
    assert!(s.state.model.cards.iter().any(|l| l == "TWIN"));
    assert!(s.state.model.cards.iter().any(|l| l == "BASF 0.2"));
    Ok(())
}
#[test]
fn full_weight_scheme_matches_each_exported_observation_and_bulk_objective() -> Result<()> {
    let mut s = Session::example()?;
    s.command("WGHT 0.042 0.37 -0.61 0.72 0.48 0.2")?;
    let m = &s.state.model;
    let d = s.state.data()?;
    assert_eq!(
        pro::request(m, Some(d), "refine", &json!({}))?["corrections"]["wght"],
        json!(Scheme::active(m)?)
    );
    let fit = ls::refine(
        m,
        d,
        &json!({"cycles":0,"hydrogens":"fixed","adp":false,"xyz":false}),
        None,
        &AtomicBool::new(false),
        None,
    )?;
    let mut num = 0.;
    let mut den = 0.;
    let mut count = 0;
    let mut max_delta = 0.0_f64;
    for row in fit.intensities.lines().skip(1) {
        let nums = row
            .split(',')
            .map(str::parse::<f64>)
            .collect::<Result<Vec<_>, _>>()?;
        let h = [0, 1, 2].map(|j| nums[j] as i32);
        let x = 0.5 / m.cell.d(h);
        let fo2 = nums[3];
        let fc2 = nums[5];
        let sig = nums[4];
        let p = 0.2 * fo2.max(0.) + 0.8 * fc2;
        let expected = (1. - (-0.61 * x * x).exp())
            / (sig * sig + (0.042 * p).powi(2) + 0.37 * p + 0.72 + 0.48 * x);
        let delta = (expected - nums[6]).abs();
        max_delta = max_delta.max(delta);
        assert!(delta < 1e-9, "{row} {expected}");
        num += expected * (fo2 - fc2).powi(2);
        den += expected * fo2 * fo2;
        count += 1;
    }
    let wr2: f64 = (num / den).sqrt();
    println!("{count} weighted observations, max abs error {max_delta:e}, wR2 {wr2}");
    assert_eq!(count, 4897);
    assert_eq!(Some(count), fit.model.metrics.reflections);
    assert!((fit.model.metrics.wr2.unwrap() - wr2).abs() < 1e-9);
    assert!((scattering::eval(m, d, true)?.wr2 - wr2).abs() < 2e-7);
    let r = Reflection::new([1, 2, 3], -5., 2.);
    let w = Scheme::from_slice(&[0., 0., 0.7])?.weight(&m.cell, &r, 0.);
    assert!((w - (0.175 / m.cell.d(r.h).powi(2)).exp() / 4.).abs() < 1e-12);
    let suggested = weighting::proposed(&fit.model).unwrap();
    assert_ne!(suggested, "WGHT 0.0376 0.5789");
    Ok(())
}
#[test]
fn estimate_recovers_two_nonnegative_variance_components() -> Result<()> {
    let mut rows = vec![];
    for i in 1..=240 {
        let p = (i as f64).powi(2) * 0.1;
        let z = (1. + 0.73 * p + (0.034 * p).powi(2)).sqrt();
        rows.push((Reflection::new([i, 1, 1], p, 1.), p + z));
        rows.push((Reflection::new([-i, 1, 1], p, 1.), p - z));
    }
    let w = weighting::estimate(rows.into_iter(), 0).unwrap();
    assert!(
        (w.0[0] - 0.034).abs() < 0.001 && (w.0[1] - 0.73).abs() < 0.02,
        "{w:?}"
    );
    Ok(())
}
#[test]
fn graphsr_prefers_fcf_but_has_a_calculated_fallback() -> Result<()> {
    let mut s = Session::example()?;
    let q = s.command("graphsr -b=22")?.payload;
    assert_eq!(q["source"], "model");
    assert!(q["ratios"].as_array().unwrap().len() >= 18);
    let f = scattering::eval(&s.state.model, s.state.data()?, true)?;
    let fcf = scattering::fcf(&s.state.model, &f);
    let data = ariadne_studio::reflections::Data::parse("x.fcf", &fcf, 4)?;
    s.state.fcf = Some(std::sync::Arc::new(data));
    let got = s.command("graphsr")?.payload;
    assert_eq!(got["source"], "fcf");
    assert!((got["rms"].as_f64().unwrap() - q["rms"].as_f64().unwrap()).abs() < 1e-7);
    let pd = s.command("graphpd -r=0.03")?.payload;
    assert_eq!(pd["wavelength"], s.state.model.wavelength);
    assert!(
        pd["peaks"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["d"].as_f64().unwrap() >= 0.7 - 1e-7)
    );
    Ok(())
}
