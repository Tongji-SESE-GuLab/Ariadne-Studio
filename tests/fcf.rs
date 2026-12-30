use anyhow::Result;
use ariadne_studio::{
    edit::Session,
    io::{cif, fcf},
    project,
    reflections::Data,
    scattering::{self, Scatter},
};
use serde_json::json;

#[test]
fn list_three_four_and_six_roundtrip_amplitudes_scales_and_errors() -> Result<()> {
    let mut s = Session::example()?;
    let f = scattering::evaluate(&s.state.model, s.state.data()?, true, None)?;
    for list in [3, 4, 6] {
        let p = s
            .command(&format!(
                "FCFCreate {list} model.fcf -scale=auto -variance -cl"
            ))?
            .payload;
        assert_eq!(p["list"], list);
        assert_eq!(p["name"], "model.fcf");
        let text = fcf::export(&s.state, &p)?;
        let d = Data::parse("read.fcf", &text, 4)?;
        assert_eq!(f.rows.len(), d.rows.len());
        for (r, (a, b)) in d.rows.iter().zip(&f.rows) {
            assert_eq!(r.h, a.h);
            let i = a.i / f.scale;
            assert!((r.i - if list == 3 { i.max(0.) } else { i }).abs() < 1e-6);
            assert!((r.sig - a.sig / f.scale).abs() < 1e-6);
            assert!((r.fc.unwrap() - b.norm()).abs() < 1e-6);
            if list == 4 {
                assert!(r.phase.is_none())
            } else if list == 3 {
                assert!((r.phase.unwrap().to_radians().cos() - b.re.signum()).abs() < 1e-6)
            } else {
                assert!(((r.phase.unwrap().to_radians() - b.arg()) / 2.).sin().abs() < 1e-6)
            }
        }
        if list == 4 {
            let blocks = cif::blocks(&text)?;
            let weights = blocks[0]
                .col("refln_f_squared_weight")
                .iter()
                .map(|x| x.parse::<f64>().unwrap())
                .sum::<f64>();
            assert!((weights / d.rows.len() as f64 - 10.).abs() < 1e-7)
        }
        s.state.fcf = Some(d.into());
        let conversion = s.command("fcfcreate 6 converted.fcf -c")?.payload;
        let res = fcf::export(&s.state, &conversion);
        assert_eq!(res.is_ok(), list != 4);
    }
    assert!(s.command("fcfcreate 5 bad.fcf").is_err());
    Ok(())
}

#[test]
fn simulated_intensities_are_separate_from_observations() -> Result<()> {
    let mut s = Session::example()?;
    let original = s.state.data()?.rows.len();
    let p = s
        .command("hklcreate predicted 0.71073 1.8 -scale=0.8")?
        .payload;
    let m = &s.state.model;
    assert_eq!(p["name"], "predicted.hkl");
    let hkl = fcf::simulated(m, &p)?;
    assert!(hkl.contains("simulated"));
    let d = Data::parse("predicted.hkl", &hkl, 4)?;
    let sc = Scatter::new(m)?;
    assert!(!d.rows.is_empty());
    for r in &d.rows {
        assert!(m.cell.d(r.h) >= 1.8 && !m.is_absent(r.h));
        let i = sc.fc(r.h).norm_sqr() * 0.8;
        assert!((r.i - i).abs() < (i * 1e-6).max(1e-5));
        assert!((r.sig - 0.01 - 0.02 * i).abs() < (i * 1e-7).max(1e-5));
    }
    assert_eq!(original, s.state.data()?.rows.len());
    assert_eq!(s.command("hklcreate")?.payload["format"], "hklcreate");
    let app = ariadne_studio::service::Studio::new(
        s,
        Default::default(),
        tempfile::tempdir()?.path().to_owned(),
        true,
    )?;
    assert!(
        project::Bundle::unpack(&ariadne_studio::report::export(&app.session, "bundle")?)?
            .contains_key("model.fcf")
    );
    assert!(fcf::simulated(&app.session.state.model, &json!({"d_min":-0.1})).is_err());
    Ok(())
}

#[test]
fn extinction_targets_follow_the_list_type_and_preserve_phase() -> Result<()> {
    let mut s = Session::example()?;
    let raw = scattering::evaluate(&s.state.model, s.state.data()?, true, None)?;
    s.command("EXTI 0.015")?;
    let m = &s.state.model;
    let f = scattering::evaluate(m, s.state.data()?, true, None)?;
    let phase_terms = f.exchange_terms(6);
    let intensity_terms = f.exchange_terms(4);
    assert_eq!(f.exchange_terms(3).len(), raw.rows.len());
    assert_eq!(phase_terms.len(), raw.rows.len());
    assert_eq!(intensity_terms.len(), raw.rows.len());
    for (idx, (r, fc)) in raw.rows.iter().enumerate() {
        let theta = (m.wavelength / (2. * m.cell.d(r.h))).asin();
        let c =
            (1. + 0.001 * 0.015 * fc.norm_sqr() * m.wavelength.powi(3) / (2. * theta).sin()).sqrt();
        let (obs, x) = phase_terms[idx];
        let (corr, y) = intensity_terms[idx];
        assert_eq!(obs.h, r.h);
        assert_eq!(corr.h, r.h);
        assert_eq!(obs.i, r.i);
        assert_eq!(obs.sig, r.sig);
        assert!((x * c.sqrt() - fc).norm() < 1e-7);
        assert!((corr.i - c * r.i).abs() < 1e-7 && (corr.sig - c * r.sig).abs() < 1e-7);
        assert!((y - fc).norm() < 1e-7);
    }
    Ok(())
}
