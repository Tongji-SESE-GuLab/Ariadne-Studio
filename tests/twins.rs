use ariadne_studio::{
    crystal::*,
    edit::Session,
    engine::pro,
    io,
    native::observations::Observations,
    reflections::{Data, Reflection},
    scattering::Scatter,
    twins,
};
use serde_json::json;
use std::sync::atomic::AtomicBool;

fn input() -> (Model, Data) {
    let m=io::read("case.res","CELL 0.71073 7.5 7.5 10.1 90 90 90\nLATT -1\nSFAC Cl O N C\nUNIT 1 1 1 2\nTWIN 0 1 0 1 0 0 0 0 -1 2\nBASF 0.28\nCl1 1 0 0 0 11 .02\nO2 2 .225 .336 .192 11 .02\nN3 3 .817 .712 .220 11 .02\nC4 4 .585 .394 .434 11 .02\nC5 4 .681 .166 .772 11 .02\nHKLF 4\nEND").unwrap();
    let mut d = Data {
        format: 4,
        ..Default::default()
    };
    let sc = Scatter::new(&m).unwrap();
    for a in -4..=4 {
        for b in -4..=4 {
            for c in -4..=4 {
                let h = [a, b, c];
                if h == [0; 3] {
                    continue;
                }
                let y = 1.4 * (0.72 * sc.fc(h).norm_sqr() + 0.28 * sc.fc([b, a, -c]).norm_sqr());
                d.rows.push(Reflection::new(h, y, 0.1 + y * 0.01));
            }
        }
    }
    (m, d)
}
#[test]
fn unknown_law_recovery_and_pro_controls() {
    let (m, d) = input();
    let screen = twins::screen(&m, &d, &json!({}), &AtomicBool::new(false)).unwrap();
    let first = &screen["laws"][0];
    assert_eq!(screen["laws"].as_array().unwrap().len(), 15);
    assert_eq!(
        first["matrix"],
        json!([[0., 1., 0.], [1., 0., 0.], [0., 0., -1.]])
    );
    assert!((first["fraction"].as_f64().unwrap() - 0.28).abs() < 1e-10);
    assert!(first["r1"].as_f64().unwrap() < 1e-9);
    let body = pro::request(&m, Some(&d), "refine", &json!({})).unwrap();
    assert_eq!(body["parameters"]["twin_laws"][0], first["matrix"]);
    assert_eq!(body["parameters"]["twin_fractions"], json!([0.72, 0.28]));
    assert_eq!(
        body["reflections"]["hkl"].as_array().unwrap().len(),
        d.rows.len()
    );
}
#[test]
fn hklf5_proportional_and_hklf4_algebraic_inverses() {
    let (m, d) = input();
    let sc = Scatter::new(&m).unwrap();
    let split = twins::detwin_pairs(&m, &d).unwrap();
    for q in &split.rows {
        assert!((q.i - 1.4 * sc.fc(q.h).norm_sqr()).abs() < 1e-7)
    }
    let mut s = Session::new("case.res", m.clone(), Some(d.clone()));
    s.command("hklf5").unwrap();
    let raw = s.state.data().unwrap();
    assert_eq!(raw.format, 5);
    assert_eq!(raw.rows.len(), d.rows.len() * 2);
    let r = Data::parse("round.hkl", &raw.hkl().unwrap(), 5).unwrap();
    let a = Observations::new(&s.state.model, &r, &json!({"same_phase":true})).unwrap();
    assert_eq!(a.fractions, vec![0.72, 0.28]);
    assert_eq!(a.data.len(), d.rows.len());
    assert_eq!(
        a.data[0].components,
        vec![(1, [-4, -4, 4]), (0, [-4, -4, -4])]
    );
    assert!(s.command("hklsplit 2").is_err());
    s.command("detwin 2").unwrap();
    assert_eq!(s.state.data().unwrap().format, 4);
    for q in &s.state.data().unwrap().rows {
        assert!((q.i - 1.4 * sc.fc(q.h).norm_sqr()).abs() < 1e-7)
    }
    s.command("undo").unwrap();
    assert_eq!(s.state.data().unwrap().format, 5);
}
#[test]
fn anomalous_quotients_and_enantiomorph() {
    let (mut m, mut d) = input();
    let sc = Scatter::new(&m).unwrap();
    for row in &mut d.rows {
        let h = row.h;
        row.i = 0.84 * sc.fc(h).norm_sqr() + 0.16 * sc.fc(h.map(|x| -x)).norm_sqr();
    }
    let initial = twins::absolute(&m, &d, &json!({})).unwrap();
    assert!((initial["x"].as_f64().unwrap() - 0.16).abs() < 1e-8);
    for a in &mut m.atoms {
        a.p = -a.p
    }
    let other = twins::absolute(&m, &d, &json!({})).unwrap();
    assert!((other["x"].as_f64().unwrap() - 0.84).abs() < 1e-8);
}

#[test]
fn projected_fcf_and_map_recover_each_domain_without_double_counting() -> anyhow::Result<()> {
    use ariadne_studio::{report, scattering};
    let (m, d) = input();
    let sc = Scatter::new(&m)?;
    let mut s = Session::new("twin.res", m.clone(), Some(d.clone()));
    for format in [4, 5] {
        if format == 5 {
            s.command("hklf5")?;
        }
        let fit = s.command("calcr")?;
        assert_eq!(fit.payload["n"], d.rows.len());
        assert!(fit.payload["r1"].as_f64().unwrap() < 1e-10);
        let raw = String::from_utf8(report::export(&s, "fcf")?)?;
        assert!(raw.contains("detwinning"));
        let f = Data::parse("model.fcf", &raw, 4)?;
        assert_eq!(f.rows.len(), d.rows.len());
        for r in &f.rows {
            let fc = sc.fc(r.h);
            assert!((r.i - fc.norm_sqr()).abs() < 1e-6);
            assert!((r.fc.unwrap() - fc.norm()).abs() < 1e-6);
            let diff = (r.phase.unwrap() - fc.arg().to_degrees()).to_radians();
            assert!(diff.sin().abs() < 1e-6 && diff.cos() > 0.99999);
        }
        s.command("map diff")?;
        assert!(s.grid.as_ref().unwrap().sigma < 1e-8);
        assert_eq!(
            scattering::evaluate(&s.state.model, s.state.data()?, true, None)?.n,
            d.rows.len()
        );
    }
    Ok(())
}
#[test]
fn exti_swat_and_abin_propagate_to_fourier_and_statistics() -> anyhow::Result<()> {
    use ariadne_studio::{report, scattering};
    let (mut m, mut d) = input();
    m.cards = vec!["SWAT 0.17 0.6".into(), "EXTI 0.00032".into(), "ABIN".into()];
    let sc = Scatter::new(&m)?;
    let mut fab = String::new();
    for r in &mut d.rows {
        let h = r.h;
        let mut f = sc.fc(h);
        let fs = 0.25 * (h[0] + h[2]) as f64;
        // Imaginary odd component is conjugate on inversion.
        f.im += fs;
        fab += &format!("{} {} {} 0 {fs}\n", h[0], h[1], h[2]);
        let stol = 0.5 / m.cell.d(h);
        let theta = (m.wavelength * stol).asin();
        let y = f.norm_sqr()
            * (1. - 0.17 * (-8. * std::f64::consts::PI.powi(2) * 0.6 * stol * stol).exp()).powi(2);
        r.i =
            1.3 * y / (1. + 0.00032 * 0.001 * y * m.wavelength.powi(3) / (2. * theta).sin()).sqrt();
    }
    let mut s = Session::new("corrections.res", m, Some(d));
    assert!(s.command("map diff").is_err());
    s.attach("solvent.fab", fab.into_bytes())?;
    assert!(s.command("calcr")?.payload["r1"].as_f64().unwrap() < 1e-9);
    let f = scattering::evaluate(
        &s.state.model,
        s.state.data()?,
        true,
        s.state.fab.as_deref().map(String::as_str),
    )?;
    assert!((f.scale - 1.3).abs() < 1e-10);
    assert!(String::from_utf8(report::export(&s, "fcf")?)?.contains("EXTI"));
    s.command("map diff")?;
    assert!(s.grid.as_ref().unwrap().sigma < 1e-8);
    Ok(())
}

/// Independent equations with known twin fraction, amplitude damping, complex
/// solvent interference and extinction. Compare full, finite-difference and
/// grouped observation routes on the same intensities.
#[test]
#[ignore = "requires installed Ariadne Pro"]
fn pro_corrections_and_inclusive_group_weights() -> anyhow::Result<()> {
    use ariadne_studio::{
        engine::{self, Config, Run},
        weighting::Scheme,
    };
    let (mut m, mut d) = input();
    let sc = Scatter::new(&m)?;
    let mut fab = String::new();
    let fs = |[h, k, l]: H| (0.7 + 0.03 * (h * l) as f64, 0.24 * (k + l) as f64);
    let power = |h: H| {
        let mut f = sc.fc(h);
        let (real, imag) = fs(h);
        f.re += real;
        f.im += imag;
        let s = 0.5 / m.cell.d(h);
        let y = f.norm_sqr()
            * (1. - 0.23 * (-8. * std::f64::consts::PI.powi(2) * 0.72 * s * s).exp()).powi(2);
        y / (1.
            + 0.0023 * 0.001 * y * m.wavelength.powi(3) / (2. * (s * m.wavelength).asin()).sin())
        .sqrt()
    };
    for row in &mut d.rows {
        let [h, k, l] = row.h;
        let (a, b) = fs(row.h);
        fab += &format!("{h} {k} {l} {a} {b}\n");
        row.i = 1.7 * (0.76 * power([h, k, l]) + 0.24 * power([k, h, -l]));
        row.sig = 0.25 + 0.007 * row.i;
    }
    let weight = Scheme([0.023, 0.37, -0.61, 0.72, 0.48, 0.2]);
    m.cards.extend([
        "SWAT 0.11 0.87".into(),
        "EXTI 0.001".into(),
        "ABIN".into(),
        weight.card(),
    ]);
    let target = (m.cell.a * (m.atoms[3].p - m.atoms[2].p)).norm();
    m.cards.push(format!("DFIX {target:.12} 0.002 C4 N3"));
    m.atoms[3].p.x += 0.001;
    let mut s = Session::new("case.res", m, Some(d));
    let cfg = Config::default();
    let mut errors = vec![];
    for (format, jac) in [(4, "analytic"), (4, "finite_difference"), (5, "analytic")] {
        if format == 5 {
            s.command("hklf5")?;
        }
        let req = Run {
            engine: "ariadne-pro".into(),
            action: if format == 5 {
                "joint-refine"
            } else {
                "refine"
            }
            .into(),
            options: json!({"cycles":40,"same_phase":true,"adp":false,"parameters":{"jacobian":jac}}),
        };
        let dir = tempfile::tempdir()?;
        let r = engine::run(
            &cfg,
            &req,
            &s.state.model,
            Some(s.state.data()?),
            Some(&fab),
            dir.path(),
            &AtomicBool::new(false),
        )?;
        let mut preview = s.state.clone();
        preview.agreement = r.agreement.clone();
        assert!(preview.agreement.is_some(), "{:?}", r.notes);
        preview.model = r.model.clone().unwrap();
        let trace = preview
            .model
            .metrics
            .trace
            .as_ref()
            .expect("Pro step records");
        assert!(trace.rows.len() >= 2, "{format} {jac}");
        let last = trace.rows.last().unwrap();
        assert_eq!(last.wr2, preview.model.metrics.wr2);
        assert_eq!(last.r1_all, preview.model.metrics.r1_all);
        if let Some(t) = preview.model.metrics.shift {
            assert!((last.shift.unwrap() - t).abs() < 1e-7)
        }
        let first = ariadne_studio::quality::agreement::readout(&preview, &json!({"index":1}))?;
        assert_eq!(
            first["originals"].as_array().unwrap().len(),
            if format == 5 { 2 } else { 1 }
        );
        let model = r.model.unwrap();
        let corr = &r.details["corrections"];
        let fractions = if format == 5 {
            &r.details["domain_fractions"]
        } else {
            &r.details["twin_fractions"]
        };
        println!(
            "HKLF {format} {jac} R1 {:?} scale {} fractions {} correction {corr}",
            model.metrics.r1, r.details["scale"], fractions
        );
        assert!((fractions[1].as_f64().unwrap() - 0.24).abs() < 1e-6);
        let params = model.metrics.fit_parameters.as_ref().unwrap();
        for (key, x) in [
            ("k", 1.7),
            ("BASF1", 0.24),
            ("DOMAIN1", 0.76),
            ("EXTI", 0.0023),
            ("SWAT.g", 0.23),
            ("SWAT.U", 0.72),
        ] {
            let p = params.find(key).unwrap();
            assert!((p.value - x).abs() < 1e-5, "{p:?}");
            assert!(p.su.is_some_and(|s| s > 0.), "{format} {jac} {p:?}")
        }
        assert_eq!(params.weighting.as_deref(), Some(weight.card().as_str()));
        assert!((r.details["scale"].as_f64().unwrap() - 1.7).abs() < 1e-6);
        assert_eq!(r.details["metrics"]["n_work"], 728);
        let check = &r.details["shelx_restraints"];
        assert_eq!(check["rows"], 1);
        assert!(
            check["initial"].as_f64().unwrap() > 0.1 && check["final"].as_f64().unwrap() < 1e-10
        );
        assert_eq!(corr["wght"], json!(weight));
        for (key, target) in [("EXTI", 0.0023), ("SWAT.g", 0.23), ("SWAT.U", 0.72)] {
            assert!((corr["parameters"][key].as_f64().unwrap() - target).abs() < 2e-6);
            assert!(corr["standard_uncertainties"][key].as_f64().unwrap() > 0.);
        }
        errors.push(corr["standard_uncertainties"]["SWAT.g"].as_f64().unwrap());
        assert!(model.metrics.r1.unwrap() < 1e-6);
        let got = ariadne_studio::scattering::evaluate(&model, s.state.data()?, false, Some(&fab))?;
        assert!(got.r1_all < 1e-6);
    }
    assert!((errors[1] / errors[0] - 1.).abs() < 1e-4);
    assert!((errors[2] / errors[0] - 1.).abs() < 1e-4);
    Ok(())
}
