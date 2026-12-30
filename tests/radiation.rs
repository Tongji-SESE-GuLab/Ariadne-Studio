use ariadne_studio::{
    crystal::*,
    edit::Session,
    io,
    native::ls,
    radiation::{Factor, Probe},
    reflections::{Data, Reflection},
    scattering::{Scatter, attenuation},
};
use serde_json::json;
use std::sync::atomic::AtomicBool;
fn crystal() -> Model {
    let mut m = Model::new(
        "Mixed H/D",
        Cell::new([8., 9., 10., 90., 90., 90.]).unwrap(),
        group_ops(group("P -1").unwrap()),
    );
    for (el, xyz) in [
        ("O", [0.14, 0.17, 0.22]),
        ("D", [0.17, 0.20, 0.31]),
        ("H", [0.059, 0.23, 0.17]),
        ("C", [0.41, 0.07, 0.27]),
    ] {
        let mut a = Atom::new(&format!("{el}1"), el, V::from(xyz));
        a.u = 0.012;
        m.atoms.push(a)
    }
    m.fix_unit();
    m
}
#[test]
fn coherent_lengths_electron_table_and_roundtrips() {
    let mut m = crystal();
    Probe::Electron.set(&mut m);
    m.wavelength = 0.0251;
    for (e, ref_sf) in [
        ("C", 0.8673444390296936),
        ("O", 0.9859630465507507),
        ("D", 0.18541836738586426),
        ("U", 5.902359485626221),
    ] {
        assert!((Factor::new(&m, e, None).unwrap().at(0.1).re - ref_sf).abs() < 5e-7);
    }
    assert!(attenuation(&m).is_none());
    for probe in [Probe::Electron, Probe::Neutron, Probe::Xray] {
        probe.set(&mut m);
        for ext in ["cif", "res"] {
            let got = io::read(&format!("a.{ext}"), &io::write(&m, ext).unwrap()).unwrap();
            assert_eq!(got.probe(), probe);
            let h = [4, 2, 1];
            assert!(
                (Scatter::new(&got).unwrap().fc(h) - Scatter::new(&m).unwrap().fc(h)).norm() < 1e-6
            );
        }
    }
    Probe::Neutron.set(&mut m);
    m.wavelength = 1.7982;
    let f = Scatter::new(&m).unwrap().fc([0; 3]);
    assert!((f.re - 2. * (5.803 + 6.671 - 3.739 + 6.646)).abs() < 1e-8);
    let mu = 2. * (0.00019 + 0.000519 + 0.3326 + 0.0035) / 7200.;
    assert!((attenuation(&m).unwrap() - mu).abs() < 1e-11);
}
#[test]
fn full_sfac_controls_native_factor_and_survives_shelx() {
    let mut s = Session::example().unwrap();
    let h = [1, 2, 5];
    let before = Scatter::new(&s.state.model).unwrap().fc(h);
    s.command("gendisp -f").unwrap();
    let out = io::write(&s.state.model, "ins").unwrap();
    let mut from = io::read("custom.ins", &out).unwrap();
    assert_eq!(from.sfac, s.state.model.sfac);
    assert!((Scatter::new(&from).unwrap().fc(h) - before).norm() < 5e-5);
    let idx = from
        .extra
        .iter()
        .position(|q| q.starts_with("SFAC Co "))
        .unwrap();
    from.extra[idx] = "SFAC Co 0 1 0 1 0 1 0 1 98.7 0.2 0.1 100 1.2 58.93".into();
    assert!((Factor::new(&from, "Co", None).unwrap().at(0.25).re - 98.9).abs() < 1e-10);
    assert!((Scatter::new(&from).unwrap().fc(h) - before).norm() > 1.);
    s.command("probe neutron 1.7982 -reset").unwrap();
    let nuclear = Scatter::new(&s.state.model).unwrap().fc(h);
    s.command("gendisp -n").unwrap();
    let n = io::read("n.res", &io::write(&s.state.model, "res").unwrap()).unwrap();
    assert!((Scatter::new(&n).unwrap().fc(h) - nuclear).norm() < 1e-8);
}
#[test]
fn recover_perturbed_structure_from_independent_neutron_amplitudes() {
    let mut m = crystal();
    Probe::Neutron.set(&mut m);
    m.wavelength = 1.7982;
    let mut rows = vec![];
    for h in 1..=7 {
        for k in -5..=5 {
            for l in 0..=6 {
                let h = [h, k, l];
                let f = m
                    .atoms
                    .iter()
                    .zip([5.803, 6.671, -3.739, 6.646])
                    .map(|(a, b)| 2. * b * (std::f64::consts::TAU * v(h).dot(&a.p)).cos())
                    .sum::<f64>();
                let q2 = (h[0] as f64 / 8.).powi(2)
                    + (h[1] as f64 / 9.).powi(2)
                    + (h[2] as f64 / 10.).powi(2);
                let intensity =
                    0.317 * f * f * (-4. * std::f64::consts::PI.powi(2) * 0.012 * q2).exp();
                rows.push(Reflection::new(h, intensity, 0.5));
            }
        }
    }
    let d = Data {
        rows,
        format: 4,
        ..Default::default()
    };
    let mut input = m.clone();
    input.atoms[1].p.z += 0.004;
    input.atoms[2].p.x -= 0.003;
    input.atoms[0].u *= 1.15;
    let fit = ls::refine(
        &input,
        &d,
        &json!({"hydrogens":"free","cycles":15,"tolerance":1e-12}),
        None,
        &AtomicBool::new(false),
        None,
    )
    .unwrap();
    println!(
        "n={} R1 {:?} wR {:?}",
        d.rows.len(),
        fit.model.metrics.r1,
        fit.model.metrics.wr2
    );
    assert!(fit.model.metrics.r1.unwrap() < 1e-6);
    for (a, b) in m.atoms.iter().zip(fit.model.atoms.iter()) {
        assert!((a.p - b.p).norm() < 1e-6)
    }
}

#[test]
fn custom_scattering_stays_with_expanded_and_reprojected_sites() {
    let mut s = Session::new("mixed.res", crystal(), None);
    s.state.model.wavelength = 1.7982;
    s.command("gendisp -n").unwrap();
    let old = s.state.model.clone();
    let h = [2, 3, 4];
    let f = Scatter::new(&old).unwrap().fc(h);
    s.command("p1").unwrap();
    assert_eq!(s.state.model.probe(), Probe::Neutron);
    assert!(s.state.model.nonstandard_sfac());
    assert!((Scatter::new(&s.state.model).unwrap().fc(h) - f).norm() < 1e-8);
    let m = ariadne_studio::recognize::project(
        &s.state.model,
        group("P -1").unwrap(),
        V::zeros(),
        0.05,
    )
    .unwrap();
    assert_eq!(m.probe(), Probe::Neutron);
    assert!(m.nonstandard_sfac());
    assert!((Scatter::new(&m).unwrap().fc(h) - f).norm() < 1e-8);
    s.command("probe electron 0.0251 -reset").unwrap();
    let chart = s.command("powder").unwrap().payload;
    assert_eq!(chart["wavelength"], 0.0251);
    assert!(chart["hi"].as_f64().unwrap() < 2.1);
    let mut s = Session::example().unwrap();
    s.command("gendisp -f").unwrap();
    assert!(s.command("gendisp -n").is_err());
    assert_eq!(s.state.model.probe(), Probe::Xray);
    s.command("gendisp -n -force").unwrap();
    assert_eq!(s.state.model.probe(), Probe::Neutron);
}

#[test]
fn shelxl_disp_precedes_unit_and_emits_required_absorption() {
    let mut m = crystal();
    m.wavelength = 0.71073;
    m.cards = vec!["DISP C 0.00 0.00".into(), "DISP O 0.1 0.01 22.02".into()];
    let ins = io::write(&m, "ins").unwrap();
    let i = ins.find("DISP C").unwrap();
    assert!(ins.find("SFAC ").unwrap() < i && i < ins.find("UNIT ").unwrap());
    assert_eq!(ins.matches("DISP ").count(), 2);
    assert!(ins.contains("DISP O 0.1 0.01 22.02\n"));
    let line = ins[i..]
        .lines()
        .next()
        .unwrap()
        .split_whitespace()
        .collect::<Vec<_>>();
    assert_eq!(line.len(), 5);
    assert!(
        (number(line[4]).unwrap() - ariadne_studio::radiation::absorption(&m, "C").unwrap()).abs()
            < 1e-5
    );
}
