use ariadne_studio::{chemistry::Formula, crystal::*, edit::Session};
fn near(x: f64, y: f64, eps: f64) {
    assert!((x - y).abs() < eps, "{x} != {y} within {eps}")
}

#[test]
fn parse_hydrates_and_merge_elements_without_reordering_sfac() {
    let f = Formula::parse("2[Fe₂(SO₄)3]·9H2O+1/2(CH3)2CO").unwrap();
    assert_eq!(f.label(), "C1.5H21Fe4O33.5S6");
    assert_eq!(Formula::parse("CuCl2·5H2O").unwrap().label(), "Cl2CuH10O5");
    for bad in [
        "", "[Fe(CN)6", "Fe(OH]3", "Na+", "C6H6-2H", "C1/0", "0C", "Xx2", "H..3", "Q1", "H2O()",
    ] {
        assert!(Formula::parse(bad).is_err(), "{bad}")
    }
    let mut s = Session::example().unwrap();
    let before = s.state.model.sfac.clone();
    s.command("xf.SetFormula('C6H5(OH)·1/2H2O')").unwrap();
    assert_eq!(s.state.model.sfac, before);
    assert_eq!(s.state.model.unit[..4], [12., 14., 0., 3.]);
}
#[test]
fn chn_and_mass_reference_matches_olex_console() {
    let mut s = Session::example().unwrap();
    near(
        s.command("calcchn").unwrap().payload["mass"]
            .as_f64()
            .unwrap(),
        1130.771415,
        1e-6,
    );
    near(
        s.command("calcchn -z").unwrap().payload["mass"]
            .as_f64()
            .unwrap(),
        565.3857075,
        1e-6,
    );
    let x = s.command("calcchn C6H6").unwrap().payload;
    near(x["mass"].as_f64().unwrap(), 78.114498, 1e-6);
    near(x["C_percent"].as_f64().unwrap(), 92.258, 0.0005);
    for (name, peaks) in [
        (
            "C6H6",
            [
                (78.04695, 100.),
                (79.050335, 6.803763),
                (80.05373, 0.193635),
                (81.057144, 0.002959),
            ],
        ),
        (
            "CuCl2",
            [
                (132.867305, 92.171654),
                (134.864825, 100.),
                (136.862247, 35.67583),
                (138.859599, 4.196548),
            ],
        ),
    ] {
        let p = s.command(&format!("calcmass {name}")).unwrap().payload;
        println!("{name} {p}");
        let got = p["isotope_peaks"].as_array().unwrap();
        assert_eq!(got.len(), peaks.len());
        for (a, (m, intensity)) in got.iter().zip(peaks) {
            near(a["mass_da"].as_f64().unwrap(), m, 2e-5);
            near(a["intensity"].as_f64().unwrap(), intensity, 5e-5)
        }
    }
    assert!(s.command("calcmass C6H5O0.5").is_err());
}
#[test]
fn recover_mixture_in_mass_fraction_coordinates() {
    let mut s = Session::example().unwrap();
    let x = Formula::parse("Cu(C2H3O2)2·1.25H2O·0.6C3H7NO")
        .unwrap()
        .chn();
    let result = s
        .command(&format!(
            "fitchn Cu(C2H3O2)2 H2O C2H6O C3H7NO C:{} H:{} N:{} Cu:{}",
            x["C_percent"], x["H_percent"], x["N_percent"], x["elements"][0]["percent"]
        ))
        .unwrap()
        .payload;
    let q = &result["fits"][0];
    near(q["coefficients"]["H2O"].as_f64().unwrap(), 1.25, 1e-8);
    near(q["coefficients"]["C3H7NO"].as_f64().unwrap(), 0.6, 1e-8);
    near(q["deviation_percent"].as_f64().unwrap(), 0., 1e-8);
}
#[test]
fn compare_local_geometry_to_olex_console() {
    let mut s = Session::example().unwrap();
    for (cmd, x) in [
        ("calcvol Co", 3.481),
        ("calcvol N21", 0.077),
        ("calcvol S21", 1.943),
        ("calcvol Co -n", 0.432),
    ] {
        let r = s.command(cmd).unwrap().payload;
        near(r[0]["volume"].as_f64().unwrap(), x, 0.00051);
        if cmd.ends_with("N21") {
            near(r[0]["angle_sum"].as_f64().unwrap(), 359.53, 0.00051)
        }
    }
    let p = s.command("lowdin").unwrap().payload;
    for (i, d) in [7.943, 9.325, 14.700].into_iter().enumerate() {
        near(p["lengths"][i].as_f64().unwrap(), d, 0.00051)
    }
    let q = s.command("d2cg Co N21 N22 C23").unwrap().payload;
    near(q["distance"].as_f64().unwrap(), 1.94064, 0.000005);
    near(q["plane_distance"].as_f64().unwrap(), 0.00439357, 1e-7);
    near(q["su"].as_f64().unwrap(), 0.00007, 0.00001);
    s.command("mpln N21 N22 C23").unwrap();
    assert_eq!(s.command("d2cg Co plane").unwrap().payload, q);
}
#[test]
fn convex_hull_counts_square_faces_and_periodic_images_once() {
    let mut m = Model::new(
        "test",
        Cell::new([1.6, 1.6, 1.6, 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    m.atoms.push(Atom::new("C1", "C", V::repeat(0.5)));
    let mut s = Session::new("oct.res", m, None);
    let x = s.command("calcvol C1").unwrap().payload;
    assert_eq!(x[0]["coordination"], 6);
    near(
        x[0]["volume"].as_f64().unwrap(),
        4. / 3. * 1.6f64.powi(3),
        1e-8,
    );
    let m = &mut s.state.model;
    m.cell = Cell::new([15., 15., 15., 90., 90., 90.]).unwrap();
    m.atoms[0].el = "U".into();
    m.atoms[0].label = "U1".into();
    for i in 0..8 {
        let p = V::from_fn(|k, _| 0.5 + if i >> k & 1 == 1 { 0.08 } else { -0.08 });
        let a = Atom::new(&format!("O{i}"), "O", p);
        m.atoms.push(a)
    }
    let mut copy = m.atoms[1].clone();
    copy.label = "O8".into();
    copy.part = 2;
    m.atoms[1].part = 1;
    m.atoms.push(copy);
    let x = s.command("calcvol U1").unwrap().payload;
    assert_eq!(x.as_array().unwrap().len(), 2);
    for r in x.as_array().unwrap() {
        assert_eq!(r["coordination"], 8);
        near(r["volume"].as_f64().unwrap(), 2.4f64.powi(3), 1e-8)
    }
}
