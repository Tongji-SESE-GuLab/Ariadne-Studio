use ariadne_studio::{crystal::*, edit::Session, geometry, tls};
#[test]
fn olex_co110_reference() {
    let mut s = Session::example().unwrap();
    let co = s.state.model.atoms[0].aniso;
    let f = s.command("tls").unwrap().payload;
    assert_eq!(f["count"], 33);
    for (key, x) in [
        ("R1", 0.25720828),
        ("R2", 0.319958827),
        ("R1_vol", 0.170034086),
        ("R2_vol", 0.188032643),
    ] {
        assert!(
            (f[key].as_f64().unwrap() - x).abs() < 1e-7,
            "{key}: {}",
            f[key]
        );
    }
    assert_eq!(co, s.state.model.atoms[0].aniso);
    let c = f["sites"][0]["U_tls"].as_array().unwrap();
    for (x, y) in c
        .iter()
        .zip([0.01856, 0.02138, 0.01579, 0.004382, -0.0009914, -0.001612])
    {
        assert!((x.as_f64().unwrap() - y).abs() < 5e-6)
    }
    s.command("tls -a").unwrap();
    assert!((s.state.model.atoms[0].u_cart(&s.state.model.cell)[(0, 0)] - 0.01856325).abs() < 1e-7);
    s.command("undo").unwrap();
    assert_eq!(co, s.state.model.atoms[0].aniso);
}
#[test]
fn recover_known_tensor_and_reaction_center() {
    let mut m = Session::example().unwrap().state.model;
    let b = tls::Tls {
        origin: V::new(1., 2., -1.),
        t: M::identity() * 0.02,
        l: M::from_diagonal(&V::new(0.0005, 0.001, 0.002)),
        s: M::new(0.0001, 0.0002, 0., 0.0002, -0.0001, 0., 0., 0., 0.),
    };
    for atom in &mut m.atoms {
        atom.aniso = Some(m.cell.cif_u(b.u(m.cell.a * atom.p)))
    }
    let r = geometry::base(&m);
    let fit = tls::fit(&m, &r, 2.).unwrap();
    let c = fit.tls.center().unwrap();
    assert!((c.s - b.s).norm() + (c.t - b.t).norm() + (c.l - b.l).norm() < 1e-11);
    assert!((c.origin - b.origin).norm() < 1e-9);
    assert!(tls::fit(&m, &vec![r[0].clone(); 8], 2.).is_err());
}
