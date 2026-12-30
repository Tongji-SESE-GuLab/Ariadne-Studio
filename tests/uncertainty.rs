use ariadne_studio::{
    crystal::*,
    edit::Session,
    geometry::{Replica, identity},
    io::{self, cif},
    native::ls,
    uncertainty::GeometrySu,
};
use serde_json::json;
use std::sync::{Arc, atomic::AtomicBool};
#[test]
fn cif_su_carries_fractional_and_thermal_fields() {
    assert!((cif::su("0.0123(14)e-1") - 0.00014).abs() < 1e-12);
    assert_eq!(cif::with_su(0.0123495, 0.00031, 6, false), "0.01235(31)");
    let mut m = Session::example().unwrap().state.model;
    let a = &mut m.atoms[0];
    a.sigma = Some(V::new(0.000045, 0.00003, 0.000121));
    a.occ_su = Some(0.0004);
    a.u_su = Some(0.000025);
    a.aniso_su = Some([0.000045; 6]);
    let text = cif::write(&m);
    let copy = io::read("model.cif", &text).unwrap();
    let a = &copy.atoms[0];
    assert!((a.sigma.unwrap().z - 0.000121).abs() < 1e-12);
    assert!((a.occ_su.unwrap() - 0.0004).abs() < 1e-12);
    assert!((a.aniso_su.unwrap()[4] - 0.000045).abs() < 1e-12);
    assert!((copy.cell_su()[0] - 0.0002).abs() < 1e-10);
    assert!(GeometrySu::new(&copy).volume().is_some());
}
#[test]
fn same_site_is_perfectly_correlated_across_periodic_images() {
    let mut m = Model::new(
        "test",
        Cell::new([10., 9., 7., 90., 90., 90.]).unwrap(),
        group_ops(group("P -1").unwrap()),
    );
    let mut a = Atom::new("O1", "O", V::new(0.1, 0., 0.));
    a.sigma = Some(V::new(0.002, 0., 0.));
    m.atoms.push(a);
    let original = Replica::new(&m, 0, identity(&m), [0; 3]);
    let translated = Replica::new(&m, 0, identity(&m), [1, 0, 0]);
    let inv = Replica::new(&m, 0, 1, [0; 3]);
    let u = GeometrySu::new(&m);
    assert!(
        u.measure(&[&original, &translated])
            .is_none_or(|x| x < 1e-10)
    );
    assert!((u.measure(&[&original, &inv]).unwrap() - 0.04).abs() < 1e-9);
    m.xyz_cov = Some(Arc::new(vec![4e-6, 0., 0., 0., 0., 0.]));
    let e = GeometrySu::new(&m);
    assert!((e.measure(&[&original, &inv]).unwrap() - 0.04).abs() < 1e-9);
}
#[test]
fn refined_su_reaches_measurement_and_table() {
    let mut s = Session::example().unwrap();
    let fit = ls::refine(
        &s.state.model,
        s.state.data().unwrap(),
        &json!({"cycles":4}),
        None,
        &AtomicBool::new(false),
        None,
    )
    .unwrap();
    s.state.replace_model(fit.model);
    let a = s.command("dist CO N21").unwrap();
    let su = a.payload["su"].as_f64().unwrap();
    assert!((0.0002..0.02).contains(&su));
    let text = ariadne_studio::report::full_cif(&s, false).unwrap();
    let block = cif::blocks(&text).unwrap().remove(0);
    assert!(
        block
            .col("geom_bond_distance")
            .iter()
            .any(|value| (cif::su(value) - su).abs() < 0.0001)
    );
    assert!(block.col("geom_angle").iter().any(|v| cif::su(v) > 0.));
}
