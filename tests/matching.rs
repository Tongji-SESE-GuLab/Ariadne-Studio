use ariadne_studio::{
    crystal::*,
    edit::Session,
    geometry, io,
    matching::{self, Options},
    native::params::{Point, Vars},
};
use nalgebra::{DVector, Rotation3};
use serde_json::json;
fn pair() -> Model {
    let mut m = Model::new(
        "NCS",
        Cell::new([26., 22., 14., 90., 95., 95.]).unwrap(),
        vec![Op::identity()],
    );
    let r = Rotation3::new(V::new(-0.35, 0.51, 0.12));
    let pts = [
        ("C", [0., 0., 0.]),
        ("F", [0., 1.34, 0.]),
        ("Cl", [-1.6, -0.64, 0.]),
        ("C", [1.21, -0.92, -0.12]),
        ("N", [1.86, -1.5, -1.23]),
        ("F", [1.7, -1.5, 0.98]),
    ];
    for (k, order) in [[0, 1, 2, 3, 4, 5], [4, 0, 3, 5, 2, 1]]
        .into_iter()
        .enumerate()
    {
        for (j, i) in order.into_iter().enumerate() {
            let (e, p) = pts[i];
            let p = if k == 0 {
                V::from(p)
            } else {
                r * V::from(p) + V::new(8., 5., 3.)
            };
            let mut a = Atom::new(&format!("{e}{}", k * 10 + j), e, m.cell.inv * p);
            a.sigma = Some(V::repeat(1e-5));
            m.atoms.push(a)
        }
    }
    m
}
#[test]
fn graph_then_rigid_fit_uses_connectivity() {
    let m = pair();
    let fit = matching::pair(
        &m,
        &[0, 8],
        Options {
            mass: true,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(fit.source, vec![7, 11, 10, 8, 6, 9]);
    assert!(fit.rmsd < 1e-10);
    let mut trial = m.clone();
    trial.atoms[11].p.x += 0.0008;
    let fit = matching::pair(&trial, &[0, 8], Options::default()).unwrap();
    assert!(fit.rmsd < 0.015 && fit.rmsd > 0.);
    assert!(fit.rmsd_su(&trial, &trial, false).unwrap() > 0.);
    let mut s = Session::new("demo", trial, None);
    s.command("match C0 C12 -a").unwrap();
    assert_eq!(s.state.view.overlays.len(), 1);
    s.command("match -u").unwrap();
    assert!(s.state.view.overlays.is_empty());
    s.command("same C0 C12").unwrap();
    assert!(
        s.state
            .model
            .cards
            .iter()
            .any(|l| l == "SAME C11 F15 Cl14 C12 N10 F13")
    );
    s.command("undo").unwrap();
    s.command("match C0 C12 -n=A").unwrap();
    assert_eq!(s.state.model.atoms[0].label, "C11A");
}
#[test]
fn noncrystallographic_group_derivatives_and_distances() {
    let mut s = Session::new("pair", pair(), None);
    s.command("constrain same group 2 C0 C12").unwrap();
    let m = io::read("ncs.res", &io::write(&s.state.model, "res").unwrap()).unwrap();
    let mut point = Point::new(&m, vec![1.]);
    let mut vars = Vars::new(&m, &mut point, &json!({}), &mut vec![]).unwrap();
    assert_eq!(vars.copies.len(), 1);
    let n = vars.names.len();
    let u = DVector::from_fn(n, |i, _| 0.03 * (i as f64).sin());
    for _ in 0..6 {
        point = point.step(&vars, &u, 1.);
        vars.update_jacobian(&point);
        let d = |i: usize, j: usize| (m.cell.a * (point.positions[i] - point.positions[j])).norm();
        assert!((d(0, 3) - d(7, 8)).abs() < 1e-9);
        let e = 1e-6;
        let a = point.step(&vars, &u, e);
        let b = point.step(&vars, &u, -e);
        for (i, s) in vars.sites.iter().enumerate() {
            let jac = s.xyz.iter().map(|&(j, v)| v * u[j]).sum::<V>();
            assert!((jac - (a.positions[i] - b.positions[i]) / (2. * e)).norm() < 1e-8)
        }
    }
    assert_eq!(geometry::direct_bonds(&m).len(), 10);
}
