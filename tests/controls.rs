use ariadne_studio::{
    crystal::*,
    edit::Session,
    io,
    native::{
        params::{Point, Vars},
        restraint::Restraints,
    },
};
use serde_json::json;

fn residuals(m: &Model) -> Vec<f64> {
    let p = Point::new(m, vec![1.]);
    Restraints::new(m, true, &mut vec![]).unwrap().eval(&p)
}

#[test]
fn same_atom_across_cell_constrains_correct_image() {
    let mut s = Session::example().unwrap();
    s.pick(&[json!({"site":0}), json!({"site":0,"shift":[1,0,0]})])
        .unwrap();
    s.command("dfix 7.9999 0.03").unwrap();
    assert!(
        s.state
            .model
            .cards
            .iter()
            .any(|x| x == "DFIX 7.9999 0.03 Co Co_$1" || x == "DFIX 7.9999 0.03 CO CO_$1")
    );
    let m = &s.state.model;
    let mut p = Point::new(m, vec![1.]);
    let mut notes = vec![];
    let vars = Vars::new(m, &mut p, &json!({}), &mut notes).unwrap();
    let rs = Restraints::new(m, true, &mut notes).unwrap();
    let (val, j) = rs.jacobian(&p, &vars);
    assert!(val.norm() < 1e-9);
    assert!(j.norm() < 1e-6);
    s.command("dfix 7.90 0.01 Co Co@1_655").unwrap();
    assert_eq!(
        s.state
            .model
            .cards
            .iter()
            .filter(|x| x.starts_with("EQIV"))
            .count(),
        1
    );
    assert!((residuals(&s.state.model)[1] - 9.99).abs() < 1e-6)
}

#[test]
fn generic_geometry_and_thermal_restraints_restore() {
    let mut s = Session::example().unwrap();
    let q = s.command("angle N21 CO N22").unwrap().payload["value"]
        .as_f64()
        .unwrap();
    let t = s.command("torsion N21 CO N22 C23").unwrap().payload["value"]
        .as_f64()
        .unwrap();
    s.command(&format!("restrain angle {} 2 N21 CO N22", q + 2.))
        .unwrap();
    s.command(&format!("restrain dihedral {} 3 N21 CO N22 C23", t + 363.))
        .unwrap();
    s.command("restrain adp volume C22 C24 C26 >> restrain adp ueq 0.03 0.005 CO")
        .unwrap();
    let data = io::write(&s.state.model, "ins").unwrap();
    let m = io::read("job.ins", &data).unwrap();
    let v = residuals(&m);
    assert_eq!(v.len(), 5);
    assert!((v[0] + 1.).abs() < 1e-5 && (v[1] + 1.).abs() < 1e-5);
    assert!((v[4] - (m.atoms[0].u - 0.03) / 0.005).abs() < 1e-6);
    s.command("constrain xyz F11 F12 >> constrain u F11 F12")
        .unwrap();
    assert!(s.state.model.cards.iter().any(|l| l.starts_with("EADP ")));
    assert!(s.state.model.cards.iter().any(|l| l.starts_with("EXYZ ")));
}

#[test]
fn distinguish_octrahedral_cis_and_trans_distances() {
    let mut m = Model::new(
        "PF6",
        Cell::new([9., 9., 9., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    m.atoms.push(Atom::new("P1", "P", V::repeat(0.5)));
    for i in 0..6 {
        m.atoms.push(Atom::new(
            &format!("F{}", i + 1),
            "F",
            V::repeat(0.5) + V::ith(i / 2, if i % 2 == 0 { 1.6 } else { -1.6 }) / 9.,
        ))
    }
    let mut s = Session::new("pf6", m, None);
    s.command("sadi P1").unwrap();
    let shp = s
        .state
        .model
        .cards
        .iter()
        .filter(|l| l.starts_with("SADI "))
        .map(|l| l.split_whitespace().count() / 2)
        .collect::<Vec<_>>();
    assert_eq!(shp.len(), 3);
    assert!(shp.contains(&6) && shp.contains(&12) && shp.contains(&3));
    assert!(residuals(&s.state.model).iter().all(|v| v.abs() < 1e-9));
}

#[test]
fn missing_ring_and_nested_hydrogen_groups() {
    let mut m = Model::new(
        "ring",
        Cell::new([20., 20., 20., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    for i in 0..3 {
        let a = i as f64 * std::f64::consts::PI / 3.;
        m.atoms.push(Atom::new(
            &format!("C{}", i + 1),
            "C",
            V::repeat(0.5) + V::new(a.cos(), a.sin(), 0.) * 1.39 / 20.,
        ))
    }
    let mut s = Session::new("test", m, None);
    s.command("sel C1 C2 C3 >> afix 66 1,2,3").unwrap();
    assert_eq!(s.state.model.atoms.len(), 6);
    let coords = s.state.model.atoms.iter().map(|a| a.p).collect::<Vec<_>>();
    for (a, b) in coords.iter().zip(coords.iter().cycle().skip(1)) {
        assert!(((s.state.model.cell.a * (a - b)).norm() - 1.39).abs() < 1e-7)
    }
    let mut s = Session::example().unwrap();
    s.command("afix 66 -n C26").unwrap();
    let res = io::write(&s.state.model, "res").unwrap();
    assert!(res.contains("AFIX 65"));
    let m = io::read("co.res", &res).unwrap();
    let spec = ariadne_studio::native::rigid::specifications(&m).unwrap();
    assert_eq!(spec.len(), 1);
    assert_eq!(spec[0].0.len(), 6);
    let result = ariadne_studio::native::ls::refine(
        &m,
        s.state.data().unwrap(),
        &json!({"cycles":3}),
        None,
        &std::sync::atomic::AtomicBool::new(false),
        None,
    )
    .unwrap();
    assert!(result.model.metrics.r1.unwrap() < 0.1);
    s.command("afix 0 C26").unwrap();
    assert!(
        ariadne_studio::native::rigid::specifications(&s.state.model)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn restraint_check_finds_the_worst_symmetry_pair_and_uses_report_rows() -> anyhow::Result<()> {
    let mut s = Session::example()?;
    s.command(
        "DFIX 10.04 0.02 N11 N21@2_555 CO N21@2_555 >> RIGU 0.004 CO N11 N21 >> ISOR 0.1 F11",
    )?;
    let rev = s.revision;
    let report = s.command("检查精修限制")?.payload;
    let group = &report["groups"][0];
    assert_eq!(group["rows"], 2);
    assert_eq!(report["rows"], 17);
    assert!((group["current"].as_f64().unwrap() - 8.21762).abs() < 1e-5);
    assert!((group["final_max"].as_f64().unwrap() - 91.11917).abs() < 1e-5);
    assert_eq!(group["sites"][0]["label"], "CO");
    assert_eq!(group["sites"][1]["label"], "N21");
    assert_eq!(group["sites"][1]["op"], 1);
    assert_eq!(s.revision, rev);
    s.pick(group["sites"].as_array().unwrap())?;
    s.command("calcvars add -")?;
    let value = ariadne_studio::measure::values(&s.state.model)[0]["value"]
        .as_f64()
        .unwrap();
    assert!((group["current"].as_f64().unwrap() - value).abs() < 1e-9);
    assert!(
        (residuals(&s.state.model).iter().map(|z| z * z).sum::<f64>()
            - report["final"].as_f64().unwrap())
        .abs()
            < 1e-6
    );
    Ok(())
}
