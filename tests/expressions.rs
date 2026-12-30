use ariadne_studio::{crystal::*, edit::Session, io, network, scattering};
use serde_json::json;

#[test]
fn evaluate_olex_style_functions_and_nested_expressions() {
    let mut s = Session::example().unwrap();
    assert_eq!(s.command("xf.au.GetAtomCount()").unwrap().payload, 54);
    assert_eq!(s.command("xf.au.GetAtomCount(Q)").unwrap().payload, 5);
    assert_eq!(
        s.command("echo xf.au.GetAtomName(1)").unwrap().message,
        "S21"
    );
    assert_eq!(
        s.command("echo xf.au.GetAtomType(1) xf.au.GetAtomAfix(11)")
            .unwrap()
            .message,
        "S 23"
    );
    assert_eq!(s.command("xf.au.GetAtomOccu(0)").unwrap().payload, 1.);
    assert_eq!(s.command("xf.au.GetCellSymm()").unwrap().message, "P-1");
    assert_eq!(
        s.command("echo xf.GetFormula()").unwrap().message,
        "C16 H16 N4 O4 F6 S2 Co1"
    );
    assert_eq!(s.command("cell(a)").unwrap().payload, 7.9999);
    let u = s.command("xf.au.GetAtomU(0)").unwrap().payload;
    assert!((u[0].as_f64().unwrap() - 0.017126).abs() < 1e-6);
    assert_eq!(s.command("xf.uc.MatrixCount()").unwrap().payload, 2);
    s.command("SetVar(my_atom,xf.au.GetAtomLabel(1))").unwrap();
    assert_eq!(
        s.command("echo ostr.tolower(getvar(my_atom))")
            .unwrap()
            .message,
        "s21"
    );
    assert_eq!(s.command("xf.exptl.Radiation()").unwrap().payload, 0.71073);
    assert_eq!(
        s.command("xf.au.GetAtomCrd(0)").unwrap().payload,
        json!([0.098916, 0.205438, 0.244647])
    );
    assert_eq!(
        s.command("xf.rm.MaxIndex()").unwrap().payload,
        json!([10, 12, 19])
    );
    assert!((s.command("xf.GetMu()").unwrap().payload.as_f64().unwrap() - 1.076356).abs() < 0.0001);
    println!(
        "F000 {} mu {}",
        s.command("xf.GetF000()").unwrap().message,
        s.command("xf.GetMu()").unwrap().message
    );
    s.command("sel xf.au.GetAtomLabel(1)").unwrap();
    assert_eq!(s.state.selection, vec![1]);
    let before = s.state.model.atoms[1].key();
    assert!(s.command("echo xf.au.SetAtomLabel(1,S37)").is_err());
    assert_eq!(s.state.model.atoms[1].key(), before);
    s.command("xf.au.SetAtomLabel(1,S37) >> xf.au.SetAtomPart(1,2)")
        .unwrap();
    assert_eq!(s.command("xf.au.GetAtomPart(1)").unwrap().payload, 2);
    s.command("undo").unwrap();
    assert_eq!(s.state.model.atoms[1].key(), before);
    assert_eq!(s.state.model.atoms[1].part, 0);
}
#[test]
fn site_occupancy_weight_and_dispersion() {
    let m=io::read("test.res","CELL 0.71073 8 10 12 90 90 90\nLATT 1\nSFAC Cu C\nUNIT 1 2\nCu1 1 0 0 0 10.5 0.02\nC1 2 .15 .2 .7 11 .01\nHKLF 4\nEND").unwrap();
    let mut s = Session::new("test.res", m, None);
    assert_eq!(s.command("xf.au.GetAtomOccu(0)").unwrap().payload, 0.5);
    let prev = scattering::Scatter::new(&s.state.model)
        .unwrap()
        .fc([1, 2, 3]);
    s.command("xf.au.SetAtomDisp(0,0,8)").unwrap();
    let after = scattering::Scatter::new(&s.state.model)
        .unwrap()
        .fc([1, 2, 3]);
    assert!((prev - after).norm() > 4.);
    s.command("xf.au.SetAtomLabel(0,Cu2)").unwrap();
    assert!(
        (scattering::Scatter::new(&s.state.model)
            .unwrap()
            .fc([1, 2, 3])
            - after)
            .norm()
            < 1e-7
    );
    s.command("xf.au.SetAtomOccu(0,0.25)").unwrap();
    assert_eq!(s.state.model.atoms[0].occ, 0.5);
    s.command("xf.au.NewAtom(O1,0.3,0.5,0.2)").unwrap();
    assert_eq!(s.command("xf.au.GetAtomType(2)").unwrap().message, "O");
}
#[test]
fn quotient_graph_rank() {
    for (p, n) in [
        ([10., 10., 10.], 0),
        ([1.51, 10., 10.], 1),
        ([1.51, 1.51, 10.], 2),
        ([1.51; 3], 3),
    ] {
        let mut m = Model::new(
            "Periodic",
            Cell::new([p[0], p[1], p[2], 90., 90., 90.]).unwrap(),
            vec![Op::identity()],
        );
        m.atoms.push(Atom::new("C1", "C", V::repeat(0.2)));
        let net = network::analyse(&m).unwrap();
        assert_eq!(net.components.len(), 1);
        assert_eq!(net.components[0].dimension, n);
    }
    let mut s = Session::example().unwrap();
    assert_eq!(s.command("xf.latt.IsPolymeric()").unwrap().payload, false);
}

#[test]
fn new_restraint_distinguishes_target_su_and_atom_indices() {
    let mut s = Session::example().unwrap();
    s.command("xf.rm.NewRestraint(DFIX,1.97,0,7,-s1=0.015)")
        .unwrap();
    s.command("xf.rm.NewRestraint RIGU 9 10 -s1=0.003 -s2=0.006")
        .unwrap();
    s.command("xf.rm.NewRestraint(DANG,2.5,C13,C15)").unwrap();
    for line in [
        "DFIX 1.97 0.015 CO N21",
        "RIGU 0.003 0.006 C21 C22",
        "DANG 2.5 C13 C15",
    ] {
        assert!(s.state.model.cards.iter().any(|x| x == line), "{line}");
    }
    for bad in [
        "xf.rm.NewRestraint(DFIX,1.9,0,1000)",
        "xf.rm.NewRestraint(SADI,0,7,-s1=-0.01)",
        "xf.rm.NewRestraint(DFIX,1.9,0,7,-s2=0.02)",
    ] {
        assert!(s.command(bad).is_err(), "{bad}");
    }
}
