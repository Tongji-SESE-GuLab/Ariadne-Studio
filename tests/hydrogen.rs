use ariadne_studio::{
    crystal::*,
    edit::{Session, select::atom_id},
    geometry, io,
};
use std::collections::BTreeSet;
#[test]
fn htab_equivalents_and_idempotent_cards() {
    let mut s = Session::example().unwrap();
    let first = s.command("htab 120 3.4").unwrap().payload;
    assert_eq!(first.as_array().unwrap().len(), 9);
    let cards = s.state.model.cards.clone();
    assert_eq!(cards.iter().filter(|x| x.starts_with("EQIV ")).count(), 5);
    assert_eq!(
        cards
            .iter()
            .filter_map(|l| l.strip_prefix("HTAB "))
            .collect::<BTreeSet<_>>(),
        [
            "C22 F21",
            "C22 O21_$1",
            "C25 O12_$2",
            "C28 F13_$3",
            "C12 F11",
            "C12 F11_$4",
            "C12 O11_$4",
            "C18 F23",
            "C18 O11_$5"
        ]
        .into_iter()
        .collect()
    );
    s.command("htab 3.4 120").unwrap();
    assert_eq!(s.state.model.cards, cards);
    s.command("htab 120 3.4 -g -c").unwrap();
    assert!(
        s.state
            .model
            .cards
            .iter()
            .any(|x| x == "RTAB CO C22 O21_$1")
    );
    assert!(
        geometry::scene(&s.state.model, &s.state.view.packing)
            .unwrap()
            .atoms
            .len()
            > 150
    )
}
#[test]
fn labels_rotate_and_distances_follow_afix() {
    let mut s = Session::example().unwrap();
    s.command("dfix 0.95 C24 H24 >> name H24 H24Z >> fixhl")
        .unwrap();
    assert!(s.state.model.cards.iter().any(|x| x == "DFIX 0.95 C24 H24"));
    let out = s.command("describe").unwrap();
    assert_eq!(out.payload["hydrogen_groups"].as_array().unwrap().len(), 10);
    s.command("updateafix neutron").unwrap();
    let d = s.command("measure C28 H28a").unwrap().payload["value"]
        .as_f64()
        .unwrap();
    assert!((d - 1.077).abs() < 1e-8);
    s.command("himp +0.01 C24").unwrap();
    s.command("refinehdist").unwrap();
    let txt = io::write(&s.state.model, "res").unwrap();
    assert!(txt.contains("AFIX 44 1.093000"));
    assert!(txt.contains("AFIX 138 1.077000"));
    let model = io::read("test.ins", &txt).unwrap();
    assert_eq!(model.atoms[atom_id(&model, "H22a").unwrap()].afix, 24);
}
#[test]
fn alcohol_methylene_and_water() {
    let mut model = Model::new(
        "test",
        Cell::new([10., 10., 10., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    for (l, e, p) in [
        ("C1", "C", [0., 0., 0.]),
        ("O1", "O", [0.143, 0., 0.]),
        ("C2", "C", [-0.05, 0.144, 0.]),
        ("O2", "O", [0.5, 0.5, 0.5]),
    ] {
        model.atoms.push(Atom::new(l, e, V::from(p)));
    }
    let mut s = Session::new("test", model, None);
    let ans = s.command("hadd -geometry").unwrap();
    assert_eq!(ans.payload["added"], 6);
    s.command("hadd water O2").unwrap();
    let a = &s.state.model.atoms;
    let pos = |i: usize| s.state.model.cell.a * a[i].p;
    let j = atom_id(&s.state.model, "O2").unwrap();
    assert!((geometry::angle(pos(j + 1), pos(j), pos(j + 2)).unwrap() - 104.5).abs() < 1e-6);
}
