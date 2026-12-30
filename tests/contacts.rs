use anyhow::Result;
use ariadne_studio::{crystal::*, edit::Session, geometry, packing_contacts};
#[test]
fn olex_ring_centres_and_normal_cone() -> Result<()> {
    let mut s = Session::example()?;
    let mut found = s.command("pipi -g")?.payload;
    let rings = found.as_array_mut().unwrap();
    assert_eq!(rings.len(), 2);
    for (x, (d, h)) in rings.iter().zip([(3.691, 1.349), (3.883, 1.196)]) {
        assert!((x["distance"].as_f64().unwrap() - d).abs() < 0.00051);
        assert!((x["slip"].as_f64().unwrap() - h).abs() < 0.00051);
    }
    assert_eq!(s.state.view.lines.len(), 2);
    s.command("undo")?;
    assert!(s.state.view.packing.extra.is_empty());
    let q = s.command("pisig -g")?.payload;
    let mut atoms = q
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r["atom"].as_str().unwrap().split('@').next().unwrap())
        .collect::<Vec<_>>();
    atoms.sort_unstable();
    assert_eq!(
        atoms,
        ["C13", "C14", "C15", "C25", "C26", "H14", "H25", "H26"]
    );
    let back = s.command("pisig -reverse")?.payload;
    let mut far = back
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x["atom"].as_str().unwrap())
        .collect::<Vec<_>>();
    far.sort();
    assert_eq!(far, ["F13@1_455", "O21@1_455"]);
    assert_eq!(
        s.command("pisig -both")?.payload.as_array().unwrap().len(),
        10
    );
    let scene = geometry::scene(&s.state.model, &s.state.view.packing)?;
    assert!(scene.atoms.len() > s.state.model.atoms.len());
    Ok(())
}
#[test]
fn half_benzene_across_inversion_and_nonclosing_polymer() -> Result<()> {
    let mut m = Model::new(
        "benzene",
        Cell::new([10., 10., 10., 90., 90., 90.])?,
        shelx_ops(1, &[])?,
    );
    for i in 0..3 {
        let a = i as f64 * std::f64::consts::PI / 3.;
        m.atoms.push(Atom::new(
            &format!("C{}", i + 1),
            "C",
            V::new(0.14 * a.cos(), 0.14 * a.sin(), 0.).map(|x| x.rem_euclid(1.)),
        ));
    }
    let mut s = Session::new("ring", m, None);
    let result = s.command("rings -r=C6 -g")?.payload;
    assert_eq!(result.as_array().unwrap().len(), 1, "{result}");
    assert_eq!(result[0].as_array().unwrap().len(), 6);
    s.command("sel rings C6")?;
    assert_eq!(s.state.selection.len(), 3);
    let mut m = Model::new(
        "chain",
        Cell::new([1.5, 10., 10., 90., 90., 90.])?,
        vec![Op::identity()],
    );
    m.atoms.push(Atom::new("C1", "C", V::zeros()));
    assert!(packing_contacts::cycles(&m, 12)?.is_empty());
    Ok(())
}

#[test]
fn tetrahedron_isotopes_mirror_and_ties() -> Result<()> {
    let mut m = Model::new(
        "hand",
        Cell::new([12., 12., 12., 90., 90., 90.])?,
        vec![Op::identity()],
    );
    let c = V::new(0.01, 0.5, 0.5);
    m.atoms.push(Atom::new("C1", "C", c));
    for (i, (x, d, v)) in [
        ("F", 1.38, [1., 1., 1.]),
        ("Cl", 1.75, [1., -1., -1.]),
        ("D", 1., [-1., 1., -1.]),
        ("H", 1., [-1., -1., 1.]),
    ]
    .into_iter()
    .enumerate()
    {
        let q = wrap(c + m.cell.inv * V::from(v).normalize() * d);
        m.atoms.push(Atom::new(&format!("{x}{i}"), x, q));
    }
    let mut s = Session::new("chiral.res", m, None);
    let q = s.command("rsa -d")?.payload;
    assert_eq!(q.as_array().unwrap().len(), 1);
    let priority = q[0]["priority"]
        .as_array()
        .unwrap()
        .iter()
        .map(|v| v.as_str().unwrap().split('@').next().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(priority, ["Cl1", "F0", "D2", "H3"]);
    assert_eq!(q[0]["rule"], "2");
    for a in &mut s.state.model.atoms {
        a.p = -a.p
    }
    let r = s.command("标注手性中心")?.payload;
    assert_ne!(r[0]["stereo"], q[0]["stereo"]);
    assert_eq!(s.state.view.tools.len(), 1);
    s.state.model.atoms[3].el = "H".into();
    assert!(s.command("rsa")?.payload.as_array().unwrap().is_empty());
    assert!(s.command("rsa -a")?.payload[0]["stereo"].is_null());
    Ok(())
}
#[test]
fn order_round_trip_and_renumber() -> Result<()> {
    use ariadne_studio::io;
    let mut s = Session::example()?;
    s.command("bondorder ar C13 C14 >> bondorder 2 C15 C16 >> sort name")?;
    let m = &s.state.model;
    assert_eq!(m.bond_orders.len(), 2);
    for fmt in ["mol", "sdf", "mol2", "res", "json", "cif"] {
        let txt = io::write(m, fmt)?;
        let n = io::read(fmt, &txt)?;
        let marked = n
            .bond_orders
            .iter()
            .filter(|&&(_, _, order)| order > 1)
            .copied()
            .collect::<std::collections::BTreeSet<_>>();
        assert_eq!(m.bond_orders, marked, "{fmt}");
    }
    let archive = ariadne_studio::report::full_cif(&s, false)?;
    assert!(io::cif::blocks(&archive)?[0].duplicates.is_empty());
    assert_eq!(m.bond_orders, io::read("work.cif", &archive)?.bond_orders);
    s.command("kill C14")?;
    assert_eq!(s.state.model.bond_orders.len(), 1);
    s.command("undo")?;
    s.command("bondorder auto C13 C14")?;
    assert_eq!(s.state.model.bond_orders.len(), 1);
    Ok(())
}
