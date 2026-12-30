use ariadne_studio::{crystal::*, geometry, io};
#[test]
fn settings_and_shelx_centering() {
    let mut all = std::collections::BTreeSet::new();
    for g in GROUPS.iter() {
        let ops = group_ops(g);
        all.insert(g.no);
        for o in &ops {
            assert!(Op::parse(&o.xyz()).unwrap().eq_mod(o))
        }
        let (l, sym) = io::shelx::lattice(&ops);
        let copy = shelx_ops(l, &sym).unwrap();
        assert_eq!(copy.len(), ops.len(), "{}", g.xhm);
        assert!(
            ops.iter().all(|o| copy.iter().any(|p| p.eq_mod(o))),
            "{}",
            g.xhm
        );
    }
    assert_eq!(all.len(), 230);
}
#[test]
fn cobalt() {
    let m = io::read("Co110.res", include_str!("../examples/Co110.res")).unwrap();
    assert_eq!(m.atoms.iter().filter(|a| !a.is_q()).count(), 49);
    assert_eq!(m.atoms.iter().filter(|a| a.is_q()).count(), 5);
    assert_eq!(m.metrics.r1, Some(0.0312));
    assert_eq!(m.metrics.reflections, Some(4897));
    assert_eq!(m.ops.len(), 2);
    assert_eq!(m.formula(), "C16 H16 Co F6 N4 O4 S2");
    assert_eq!(m.atoms[0].el, "Co");
    for fmt in ["cif", "ins", "res", "json", "xyz", "mol", "mol2", "pdb"] {
        let s = io::write(&m, fmt).unwrap();
        let r = io::read(fmt, &s).unwrap_or_else(|e| panic!("{fmt} {e:#}"));
        assert_eq!(r.atoms.iter().filter(|a| !a.is_q()).count(), 49, "{fmt}");
        for (a, b) in m.atoms.iter().zip(&r.atoms).take(49) {
            assert_eq!(a.el, b.el, "{fmt}");
            assert!(
                (m.cell.a * a.p - r.cell.a * b.p).norm() < 0.001,
                "{fmt} {}",
                a.label
            );
            if ["cif", "res", "ins"].contains(&fmt) {
                assert!(
                    (a.u_cart(&m.cell) - b.u_cart(&r.cell)).norm() < 1e-6,
                    "{fmt} {}",
                    a.label
                )
            }
        }
    }
}
#[test]
fn special_position_and_fvar() {
    let s = "TITL test\nCELL 0.71073 8 8 8 90 90 90\nLATT 1\nSFAC Cu O\nFVAR 1.2 0.37\nCu1 1 10 10 10 10.5 0.025\nPART 1\nO1 2 0.2 0 0 21 0.04\nPART 2\nO2 2 0.23 0 0 -21 0.04\nHKLF 4\nEND";
    let m = io::read("test.ins", s).unwrap();
    assert_eq!(m.atoms[0].occ, 1.);
    assert_eq!(m.atoms[1].occ, 0.37);
    assert_eq!(m.atoms[2].occ, 0.63);
    let r = io::read("ins", &io::write(&m, "ins").unwrap()).unwrap();
    assert_eq!(r.atoms[2].sof, Some(-21.));
    assert_eq!(r.formula(), "Cu O2");
    let rows = geometry::contacts(&m, &[0], 3., true).unwrap();
    assert_eq!(rows.len(), 4);
}
#[test]
fn olex_examples() {
    let Ok(path) = std::env::var("S") else { return };
    for file in [
        "183/183.res",
        "water/water.ins",
        "sucrose/sucrose.cif",
        "sucrose/sucrose.res",
        "Co110/Co110.ins",
        "Co110/Co110.res",
        "THPP/thpp.res",
        "THPP/thpp.cif",
        "timmy/timmy.cif",
        "malbac/malbac.cif",
        "ZZULI2/ZZULI2.ins",
        "ZP2/ZP2.ins",
        "Periodic Table/Periodic Table.cif",
    ] {
        let bytes = std::fs::read(format!("{path}/{file}")).unwrap();
        let s = String::from_utf8_lossy(&bytes);
        let r = io::read(file, &s).unwrap_or_else(|e| panic!("{file} {e:#}"));
        let scene = geometry::scene(&r, &Default::default()).unwrap();
        println!(
            "{file} {} {} {} {}",
            r.group,
            r.atoms.len(),
            scene.bonds.len(),
            r.formula()
        );
        let a = io::read("res", &io::write(&r, "res").unwrap())
            .unwrap_or_else(|e| panic!("{file} {e:#}"));
        assert_eq!(a.ops.len(), r.ops.len());
        assert_eq!(a.atoms.len(), r.atoms.len());
        for (u, v) in a
            .atoms
            .iter()
            .filter(|a| !a.is_q())
            .zip(r.atoms.iter().filter(|a| !a.is_q()))
        {
            assert!(
                (u.occ - v.occ).abs() < 1e-5,
                "{file} {} {} {}",
                u.label,
                u.occ,
                v.occ
            )
        }
    }
}
