use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::{Session, fragments},
    engine::Config,
    io,
    service::Studio,
};
use nalgebra::Rotation3;
use serde_json::json;
const XYZ: &str = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.23 0.930 0";
fn fresh() -> Result<Session> {
    let m = Model::new(
        "Fit",
        Cell::new([11., 13., 10., 77., 85., 94.])?,
        vec![Op::identity()],
    );
    Ok(Session::new("test.ins", m, None))
}
#[test]
fn import_xyz_restraint_geometry_and_undo() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(fresh()?, Config::default(), dir.path().to_owned(), false)?;
    let reply=app.call("importfrag",&json!({"files":[{"name":"guest.xyz","content":XYZ}],"options":["-at=0.2,0.4,0.45","-p=2","-o=0.6","-d"]}))?;
    assert_eq!(reply["result"]["payload"]["restraints"], 3);
    let s = &mut app.session;
    let m = &s.state.model;
    assert_eq!(s.state.selection, [0, 1, 2]);
    assert_eq!(s.state.view.mode, "fit");
    assert!(m.atoms.iter().all(|a| a.part == 2 && a.occ == 0.6));
    assert!((m.atoms.iter().map(|a| a.p).sum::<V>() / 3. - V::new(0.2, 0.4, 0.45)).norm() < 1e-10);
    assert!(m.cards.iter().any(|x| x == "DFIX 0.96000 0.02 O1 H2"));
    assert!(
        m.cards
            .iter()
            .any(|x| x.starts_with("DANG ") && x.ends_with("H2 H3"))
    );
    let start = m.atoms[0].p;
    s.command("fitmove 1 2 3")?;
    let m = &s.state.model;
    assert!((m.cell.a * (m.atoms[0].p - start) - V::new(1., 2., 3.)).norm() < 1e-10);
    s.command("undo")?;
    assert_eq!(s.state.model.atoms[0].p, start);
    s.command("undo")?;
    assert!(s.state.model.atoms.is_empty());
    assert!(s.state.model.cards.is_empty());
    Ok(())
}
#[test]
fn adp_and_cartesian_geometry_follow_pose_and_roundtrip() -> Result<()> {
    let mut s = fresh()?;
    let mut source = io::read("guest.xyz", XYZ)?;
    let u = M::new(0.027, 0.008, 0.005, 0.008, 0.04, 0.009, 0.005, 0.009, 0.022);
    source.atoms[0].aniso = Some(source.cell.cif_u(u));
    fragments::import(&mut s.state, &source, "water", None, &["-p=0", "-d"])?;
    s.command("fitmove 0 0 0 0 0 90 -s=0.63")?;
    let m = &s.state.model;
    assert_eq!(m.atoms.len(), 6);
    assert_eq!(m.cards.len(), 6);
    assert_eq!(s.state.selection, [3, 4, 5]);
    let r = Rotation3::new(V::z() * std::f64::consts::FRAC_PI_2).into_inner();
    assert!((m.atoms[3].u_cart(&m.cell) - r * u * r.transpose()).norm() < 1e-10);
    assert!((m.cell.a * (m.atoms[4].p - m.atoms[3].p) - V::y() * 0.96).norm() < 1e-10);
    let copy = io::read("copy.res", &io::write(m, "res")?)?;
    for i in 0..3 {
        assert!((copy.atoms[i].occ - 0.63).abs() < 1e-8);
        assert!((copy.atoms[i + 3].occ - 0.37).abs() < 1e-8);
        assert_eq!((copy.atoms[i].part, copy.atoms[i + 3].part), (1, 2));
    }
    s.command("fvar set 2 0.27")?;
    assert!((s.state.model.atoms[5].occ - 0.73).abs() < 1e-8);
    Ok(())
}

#[test]
fn frag_block_and_alignment_follow_anchor_rmsd() -> Result<()> {
    let mut s = fresh()?;
    let source = fragments::read_block(
        "FRAG 1 1 1 1 90 90 90\nC1 1 0 0 0\nC2 1 1.4 0 0\nO1 2 0 1.2 0\nFEND",
    )?;
    fragments::import(&mut s.state, &source, "flat", None, &["-a=6", "-keep"])?;
    for (i, p) in [V::new(3., 4., 5.), V::new(3., 5.4, 5.), V::new(1.8, 4., 5.)]
        .into_iter()
        .enumerate()
    {
        let mut q = Atom::new(&format!("Q{}", i + 1), "Q", s.state.model.cell.inv * p);
        q.peak = Some(1.);
        s.state.model.atoms.push(q)
    }
    let bad = s.command("fitmove 0 1 0 C1 C2");
    assert!(bad.is_err());
    assert_eq!(s.state.model.atoms[0].p, V::zeros());
    let a = s.command("fitgroup C1 C2 O1 -- Q1 Q2 Q3")?;
    assert!(a.payload["rmsd"].as_f64().unwrap() < 1e-10);
    for i in 0..3 {
        assert!((s.state.model.atoms[i].p - s.state.model.atoms[i + 3].p).norm() < 1e-10)
    }
    Ok(())
}

#[test]
fn imported_part_can_split_as_a_unit_preserving_total_occupancy() -> Result<()> {
    let mut s = fresh()?;
    let source = io::read("water.xyz", XYZ)?;
    fragments::import(&mut s.state, &source, "water", None, &["-o=0.7", "-d"])?;
    s.command("MODE FIT -s=0.63")?;
    assert_eq!(s.state.view.mode, "fit -s=0.63");
    assert_eq!(s.describe()?["fit_sites"], json!([0, 1, 2]));
    let before = json!(s.state);
    assert!(s.command("fitmove 0 1 0 O1 H2 -s=0.6").is_err());
    assert_eq!(json!(s.state), before);
    s.command("fitmove 1 0 0 0 0 90 -s=0.63")?;
    let m = io::read("again.res", &io::write(&s.state.model, "res")?)?;
    assert_eq!(m.cards.iter().filter(|q| q.starts_with("DFIX ")).count(), 4);
    assert_eq!(m.cards.iter().filter(|q| q.starts_with("DANG ")).count(), 2);
    for i in 0..3 {
        assert_eq!((m.atoms[i].part, m.atoms[i + 3].part), (1, 2));
        assert!((m.atoms[i].occ - 0.441).abs() < 1e-6);
        assert!((m.atoms[i + 3].occ - 0.259).abs() < 1e-6);
    }
    s.command("undo")?;
    assert_eq!(json!(s.state), before);
    Ok(())
}

#[test]
fn dragging_past_a_rider_does_not_steal_the_hydrogen() -> Result<()> {
    let mut s = fresh()?;
    let m = &mut s.state.model;
    m.atoms.push(Atom::new("C1", "C", V::zeros()));
    let mut h = Atom::new("H1", "H", m.cell.inv * V::x() * 0.95);
    h.afix = 43;
    h.u_link = Some(-1.2);
    m.atoms.push(h);
    m.atoms
        .push(Atom::new("O1", "O", m.cell.inv * V::x() * 1.66));
    let previous = m.atoms[1].p;
    s.command("sel O1 >> mode fit")?;
    assert_eq!(s.describe()?["fit_sites"], json!([2]));
    s.command("fitmove 0.1 1 0")?;
    assert_eq!(s.state.model.atoms[1].p, previous);
    s.command("fitmove 0.1 1 0 C1")?;
    let m = &s.state.model;
    assert!((m.cell.a * (m.atoms[1].p - m.atoms[0].p) - V::x() * 0.95).norm() < 1e-10);
    Ok(())
}
