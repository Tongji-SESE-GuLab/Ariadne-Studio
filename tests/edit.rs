use anyhow::Result;
use ariadne_studio::{
    edit::{Session, select::atom_id},
    geometry, io, scattering,
};
use serde_json::json;
#[test]
fn edits_are_atomic_and_roundtrip() -> Result<()> {
    let mut s = Session::example()?;
    let n = s.state.model.atoms.len();
    let orig = s.state.model.atoms[0].p;
    let total = s.state.model.fvar.len();
    s.command("sel $M")?;
    assert_eq!(s.state.selection, vec![0]);
    s.command("sel near 2.6 CO")?;
    assert!(s.state.selection.len() >= 5);
    let a = s.command("envi 2.6 CO")?;
    assert_eq!(a.payload.as_array().unwrap().len(), 4);
    assert!(
        a.payload
            .as_array()
            .unwrap()
            .iter()
            .all(|v| v["to"].as_str().unwrap().starts_with('N'))
    );
    let a = s.command("dist CO N21")?;
    assert!((a.payload["value"].as_f64().unwrap() - 1.9723).abs() < 0.0001);
    let before = s.state.selection.clone();
    assert!(s.command("sel CO >> move 1 0 0 >> kill C99Z").is_err());
    assert_eq!(s.state.model.atoms[0].p, orig);
    assert_eq!(s.state.selection, before);
    assert!(s.undo.is_empty());
    s.command("sel C21 >> split 0.42 -r=eadp")?;
    assert_eq!(s.state.model.atoms.len(), n + 1);
    assert_eq!(s.state.model.fvar.len(), total + 1);
    s.command("fvar set 2 0.32")?;
    s.command("sadi C21A S21 S21 C21B")?;
    s.command("name C21A C31A")?;
    s.command("move 0 0.01 0 C31A")?;
    let m = &s.state.model;
    let res = io::write(m, "res")?;
    assert!(res.contains("SADI C31A S21 S21 C21B"));
    assert!(res.contains("EADP C31A C21B"));
    let q = io::read("model.res", &res)?;
    let a = &q.atoms[atom_id(&q, "C31A")?];
    let b = &q.atoms[atom_id(&q, "C21B")?];
    assert!((a.occ - 0.32).abs() < 1e-6 && (b.occ - 0.68).abs() < 1e-6);
    assert_eq!((a.part, b.part), (1, 2));
    assert!(a.sof.unwrap() > 20. && b.sof.unwrap() < -20.);
    s.command("kill C31A")?;
    assert!(!s.state.model.cards.iter().any(|x| x.contains("C31A")));
    s.command("undo")?;
    assert!(atom_id(&s.state.model, "C31A").is_ok());
    s.command("redo")?;
    assert!(atom_id(&s.state.model, "C31A").is_err());
    Ok(())
}
#[test]
fn periodic_pick_and_transform() -> Result<()> {
    let mut s = Session::example()?;
    let m = &s.state.model;
    let h = m.cell.params[0];
    let count = m.atoms.iter().filter(|a| !a.is_q()).count();
    let start = scattering::eval(m, s.state.data()?, true)?.r1_all;
    s.pick(&[json!({"site":0}), json!({"site":0,"shift":[1,0,0]})])?;
    let test = s.command("measure")?;
    assert!((test.payload["value"].as_f64().unwrap() - h).abs() < 1e-8);
    s.command("pack 0 1")?;
    let v = geometry::scene(&s.state.model, &s.state.view.packing)?;
    assert_eq!(v.atoms.len(), count * 2);
    s.command("asu >> reindex 0 1 0 1 0 0 0 0 -1")?;
    assert!((s.state.model.cell.params[1] - h).abs() < 1e-8);
    assert!((scattering::eval(&s.state.model, s.state.data()?, true)?.r1_all - start).abs() < 1e-8);
    s.command("undo")?;
    s.command("supercell 2 1 1")?;
    assert_eq!(s.state.model.atoms.len(), 4 * count);
    assert_eq!(s.state.model.ops.len(), 1);
    assert!(s.state.data.is_none());
    s.command("undo")?;
    assert!(s.state.data.is_some());
    Ok(())
}
#[test]
fn selections_and_commands() -> Result<()> {
    let mut s = Session::example()?;
    s.command("sel atoms where xatom.bai.z > 8")?;
    assert!(
        s.state
            .selection
            .iter()
            .all(|&i| s.state.model.atoms[i].z() > 8)
    );
    s.command("sel bonds where length > 1.9")?;
    assert!(s.state.selection.contains(&0));
    s.command("macro inspect sel $1 >> info")?;
    let ans = s.command("inspect CO")?;
    assert_eq!(ans.payload[0]["element"], "Co");
    s.command("setvar radius 3")?;
    let ans = s.command("envi ${radius} CO")?;
    assert!(ans.payload.as_array().unwrap().len() >= 6);
    assert!(s.command("alias recurse recurse").is_ok());
    assert!(s.command("recurse").is_err());
    let count = s.state.model.atoms.iter().filter(|a| a.is_h()).count();
    s.command("deselect >> delh")?;
    assert!(!s.state.model.atoms.iter().any(|a| a.is_h()));
    s.command("hadd")?;
    let restored = s.state.model.atoms.iter().filter(|a| a.is_h()).count();
    assert_eq!(restored, count);
    s.command("hide $H >> sort label")?;
    assert!(
        s.state
            .view
            .hidden
            .iter()
            .all(|&i| s.state.model.atoms[i].is_h())
    );
    Ok(())
}
