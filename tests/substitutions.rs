use anyhow::Result;
use ariadne_studio::{
    edit::{Session, select},
    io,
    native::ls::refine,
    project, report,
};
use serde_json::json;
use std::sync::atomic::AtomicBool;

#[test]
fn genuine_reflections_correct_swaps_after_refinement() -> Result<()> {
    let mut s = Session::example()?;
    let expected = [
        ("C27", "C", "O"),
        ("O11", "O", "C"),
        ("O12", "O", "C"),
        ("C17", "C", "O"),
    ];
    assert_eq!(s.command("fata -1")?.payload["suggestions"], 0);
    for &(name, _, wrong) in &expected {
        let i = select::atom_id(&s.state.model, name)?;
        let atom = &mut s.state.model.atoms[i];
        atom.el = wrong.to_owned();
        atom.label = format!("X{i}");
    }
    let fit = refine(
        &s.state.model,
        s.state.data()?,
        &json!({"cycles":4}),
        None,
        &AtomicBool::new(false),
        None,
    )?;
    s.state.model = fit.model;
    let before = s.state.model.clone();
    let preview = s.command("用差值图检查元素")?.payload;
    assert_eq!(preview["accepted"], false);
    assert_eq!(preview["suggestions"], 4);
    assert_eq!(json!(s.state.model), json!(before));
    let ids = preview["rows"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|r| r["change"] == true)
        .map(|r| {
            let i = r["site"].as_u64().unwrap() as usize;
            let initial = Session::example().unwrap().state.model;
            assert_eq!(r["candidate"], initial.atoms[i].el);
            assert!(
                r["gain"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .all(|v| v.as_f64().unwrap() > 2.)
            );
            i
        })
        .collect::<Vec<_>>();
    let cmd = preview["reapply"].as_str().unwrap();
    s.command("sel CO")?;
    assert!(s.command(&format!("{cmd} -sites=0")).is_err());
    assert_eq!(json!(s.state.model), json!(before));
    let part = s
        .command(&format!("{cmd} -sites={},{}", ids[0], ids[1]))?
        .payload;
    assert_eq!(part["suggestions"], 2);
    assert!(part["r1_comparison"][1].as_f64() < part["r1_comparison"][0].as_f64());
    for (i, (a, b)) in before.atoms.iter().zip(&s.state.model.atoms).enumerate() {
        assert_eq!(a.p, b.p);
        assert_eq!(a.occ, b.occ);
        assert_eq!(a.el != b.el, ids[..2].contains(&i));
    }
    s.command("undo")?;
    assert_eq!(json!(s.state.model), json!(before));
    s.command(&format!("ata.lock #{}", ids[0] + 1))?;
    let p = s.command(cmd)?.payload;
    assert_eq!(p["suggestions"], 3);
    assert_eq!(s.state.model.atoms[ids[0]].el, before.atoms[ids[0]].el);
    Ok(())
}

#[test]
fn reference_environment_reuse_and_undo() -> Result<()> {
    let mut s = Session::example()?;
    s.command("initata .")?;
    let n = s.state.library.len();
    assert!(n > 25);
    s.command("ata.digest .")?;
    assert_eq!(s.state.library.len(), n);
    let b = report::export(&s, "ata")?;
    let mut x = Session::open(
        vec![
            (
                "copy.res".to_owned(),
                io::write(&s.state.model, "res")?.into_bytes(),
            ),
            ("library.ata".to_owned(), b),
        ],
        None,
    )?;
    assert_eq!(x.state.library.len(), n);
    assert_eq!(x.command("ata.BAIDelta(3)")?.payload, 3);
    assert!(x.command("ata.Tolerance(0,0.2)").is_err());
    assert_eq!(x.command("ata.Tolerance()")?.payload, json!([0.03, 5.4]));
    let i = select::atom_id(&x.state.model, "O11")?;
    x.state.model.atoms[i].el = "N".into();
    let mut r = project::restore(&project::serialize(&x)?)?;
    let preview = r.command("vata O11")?.payload;
    assert_eq!(preview["rows"][0]["candidate"], "O");
    assert_eq!(r.state.model.atoms[i].el, "N");
    r.command("ata -geometry O11")?;
    assert_eq!(r.state.model.atoms[i].el, "O");
    r.command("undo")?;
    assert_eq!(r.state.model.atoms[i].el, "N");
    assert!(
        r.attach(
            "invalid.ata",
            br#"{"rows":[{"element":"C","neighbors":[6],"lengths":[],"angles":[]}]}"#.to_vec()
        )
        .is_err()
    );
    assert_eq!(r.state.library.len(), n);
    Ok(())
}
