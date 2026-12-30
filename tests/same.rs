use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::Session,
    io,
    native::{
        params::Point,
        restraint::{Restraints, inspect},
    },
};
fn read(card: &str) -> Result<Model> {
    io::read(
        "case.ins",
        &include_str!("../examples/Co110.res").replace("\nC13   1", &format!("\n{card}\nC13   1")),
    )
}
fn errs(m: &Model) -> Result<Vec<f64>> {
    let mut v = Restraints::new(m, true, &mut vec![])?.eval(&Point::new(m, vec![1.]));
    for e in &mut v {
        *e = e.abs()
    }
    v.sort_by(f64::total_cmp);
    Ok(v)
}
#[test]
fn shelxl_more_three_six_distances_and_hydrogens() -> Result<()> {
    // Co110, L.S. 0 MORE 3. Three bonds and two 1,3 distances.
    let m = read("SAME 0.03 0.05 C23 > C26")?;
    assert_eq!(m.same_refs[0], ["C13", "C14", "C15", "C16"]);
    let v = errs(&m)?;
    let expected = [
        0.00014856 / 0.05,
        0.00312980 / 0.05,
        0.00355961 / 0.03,
        0.00399781 / 0.03,
        0.00589794 / 0.03,
    ];
    assert_eq!(v.len(), 5);
    for (x, y) in v.iter().zip(expected) {
        assert!((x - y).abs() < 1e-6, "{v:?}")
    }
    let r = inspect(&m)?;
    assert_eq!(r["groups"][0]["quantity"], "equal-distance");
    assert_eq!(r["groups"][0]["sites"].as_array().unwrap().len(), 4);
    let file = io::write(&m, "res")?;
    assert!(file.contains("SAME 0.03 0.05 C23 C24 C25 C26\nC13 "));
    let m2 = io::read("test.res", &file)?;
    assert_eq!(m2.same_refs, m.same_refs);
    assert_eq!(errs(&m2)?, v);
    let reverse = read("SAME .015 C26 < C23")?;
    let fwd = read("SAME .015 .030 C26 C25 C24 C23")?;
    assert_eq!(errs(&reverse)?, errs(&fwd)?);
    Ok(())
}
#[test]
fn sort_rename_delete_and_undo_preserve_references() -> Result<()> {
    let mut s = Session::new("test", read("SAME 0.03 0.05 C23 > C26")?, None);
    let initial = errs(&s.state.model)?;
    s.command("name C14 C34 >> name C25 C35 >> sort C16")?;
    assert_eq!(s.state.model.same_refs[0][1], "C34");
    let saved = io::write(&s.state.model, "res")?;
    assert_eq!(saved.matches("SADI ").count(), 5);
    assert!(!saved.contains("SAME "));
    let m = io::read("test.res", &saved)?;
    assert_eq!(errs(&m)?, initial);
    s.command("kill C34")?;
    assert!(s.state.model.same_refs.is_empty());
    assert!(errs(&s.state.model)?.is_empty());
    s.command("undo")?;
    assert_eq!(errs(&s.state.model)?, initial);
    s.command("kill C35")?;
    assert!(s.state.model.same_refs.is_empty());
    Ok(())
}
#[test]
fn overlapping_distance_classes_and_card_deletion() -> Result<()> {
    let m = read("SAME 0.03 0.05 C23 > C26\nSAME 0.03 0.05 C24 > C27")?;
    assert_eq!(errs(&m)?.len(), 31);
    let mut s = Session::new("test", m, None);
    let i = s
        .state
        .model
        .cards
        .iter()
        .position(|l| l.starts_with("SAME "))
        .unwrap();
    s.command(&format!("delins {}", i + 1))?;
    assert_eq!(s.state.model.same_refs.len(), 1);
    assert_eq!(errs(&s.state.model)?.len(), 5);
    s.command("delins SAME")?;
    assert!(s.state.model.same_refs.is_empty());
    let old = |s: &Session| {
        s.state
            .model
            .atoms
            .iter()
            .map(|a| (a.key(), a.afix))
            .collect::<Vec<_>>()
    };
    let order = old(&s);
    s.command("same 2 C13 C14 C15 C16 C23 C24 C25 C26")?;
    assert_eq!(old(&s), order);
    assert_eq!(s.state.model.same_refs[0], ["C13", "C14", "C15", "C16"]);
    assert_eq!(errs(&s.state.model)?.len(), 5);
    Ok(())
}
#[test]
fn chiral_volume_follows_shelxl_labels_and_terminal_esds() -> Result<()> {
    let m = read(
        "CHIV 0.1 0.1 N21\nCHIV 0 .1 N11\nISOR .14 F21\nISOR .14 S21\nSIMU .034 F21 C21\nSIMU .034 C21 S21",
    )?;
    let v = inspect(&m)?;
    let t = &v["groups"];
    assert!((t[0]["current"].as_f64().unwrap() - 0.46468).abs() < 0.00001);
    assert!((t[1]["current"].as_f64().unwrap() + 0.9833).abs() < 0.0001);
    for (j, expected) in [0.28, 0.14, 0.068, 0.034].iter().enumerate() {
        assert_eq!(t[j + 2]["sigma"], *expected)
    }
    assert!(read("SAME C23 C24 C25 C26 C27 C28 C14 C15 C17 C18").is_err());
    Ok(())
}

#[test]
fn thermal_axes_and_bond_pairs_match_shelxl_more_three() -> Result<()> {
    let m = read(
        "SIMU 0.04 0.08 2.1 F21 F22 F23 C21 S21\nISOR 0.1 0.24 F21 S21\nDELU 0.01 0.02 F21 F22 F23 C21 S21",
    )?;
    let r = Restraints::new(&m, true, &mut vec![])?.eval(&Point::new(&m, vec![1.]));
    assert_eq!(r.len(), 46);
    let near = |actual: f64, expected: f64| {
        assert!(
            (actual - expected).abs() < 0.000051,
            "{actual} ≠ {expected}"
        )
    };
    for (actual, expected) in r
        .iter()
        .zip([0.0317, 0.0115, 0.0085, -0.0125, -0.0001, -0.0162])
    {
        near(actual * 0.08, expected)
    }
    for (actual, expected) in r[24..30]
        .iter()
        .zip([-0.0111, 0.0038, 0.0028, 0.0129, -0.0064, 0.0111])
    {
        near(actual * 0.24, expected)
    }
    for (actual, expected) in r[30..36]
        .iter()
        .zip([0.0017, -0.0025, 0.0013, 0.0039, -0.0011, -0.0042])
    {
        near(actual * 0.1, expected)
    }
    let global = read("SIMU")?;
    assert_eq!(errs(&global)?.len(), 34 * 6);
    Ok(())
}

#[test]
fn invalid_symmetry_cannot_change_a_restraint() -> Result<()> {
    let m = read("EQIV $1 X,-Y,Z\nDFIX 1.4 C24 C25_$1")?;
    assert!(inspect(&m).is_err());
    Ok(())
}
