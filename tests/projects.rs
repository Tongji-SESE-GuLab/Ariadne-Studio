use anyhow::Result;
use ariadne_studio::{edit::Session, project::*};
use std::sync::Arc;
#[test]
fn path_import_recovers_recorded_statistics_without_raw_intensities() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let res = dir.path().join("sample.RES");
    let cif = res.with_extension("CIF");
    std::fs::write(&res, include_bytes!("../examples/Co110.res"))?;
    let mut model = Session::example()?.state.model;
    model.metrics.r_int = Some(0.02892);
    model.metrics.wr2 = Some(0.08198);
    model.atoms[0].label = "OTHER".into();
    let content = ariadne_studio::io::write(&model, "cif")?;
    std::fs::write(&cif, &content)?;
    let load = || read_paths(std::slice::from_ref(&res), None);
    let s = load()?;
    assert_eq!(s.state.model.metrics.r_int, Some(0.02892));
    assert_eq!(s.state.model.metrics.wr2, Some(0.08198));
    assert_eq!(s.state.model.atoms[0].label, "CO");
    assert!(s.state.data.is_none());
    std::fs::write(&cif, content.replace("0.0312", "0.0888"))?;
    assert_eq!(load()?.state.model.metrics.r_int, None);
    std::fs::write(
        res.with_extension("HKL"),
        include_bytes!("../examples/Co110.hkl"),
    )?;
    assert_eq!(load()?.state.data()?.rows.len(), 11963);
    Ok(())
}
#[test]
fn project_recovers_model_reflections_and_history() -> Result<()> {
    let mut s = Session::example()?;
    let value = s.state.data()?.rows[0].i;
    s.command("sel CO >> save view cobalt")?;
    s.command("hkledit 1 42 2")?;
    s.command("name CO Co1")?;
    s.command("hide $H")?;
    s.command("undo")?;
    s.command("map diff 0.35")?;
    let archive = serialize(&s)?;
    let entries = Bundle::unpack(&archive)?;
    assert_eq!(entries.keys().filter(|k| k.starts_with("data/")).count(), 2);
    assert_eq!(
        entries["original/Co110.hkl"],
        include_bytes!("../examples/Co110.hkl")
    );
    let mut r = restore(&archive)?;
    assert_eq!(
        r.grid.as_ref().unwrap().values,
        s.grid.as_ref().unwrap().values
    );
    assert_eq!(r.grid.as_ref().unwrap().kind, s.grid.as_ref().unwrap().kind);
    assert_eq!(r.state.data()?.rows[0].i, 42.);
    assert!(Arc::ptr_eq(
        r.redo[0].state.data.as_ref().unwrap(),
        r.state.data.as_ref().unwrap()
    ));
    r.command("redo")?;
    assert_eq!(r.state.model.atoms[0].label, "Co1");
    r.command("undo")?;
    r.command("undo")?;
    assert_eq!(r.state.data()?.rows[0].i, value);
    r.command("load view cobalt")?;
    Ok(())
}
#[test]
fn archive_rejects_invalid_input_and_preserves_files() -> Result<()> {
    let mut a = Bundle::default();
    assert!(a.add("original/../escape", "x").is_err());
    let dir = tempfile::tempdir()?;
    let name = dir.path().join("模型.ariadne");
    atomic_save(&name, b"before", false)?;
    assert!(atomic_save(&name, b"after", false).is_err());
    assert_eq!(std::fs::read(&name)?, b"before");
    let s = Session::example()?;
    atomic_save(&name, &serialize(&s)?, true)?;
    assert_eq!(read_paths(&[name], None)?.state.data()?.rows.len(), 11963);
    Ok(())
}
