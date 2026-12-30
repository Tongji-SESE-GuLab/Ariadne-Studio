use anyhow::{Context, Result};
use ariadne_studio::{
    edit::{Session, language},
    engine::Config,
    io::shelx,
    service::Studio,
};
use serde_json::{Value, json};
#[test]
fn edit_intents_match_canonical_commands() -> Result<()> {
    let s = Session::example()?;
    for (line, command) in [
        ("固定 Co 的坐标", "fix xyz CO"),
        ("锁定CO的x坐标", "fix x CO"),
        ("释放所有钴原子的热参数", "free U CO"),
        ("请将 C12 的位置设为固定", "fix xyz C12"),
        ("C12.xyz=free", "free xyz C12"),
        ("C11.occ=60%", "occu 0.6 C11"),
        ("C11 的占位率改为 0.6", "occu 0.6 C11"),
        ("C11.Ueq=0.04", "setval ueq 0.04 C11"),
        ("C11.U23=-0.005", "setval u23 -0.005 C11"),
        (
            "把 C11 和 C12 的键长限制在 1.50 Å，标准差 0.02 Å",
            "DFIX 1.5 0.02 C11 C12",
        ),
        ("C11-C12=1.50±0.02", "DFIX 1.5 0.02 C11 C12"),
        ("C11-C12=1.50(2)", "DFIX 1.5 0.02 C11 C12"),
        ("D(C11,C12)=1.50(2)", "DFIX 1.5 0.02 C11 C12"),
        ("C11-C12=C13-C14", "SADI C11 C12 C13 C14"),
        ("C11-C12 与 C13-C14 等长", "SADI C11 C12 C13 C14"),
        ("C11-C12-C13=120±2", "restrain angle 120 2 C11 C12 C13"),
        (
            "C11-C12-C13-C14=-60±2",
            "restrain torsion -60 2 C11 C12 C13 C14",
        ),
        ("让 C11 和 C12 共用 ADP", "EADP C11 C12"),
        ("C11、C12 共享坐标", "EXYZ C11 C12"),
        ("让 C11 和 C12 占位互补", "fvar 0.5 C11 C12"),
        ("C11,C12,C13,C14 共面", "FLAT C11 C12 C13 C14"),
        ("显示 75% 热椭球", "style auto 75"),
        ("精修 12 轮", "refine 12"),
        ("用 Ariadne Pro 精修 8 次", "refine ariadne-pro 8"),
        ("用 Pro 精修 0 轮", "refine ariadne-pro 0"),
        ("查看 Rσ", "refstats"),
        ("删除氢原子", "delh"),
        ("计算差值图", "map diff"),
        ("补氢", "hadd"),
    ] {
        let plan = language::parse(&s.state, line)
            .with_context(|| line.to_owned())?
            .context(line.to_owned())?;
        assert_eq!(plan.command, command, "{line}");
        let p = language::interpret(&s, line).with_context(|| line.to_owned())?;
        assert_eq!(p["command"], command);
        let mut a = s.clone();
        let mut b = s.clone();
        if !matches!(command, "map diff" | "hadd") {
            let ar = a.command(line)?;
            let br = b.command(command)?;
            assert_eq!(ar.kind, br.kind, "{line}");
            assert_eq!(json!(a.state), json!(b.state), "{line}");
        }
    }
    Ok(())
}
#[test]
fn short_engine_names_and_cycle_counts_are_unambiguous() -> Result<()> {
    let mut s = Session::example()?;
    for (line, engine, n) in [
        ("refine pro 8", "ariadne-pro", 8),
        ("refine Ariadne Pro 4", "ariadne-pro", 4),
        ("refine 0 SHELXL", "shelxl", 0),
        ("refine Rust -shelx 12", "rust", 12),
        ("用 Pro 精修 0 轮", "ariadne-pro", 0),
    ] {
        let args = s.command(line)?.payload;
        assert_eq!(args["engine"], engine);
        assert_eq!(args["options"]["cycles"], n)
    }
    assert_eq!(s.command("engine pro refine {}")?.payload["engine"], "pro");
    for line in ["refine 1.5", "refine -1", "refine 501", "refine 0 1"] {
        assert!(s.command(line).is_err(), "{line}")
    }
    Ok(())
}
#[test]
fn preview_selection_atomicity_and_errors() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(
        Session::example()?,
        Config::default(),
        dir.path().to_owned(),
        true,
    )?;
    app.call("command", &json!({"line":"sel C11 C12"}))?;
    let before = app.call("state", &Value::Null)?;
    let line = "释放选中原子的热参数 >> 固定 Co 的坐标 >> C11.occ=0.6 >> C11-C12=1.50(2)";
    let r = app.call("interpret", &json!({"line":line}))?;
    let plan = &r["result"];
    assert_eq!(plan["added"], json!(["DFIX 1.5 0.02 C11 C12"]));
    assert_eq!(plan["sites"], json!(["C11", "C12", "CO"]));
    assert_eq!(app.call("state", &Value::Null)?, before);
    app.call("command", &json!({"line":line}))?;
    assert_eq!(app.session.undo.len(), 1);
    let m = &app.session.state.model;
    assert!(m.atoms[0].fixed[..3].iter().all(|x| *x));
    assert_eq!(m.atoms.iter().find(|a| a.label == "C11").unwrap().occ, 0.6);
    assert!(shelx::write(m, false)?.contains("DFIX 1.5 0.02 C11 C12"));
    app.session.command("undo")?;
    for line in [
        "固定 C999 的坐标",
        "不要固定 Co 的坐标",
        "固定 C11 和 不存在 的坐标",
        "C11-C12=1.5±0",
        "C11-C12=1.5 nm",
        "C11-C11=1.5",
        "C11.occ=240%",
        "精修 -2 轮",
        "隐藏除碳以外的原子",
        "C11-C12=1.4 >> 固定 QZZ 的坐标",
    ] {
        let before = json!(app.session.state);
        assert!(app.session.command(line).is_err(), "{line}");
        assert_eq!(json!(app.session.state), before);
    }
    assert!(app.tasks.is_empty());
    assert_eq!(app.session.revision, 3);
    app.session.command("sel none")?;
    assert!(app.session.command("固定选中原子的坐标").is_err());
    app.session.command("非氢原子各向异性")?;
    assert!(
        app.session
            .state
            .model
            .atoms
            .iter()
            .filter(|a| a.is_h())
            .all(|a| a.aniso.is_none())
    );
    Ok(())
}
#[test]
fn across_cell_shorthand_and_selected_images_preserve_eqiv() -> Result<()> {
    let mut s = Session::example()?;
    s.pick(&[
        json!({"site":0,"op":0,"shift":[0,0,0]}),
        json!({"site":0,"op":1,"shift":[0,1,0]}),
    ])?;
    let plan = language::interpret(&s, "选中的两个原子的距离限制在 2.5 Å")?;
    assert_eq!(plan["command"], "DFIX 2.5 CO CO@2_565");
    assert!(plan["added"][0].as_str().unwrap().starts_with("EQIV $"));
    assert!(plan["added"][1].as_str().unwrap().contains("_$"));
    s.command("DFIX 1.5 0.02 C11 C12 =\r\n C13 C14")?;
    assert_eq!(
        s.state.model.cards.last().unwrap(),
        "DFIX 1.5 0.02 C11 C12 C13 C14"
    );
    Ok(())
}
