use anyhow::{Context, Result};
use ariadne_studio::{
    edit::{Session, catalogue, language},
    engine::Config,
    service::Studio,
};
use serde_json::{Value, json};
use std::collections::BTreeSet;
#[test]
fn lookup_uses_terms_and_the_examples_use_real_sites() -> Result<()> {
    for (q, name) in [
        ("键长", "dfix"),
        ("RigU", "rigu"),
        ("Uij", "setval"),
        ("精修 刚性键", "delu"),
        ("中文 坐标", "exyz"),
        ("简写 占位", "occu occupancy"),
        ("aniso", "anis aniso"),
    ] {
        assert_eq!(catalogue::search(q)[0]["commands"], name, "{q}");
    }
    let rows = catalogue::search("");
    let mut keys = BTreeSet::new();
    let s = Session::example()?;
    for item in rows.as_array().unwrap() {
        let key = item["commands"].as_str().unwrap();
        assert!(keys.insert(key), "{key}");
        assert!(!item["help"].as_str().unwrap().is_empty());
        let text = item["alternate"].as_str().unwrap();
        if text.is_empty() {
            continue;
        }
        let example = item["usage"].as_str().unwrap();
        let plan = language::interpret(&s, text).with_context(|| text.to_owned())?;
        let original = language::interpret(&s, example).with_context(|| example.to_owned())?;
        assert!(
            matches!(plan["steps"][0]["syntax"].as_str(), Some("中文" | "简写")),
            "{text}"
        );
        // Defaults on e.g. SADI and FLAT can be intentionally implicit.
        if !matches!(
            key,
            "sadi"
                | "simu"
                | "flat"
                | "isor"
                | "adpinfo msdsview"
                | "sel select"
                | "map calcfourier"
        ) {
            let mut a = s.clone();
            let mut b = s.clone();
            if !plan["deferred"].as_bool().unwrap() {
                a.command(text)?;
                b.command(example)?;
                assert_eq!(
                    a.state.model.cards, b.state.model.cards,
                    "{text} vs {example}"
                );
                assert_eq!(
                    json!(a.state.model.atoms),
                    json!(b.state.model.atoms),
                    "{text} vs {example}"
                );
                assert_eq!(
                    json!(a.state.view),
                    json!(b.state.view),
                    "{text} vs {example}"
                );
            }
        }
        if matches!(key, "sadi" | "simu" | "flat" | "isor" | "adpinfo msdsview") {
            assert_eq!(plan["sites"], original["sites"], "{text}");
        }
    }
    Ok(())
}
#[test]
fn starred_commands_survive_reopening_and_stay_outside_history() -> Result<()> {
    let dir = tempfile::tempdir()?;
    let open = || {
        Studio::new(
            Session::example()?,
            Config::default(),
            dir.path().to_owned(),
            true,
        )
    };
    let edit = |app: &mut Studio, key: &str, on: bool| {
        app.call("favorite", &json!({"key":key,"enabled":on}))
    };
    let mut app = open()?;
    let before = app.call("changes", &Value::Null)?;
    edit(&mut app, "dfix", true)?;
    edit(&mut app, "dfix", true)?;
    assert_eq!(app.call("changes", &Value::Null)?, before);
    assert!(edit(&mut app, "nonsense", true).is_err());
    assert!(app.session.undo.is_empty());
    let mut app = open()?;
    assert_eq!(
        app.call("hello", &Value::Null)?["result"]["favorites"],
        json!(["dfix"])
    );
    edit(&mut app, "dfix", false)?;
    assert!(catalogue::favorites(dir.path()).is_empty());
    Ok(())
}
#[test]
fn preview_and_execute_keep_the_same_targets_and_ignore_shelx_comments() -> Result<()> {
    let mut s = Session::example()?;
    let line =
        "sel C12 C13 >> 固定选中的坐标 >> DFIX 1.5 0.02 = ! 连续行\r\nC12 C13 ! 注释 >> kill C13";
    let p = language::interpret(&s, line)?;
    assert_eq!(p["steps"].as_array().unwrap().len(), 3);
    assert_eq!(p["added"], json!(["DFIX 1.5 0.02 C12 C13"]));
    assert_eq!(p["selection"], json!(["C12", "C13"]));
    assert!(s.state.selection.is_empty());
    let mut version = s.clone();
    s.command(line)?;
    version.command(p["command"].as_str().unwrap())?;
    assert_eq!(json!(s.state), json!(version.state));
    assert_eq!(s.undo.len(), 1);
    assert!(s.command("C12-C13=1,5").is_err());
    Ok(())
}

#[test]
fn guide_covers_common_questions_and_script_functions() {
    for (q, name) in [
        ("如何约束键长？", "dfix"),
        ("热椭球怎么显示", "style"),
        ("怎么固定坐标", "fix"),
        ("xf.au.GetAtomType", "xf.au.getatomtype"),
        ("bond-", "delbond bond-"),
        ("导出图片", "pict picta"),
        ("怎么检查无序", "disorder splitcheck"),
        ("hklappend", "hklappend appendhkl"),
        ("mode occu", "mode occu"),
    ] {
        assert_eq!(catalogue::search(q)[0]["commands"], name, "{q}");
    }
}

#[test]
fn guide_examples_parse_and_apply_in_context() -> Result<()> {
    use ariadne_studio::{edit::transform, io};
    use std::sync::Arc;
    let base = Session::example()?;
    let p4p = io::write(&base.state.model, "p4p")?;
    let cif = io::write(&base.state.model, "cif")?;
    let mut bad = vec![];
    for row in catalogue::search("").as_array().unwrap() {
        let key = row["commands"].as_str().unwrap();
        assert!(!row["syntax"].as_str().unwrap().trim().is_empty(), "{key}");
        assert!(!row["detail"].as_str().unwrap().trim().is_empty(), "{key}");
        let mut s = base.clone();
        let word = key.split_whitespace().next().unwrap();
        match word {
            "on" => {
                s.command("macro detailpair dist CO N21")?;
            }
            "app.decode" => {
                s.command("app.Encode(Co110.res,model.z85,85)")?;
            }
            "@export" => {
                s.originals.insert(
                    "original.cif".into(),
                    Arc::new(ariadne_studio::report::export(&s, "full-cif")?),
                );
            }
            "xf.rm.updatecr" => {
                s.command("xf.rm.ShareADP F11 F12 -s")?;
            }
            "file.rename" | "file.delete" => {
                s.command("convert @ work.cif")?;
            }
            "refcycles" => {
                s.attach(
                    "Co110.lst",
                    b"+ SHELXL - CRYSTAL STRUCTURE REFINEMENT +
wR2 = 0.0920 before cycle 1 for 4897 data and 300 / 300 parameters
Mean shift/esd = 0.002 Maximum = -0.020 for z CO
wR2 = 0.0819, GooF = S = 1.047, Restrained GooF = 1.047 for all data
R1 = 0.0312 for 4121 Fo > 4sig(Fo) and 0.0410 for all 4897 data"
                        .to_vec(),
                )?;
            }
            "listing" => {
                s.attach("structure.lst",b"SHELXL - CRYSTAL STRUCTURE REFINEMENT\n R1 = 0.0312 for 4121 Fo > 4sig(Fo) and 0.0410 for all 4897 data".to_vec())?;
            }
            "ata.load" => {
                s.originals.insert(
                    "elements.ata".into(),
                    Arc::new(ariadne_studio::report::export(&s, "ata")?),
                );
            }
            "fitgroup" => {
                s.command("sel C13 C14 C15 C16")?;
            }
            "hadd" => {
                s.command("delh")?;
            }
            "kill" => {
                s.command("sel H14")?;
            }
            "undo" | "redo" => {
                s.command("name CO Co1")?;
                if word == "redo" {
                    s.command("undo")?;
                }
            }
            "asr" => {
                s.command("sg P1")?;
            }
            "match" | "ofiledel" | "ofileswap" | "mergefrag" => {
                let mut m = base.state.model.clone();
                if word == "ofileswap" {
                    s.state.data = None
                }
                if word == "mergefrag" {
                    m.atoms.truncate(2)
                }
                transform::overlay(&mut s.state, "copy.res", m)?;
            }
            "scalen" => {
                s.command("mpln C13 C14 C15 >> mpln C23 C24 C25")?;
            }
            "mask" => {
                s.command("kill $F")?;
            }
            "maskinfo" | "maskcontent" => {
                s.command("kill $F >> mask 1.2 .4 2")?;
            }
            "qadd" => {
                s.command("map diff")?;
            }
            "symmetrize" | "addse" => {
                s.command("clean >> p1")?;
            }
            "partialtwin" | "hklf5" | "hklsplit" | "detwin" => {
                s.command(
                    "sg P1 >> cellset 9 9 11 90 90 90 >> TWIN 0 1 0 1 0 0 0 0 -1 >> BASF 0.2",
                )?;
                if word == "hklsplit" {
                    s.command("hklf5")?;
                    // Add one isolated observation of the first domain.
                    let mut isolated =
                        ariadne_studio::reflections::Reflection::new([1, 1, 2], 120.5, 0.12);
                    isolated.batch = 1;
                    Arc::make_mut(s.state.data.as_mut().unwrap())
                        .rows
                        .push(isolated)
                }
            }
            "xf.dataname" | "cifmerge" => {
                s.originals
                    .insert("model.cif".into(), Arc::new(cif.as_bytes().to_vec()));
            }
            "crs" => {
                s.originals.insert(
                    "model.crs".into(),
                    Arc::new(io::write(&s.state.model, "crs")?.into_bytes()),
                );
            }
            "importmetadata" | "p4p" => {
                s.originals
                    .insert("model.p4p".into(), Arc::new(p4p.as_bytes().to_vec()));
            }
            k if k.starts_with("sponge.") => {
                s = Session::open(
                    vec![(
                        "nodes.ins".into(),
                        include_bytes!("../examples/sponge/nodes.ins").to_vec(),
                    )],
                    None,
                )?;
            }
            "tolman" => {
                s = Session::new(
                    "cone.ins",
                    io::read("cone.ins", include_str!("data/cone.ins"))?,
                    None,
                )
            }
            "load" => {
                s.command("save view front")?;
            }
            "adopt" => {
                s.pick(&[json!({"site":2,"op":1,"shift":[0,0,0]})])?;
            }
            _ => (),
        }
        let usage = row["usage"].as_str().unwrap();
        // Only dispatch to the transaction layer. Job and file requests are returned as events.
        if let Err(err) = s.command(usage) {
            bad.push(format!("{usage}: {err:#}"))
        }
    }
    assert!(bad.is_empty(), "{}", bad.join("\n"));
    Ok(())
}

#[test]
fn questions_and_pasted_syntax_find_the_right_topic_without_modifying_the_command_parser() {
    let examples = [
        ("怎么保存测量结果", "calcvars"),
        ("怎么旋转共享 ADP", "radp"),
        ("如何计算溶剂电子数", "voide"),
        ("怎么平移整个分子", "push"),
        ("如何把 RES 转为 CIF", "convert"),
        ("查看项目文件", "lstfs"),
        ("调整碳颜色", "color"),
        ("怎么改变原子颜色", "color"),
        ("关于热椭球", "style"),
        ("想看热椭球参数", "adpinfo"),
        ("显示 ADP", "adpinfo"),
        ("如何设置占有率", "occu"),
        ("怎么固定一个键长", "dfix"),
        ("如何限制两个原子的距离", "dfix"),
        ("如何测量键长", "dist"),
        ("怎么做无序", "disorder"),
        ("怎么画差值电子密度图", "map"),
        ("加氢命令", "hadd"),
        ("删除Q峰", "clean"),
        ("隐藏 Q 峰", "q"),
        ("去掉Q峰", "clean"),
        ("氢原子怎么加", "hadd"),
        ("补水氢", "hadd"),
        ("Q峰怎么删除", "clean"),
        ("怎么约束平面", "flat"),
        ("thermal ellipsoid", "style"),
        ("DFIX_12 1.47 0.01 C1 C2", "dfix"),
        ("dFix 1.5 0.02 C1 C2", "dfix"),
        ("C1-C2=1.5", "dfix"),
        ("dfxi", "dfix"),
        ("C1的占位率设为50%", "occu"),
        ("如何检查模型", "check"),
        ("增强刚性键", "rigu"),
        ("显示氢键", "hlinks"),
        ("怎么计算氢键", "hbond"),
        ("如何释放坐标", "free"),
        ("键长相同", "sadi"),
        ("XF.AU.GetAtomLabel(1)", "xf.au.getatomlabel"),
    ];
    let mut failed = vec![];
    for (q, expected) in examples {
        let hits = catalogue::search(q);
        let command = hits[0]["commands"].as_str().unwrap_or("-");
        if command.split_whitespace().next() != Some(expected) {
            failed.push(format!("{q} → {command}, want {expected}"))
        }
    }
    let mut s = Session::example().unwrap();
    assert!(s.command("dfxi 1.5 C12 C13").is_err());
    assert!(s.undo.is_empty());
    assert!(failed.is_empty(), "{}", failed.join("\n"))
}
