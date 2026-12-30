use anyhow::Result;
use ariadne_studio::{
    edit::{Session, script},
    engine::Config,
    io, project,
    reflections::Data,
    report,
    service::Studio,
};
use serde_json::{Value, json};
use std::sync::Arc;

#[test]
fn scripts_share_the_cli_grammar_and_can_be_reviewed_without_edits() -> Result<()> {
    let mut s = Session::example()?;
    let src = "\u{feff}# prepare\n// demo\nmacro inspectpair sel $1 $2 >> dist $1 $2\ninspectpair CO N21\nDFIX 1.97 .02 = ! bonds\n CO N21 ! local\n显示 65% 热椭球\n";
    let input = script::lines(src)?;
    assert_eq!(input[2].0, 5);
    let copy = json!(s.state);
    let dir = tempfile::tempdir()?;
    s.gui = true;
    let mut studio = Studio::new(s, Config::default(), dir.path().into(), true)?;
    let p = json!({"source":src,"label":"配位检查","dry_run":true,"revision":1});
    let preview = studio.call("script", &p)?;
    assert_eq!(preview["preview"]["selection"], json!(["CO", "N21"]));
    assert_eq!(
        preview["result"]["payload"]["added"],
        json!(["DFIX 1.97 0.02 CO N21"])
    );
    assert_eq!(preview["result"]["payload"]["lines"][2]["number"], 5);
    assert_eq!(copy, json!(studio.session.state));
    let bad = json!({"source":format!("{src}DFIX 1.2 .1 CO NONEXISTENT")});
    let err = studio.call("script", &bad).unwrap_err();
    assert!(format!("{err:#}").contains("第 8 行"), "{err:#}");
    assert_eq!(copy, json!(studio.session.state));
    assert!(
        studio
            .session
            .command("LastError()")?
            .message
            .contains("第 8 行")
    );
    let mut q = p.clone();
    q["dry_run"] = json!(false);
    let applied = studio.call("script", &q)?;
    assert_eq!(applied["result"]["payload"], preview["result"]["payload"]);
    assert_eq!(studio.session.undo.len(), 1);
    assert_eq!(studio.session.state.view.ellipsoid, 65.);
    assert!(studio.call("script", &q).is_err());
    studio.session.command("undo")?;
    assert_eq!(copy, json!(studio.session.state));
    let args = json!({"path":"test.oxm","source":"sel $1 $2\ndist $1 $2"});
    studio.call("save-script", &args)?;
    assert!(studio.call("save-script", &args).is_err());
    let mut restored = project::restore(&project::serialize(&studio.session)?)?;
    let result = restored.command("script test.oxm CO N21")?;
    assert_eq!(result.payload["selection"], json!(["CO", "N21"]));
    assert!(
        result.payload["lines"][1]["message"]
            .as_str()
            .unwrap()
            .contains("1.972")
    );
    restored.command("undo")?;
    assert_eq!(copy["selection"], json!(restored.state.selection));
    for src in [
        "run 'refine pro'",
        "open sample.res",
        "run 'quit'",
        "echo hi\n@close",
        "script test.oxm CO",
    ] {
        let before = json!(restored.state);
        assert!(
            script::request(&mut restored, &json!({"source":src})).is_err(),
            "{src}"
        );
        assert_eq!(before, json!(restored.state));
    }
    Ok(())
}

#[test]
fn run_macros_process_callback_nested_calls_and_guarded_recursion() -> Result<()> {
    let mut s = Session::example()?;
    assert_eq!(s.command("Process('xf.au.GetAtomLabel(0)')")?.payload, "CO");
    assert_eq!(
        s.command("ostr.add('A',Process('xf.au.GetAtomLabel(0)'))")?
            .message,
        "ACO"
    );
    s.command("Run('name CO Co1 >> sel Co1')")?;
    assert_eq!(s.state.selection, vec![0]);
    s.command("undo")?;
    assert_eq!(s.state.model.atoms[0].key(), "CO");
    s.command("macro mark sel $1 $2 >> labels selection")?;
    s.command("macro restrainpair DFIX 1.97 .02 $1 $2")?;
    s.command("on pair mark >> on pair restrainpair")?;
    let before = json!(s.state);
    let a = s.command("Callback pair CO N21")?;
    assert_eq!(a.payload.as_array().unwrap().len(), 2);
    assert_eq!(s.state.selection.len(), 2);
    s.command("undo")?;
    assert_eq!(json!(s.state), before);
    s.command("off pair mark")?;
    assert_eq!(
        s.command("callback")?.payload["pair"],
        json!(["restrainpair"])
    );
    s.command("off pair")?;
    s.command("macro loop Run(loop)")?;
    assert!(s.command("loop").is_err());
    s.command("macro cyclic callback again")?;
    s.command("on again cyclic")?;
    assert!(s.command("callback again").is_err());
    s.originals
        .insert("test.oxm".into(), Arc::new(b"script test.oxm".to_vec()));
    assert!(s.command("script test.oxm").is_err());
    assert_eq!(s.command("XF.AU.GetAtomLabel(0)")?.message, "CO");
    Ok(())
}

#[test]
fn application_options_files_encoding_and_timings_are_project_local() -> Result<()> {
    let mut s = Session::example()?;
    s.command("file.MkDir(results) >> User results")?;
    assert_eq!(s.command("User()")?.payload, "/results");
    s.command("app.SetOption(colour=gray)")?;
    assert_eq!(s.command("app.OptValue(COLOUR)")?.payload, "gray");
    assert_eq!(s.command("app.OptValue(size,30)")?.payload, "30");
    assert_eq!(s.command("app.GetOpt(0)")?.payload, "colour=gray");
    assert_eq!(s.command("app.OptCount()")?.payload, 1);
    let path = s.command("app.SaveOptions()")?.message;
    let options: Value = serde_json::from_slice(s.project_file(&path)?)?;
    assert_eq!(options["options"]["colour"], "gray");
    for (i, b) in [
        vec![0x86, 0x4f, 0xd2, 0x6f, 0xb5, 0x59, 0xf7, 0x5b],
        vec![255],
        vec![0, 128],
        vec![0, 1, 2],
        vec![],
    ]
    .iter()
    .enumerate()
    {
        let raw = format!("source{i}.bin");
        s.originals.insert(raw.clone(), Arc::new(b.clone()));
        s.command(&format!("app.Encode(/{raw},e{i}.txt,85)"))?;
        if i == 0 {
            assert_eq!(&**s.project_file("e0.txt")?, b"HelloWorld")
        }
        s.command(&format!("app.Decode(e{i}.txt,d{i}.bin,85)"))?;
        assert_eq!(&**s.project_file(&format!("d{i}.bin"))?, b)
    }
    assert!(s.command("app.Decode(/Co110.res,bad.bin,85)").is_err());
    assert!(s.project_file("bad.bin").is_err());
    assert_eq!(s.command("IsCurrentLanguage(en;zh-CN)")?.payload, true);
    assert_eq!(s.command("TranslatePhrase(Refine)")?.payload, "精修");
    s.command("app.Profiling(on) >> app.Verbose(on) >> LogLevel(mf)")?;
    s.command("dist CO N21")?;
    assert!(
        !s.command("ProfileData()")?
            .payload
            .as_array()
            .unwrap()
            .is_empty()
    );
    s.command("flush output list.txt")?;
    let log = s.command("app.GetLogName()")?.message;
    assert!(std::str::from_utf8(s.project_file(&log)?)?.contains("dist CO N21"));
    let mut saved = project::restore(&project::serialize(&s)?)?;
    assert!(saved.runtime.times.is_empty());
    assert_eq!(saved.command("app.OptValue(colour)")?.payload, "gray");
    Ok(())
}

#[test]
fn extract_deposited_model_and_observations_from_original_block_in_one_edit() -> Result<()> {
    let s = Session::example()?;
    let cif = report::export(&s, "full-cif")?;
    let mut restored = Session::open(vec![("test.cif".into(), cif.clone())], None)?;
    restored.command("name CO Co7")?;
    let v = restored.command("@export archive")?;
    assert_eq!(v.payload["extracted"]["observations"], 11963);
    let model = io::read(
        "archive.res",
        std::str::from_utf8(restored.project_file("archive.res")?)?,
    )?;
    assert_eq!(model.atoms[0].key(), "CO");
    assert_eq!(restored.state.model.atoms[0].key(), "Co7");
    let intensities = Data::parse(
        "archive.hkl",
        std::str::from_utf8(restored.project_file("archive.hkl")?)?,
        4,
    )?;
    assert_eq!(intensities.rows.len(), 11963);
    assert!(restored.command("@export archive.hkl").is_err());
    restored.command("undo")?;
    assert!(restored.project_file("archive.res").is_err());
    restored.command("convert @ unsafe.res")?;
    assert!(restored.command("@export unsafe").is_err());
    assert!(restored.project_file("unsafe.hkl").is_err());
    let supplemental=b"data_empty\n_chemical_formula_sum 'C H4'\ndata_two\nloop_\n_refln_index_h\n_refln_index_k\n_refln_index_l\n_refln_F_squared_meas\n_refln_F_squared_sigma\n1 0 2 50 2\n3 1 0 96 3\n";
    restored
        .originals
        .insert("multi.cif".into(), Arc::new(supplemental.to_vec()));
    let row = restored.command("@export -from=multi.cif -dn=two")?;
    assert_eq!(row.payload["extracted"]["observations"], 2);
    let d = Data::parse(
        "two.hkl",
        std::str::from_utf8(restored.project_file("two.hkl")?)?,
        4,
    )?;
    assert_eq!(d.rows[1].i, 96.);
    Ok(())
}
