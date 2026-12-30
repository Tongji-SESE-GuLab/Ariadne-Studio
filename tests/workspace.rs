use anyhow::Result;
use ariadne_studio::{edit::Session, engine::Config, io, project, service::Studio};
use serde_json::json;
use std::sync::Arc;

#[test]
fn original_and_generated_revisions_survive_archive() -> Result<()> {
    let mut s = Session::example()?;
    let source = s.originals["Co110.hkl"].clone();
    s.command(
        "file.MkDir('输出 甲') >> file.ChDir('输出 甲') >> file.Copy(../Co110.hkl,原始.hkl)",
    )?;
    assert_eq!(s.undo.len(), 1);
    assert!(Arc::ptr_eq(s.project_file("原始.hkl")?, &source));
    s.command("file.Rename(原始.hkl,新版.hkl)")?;
    s.command("kill C12 >> convert @ 编辑后.res >> copy -d /Co110.res 起点.cif")?;
    let count = |s: &Session, f: &str| -> Result<usize> {
        Ok(io::read(f, &String::from_utf8_lossy(s.project_file(f)?))?
            .atoms
            .iter()
            .filter(|a| !a.is_q())
            .count())
    };
    assert_eq!(count(&s, "编辑后.res")? + 1, count(&s, "起点.cif")?);
    assert_eq!(s.command("file.Which Co110.hkl")?.payload, "/Co110.hkl");
    assert_eq!(
        s.command("file.ListDirForGUI(.,*.cif)")?.payload,
        "起点.cif<-/输出 甲/起点.cif"
    );
    assert_eq!(
        s.command("file.AbsolutePath(../Co110.hkl)")?.payload,
        "/Co110.hkl"
    );
    assert_eq!(
        s.command("file.RelativePath(/Co110.hkl)")?.payload,
        "../Co110.hkl"
    );
    s.command("fs.clear *.hkl")?;
    assert!(s.project_file("新版.hkl").is_err());
    s.command("undo")?;
    let bytes = project::serialize(&s)?;
    let bundle = project::Bundle::unpack(&bytes)?;
    assert_eq!(
        bundle
            .values()
            .filter(|b| b.as_slice() == source.as_slice())
            .count(),
        1
    );
    assert!(bundle.contains_key("files/输出 甲/编辑后.res"));
    let mut saved = project::restore(&bytes)?;
    assert_eq!(s.project_index()?, saved.project_index()?);
    assert!(Arc::ptr_eq(
        saved.project_file("新版.hkl")?,
        &saved.originals["Co110.hkl"]
    ));
    saved.command("redo")?;
    assert!(saved.project_file("新版.hkl").is_err());
    saved.command("undo")?;
    saved.command("undo")?;
    saved.command("undo")?;
    assert_eq!(
        saved.project_file("原始.hkl")?.as_slice(),
        source.as_slice()
    );
    assert!(saved.project_file("编辑后.res").is_err());
    Ok(())
}

#[test]
fn collisions_and_nested_effects_rollback() -> Result<()> {
    let mut s = Session::example()?;
    for cmd in [
        "file.Delete(Co110.hkl)",
        "file.Copy(Co110.hkl,../take.hkl)",
        "file.Copy(Co110.hkl,/a/b.hkl)",
        "file.MkDir(Co110.res)",
        "file.Copy(Co110.hkl,copy.hkl) >> file.Rename(copy.hkl,Co110.res)",
        "file.Exists(file.Copy(Co110.hkl,copy.hkl))",
        "convert @ Co110.res",
        "file.MkDir(tmp) >> file.ChDir(tmp) >> convert @ ../../bad.cif",
    ] {
        assert!(s.command(cmd).is_err(), "{cmd}");
        assert_eq!(s.state.workspace.cwd, "/");
        assert!(s.state.workspace.files.is_empty());
        assert!(s.undo.is_empty())
    }
    s.command("file.Copy(Co110.hkl,temp.hkl)")?;
    s.command("undo")?;
    s.attach("temp.hkl", s.originals["Co110.hkl"].as_ref().clone())?;
    assert!(s.originals.contains_key("1-temp.hkl"));
    Ok(())
}
#[test]
fn script_time_and_variables() -> Result<()> {
    let mut s = Session::example()?;
    assert_eq!(
        s.command("time.FormatDateTime(0,'UTC:ddd MMM dd hh:mm:ss yyyy')")?
            .payload,
        "Thu Jan 01 00:00:00 1970"
    );
    assert_eq!(
        s.command("time.FormatDateTime(951827696,'UTC:dddd dd MMMM yyyy hh:mm:ss')")?
            .payload,
        "Tuesday 29 February 2000 12:34:56"
    );
    assert_eq!(
        s.command("time.FormatDateTime(1710112233,time.DF())")?
            .message
            .len(),
        19
    );
    assert!(s.command("file.Age(Co110.hkl,time.DF())")?.message.len() == 19);
    s.command("SetVar(trial_1,6) >> SetVar(trial_2,8) >> SetVar(user,abc)")?;
    assert_eq!(
        s.command("LstVar TRIAL_?")?.payload,
        json!({"trial_1":"6","trial_2":"8"})
    );
    Ok(())
}

#[test]
fn structured_file_names_do_not_become_macros() -> Result<()> {
    let tmp = tempfile::tempdir()?;
    let mut a = Studio::new(
        Session::example()?,
        Config::default(),
        tmp.path().to_owned(),
        false,
    )?;
    let path = "/对照 1 >> kill C12.cif";
    a.call(
        "manage-file",
        &json!({"action":"convert","source":"@","target":path}),
    )?;
    let bytes = a.download(&json!({"format":"project-file","source":path}))?;
    assert!(
        io::read("cif", &String::from_utf8(bytes)?)?
            .atoms
            .iter()
            .any(|x| x.label == "C12")
    );
    let list = a.call("project-files", &json!({}))?;
    assert_eq!(list["result"]["entries"].as_array().unwrap().len(), 3);
    let id = a.id.clone();
    a.call("manage-file", &json!({"action":"open","source":path}))?;
    assert_ne!(a.id, id);
    Ok(())
}
