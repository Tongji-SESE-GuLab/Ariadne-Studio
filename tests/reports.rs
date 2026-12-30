use anyhow::Result;
use ariadne_studio::{edit::Session, io, project::Bundle, report};
#[test]
fn reports_reopen() -> Result<()> {
    let mut s = Session::example()?;
    let b = report::export(&s, "full-cif")?;
    let blocks = io::cif::blocks(std::str::from_utf8(&b)?)?;
    assert!(blocks[0].col("geom_bond_distance").len() > 40);
    let reload = Session::open(vec![("struct.cif".into(), b)], None)?;
    assert_eq!(reload.state.data()?.rows.len(), 11963);
    assert_eq!(reload.state.model.formula(), s.state.model.formula());
    s.name = "<script>alert(0)</script>.res".into();
    let html = String::from_utf8(report::export(&s, "html")?)?;
    assert!(!html.contains("<script>"));
    assert!(html.contains("1.9723"));
    assert!(html.contains("Amplitude scale OSF"));
    assert!(html.contains("0.434500000"));
    assert!(html.contains("Weighting instruction"));
    let doc = Bundle::unpack(&report::export(&s, "docx")?)?;
    let xml = std::str::from_utf8(&doc["word/document.xml"])?;
    assert!(xml.contains("1.9723"));
    assert!(xml.matches("<w:tbl>").count() >= 6);
    let files = Bundle::unpack(&report::export(&s, "bundle")?)?;
    assert!(
        files.contains_key("model.hkl")
            && files.contains_key("model.fcf")
            && files.contains_key("model.cif")
    );
    Ok(())
}
