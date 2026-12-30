use anyhow::Result;
use ariadne_studio::{edit::Session, reflections::Data};
use serde_json::json;
use std::sync::Arc;
#[test]
fn review_exclude_archive_and_restore_by_observation() -> Result<()> {
    let mut s = Session::example()?;
    let before = s.state.data()?.hkl()?;
    let preview = s.command("hklbrush")?.payload;
    let candidates = preview["candidates"].as_array().unwrap();
    let mut original = candidates
        .iter()
        .map(|r| r["source_row"].as_u64().unwrap())
        .collect::<Vec<_>>();
    original.sort_unstable();
    assert_eq!(original, [717, 718, 1302]);
    assert!(s.undo.is_empty());
    assert!(s.command("hklbrush -a -rows=1300").is_err());
    s.command("hklbrush -a -rows=717,1302")?;
    let data = s.state.data()?;
    assert_eq!(data.rows.iter().filter(|q| q.excluded).count(), 2);
    assert!(data.rows[716].excluded);
    assert!(!data.rows[717].excluded);
    let text = data.archive_hkl()?;
    let round = Data::parse("out.hkl", &text, 4)?;
    assert_eq!(round.rows.len(), 11963);
    assert!(round.rows[11962].excluded);
    assert_eq!(round.rows[11962].h, [1, -6, -1]);
    assert_eq!(round.rows[11962].sig, 1.48);
    assert_eq!(Data::parse("job.hkl", &data.hkl()?, 4)?.rows.len(), 11961);
    assert_eq!(s.command("TestHKLF")?.payload["matched"], 11961);
    s.command("undo")?;
    assert_eq!(s.state.data()?.hkl()?, before);
    Ok(())
}
#[test]
fn paired_reindexed_scaled_and_shuffled_data() -> Result<()> {
    let mut s = Session::example()?;
    let original = s.command("testhklf")?.payload;
    assert_eq!(original["profile_a"][0][0], 9010.);
    assert_eq!(original["matched"], 11963);
    assert_eq!(original["relative_difference_pct"], 0.);
    let d = Arc::make_mut(s.state.data.as_mut().unwrap());
    for q in &mut d.rows {
        let [h, k, l] = q.h;
        q.h = [k, -h, l];
        q.i *= 2.5;
        q.sig *= 2.5;
    }
    d.rows.reverse();
    let info = s.command("testhklf")?.payload;
    assert_eq!(info["matched"], 11963);
    assert_eq!(info["scale_b_to_a"], 2.5);
    assert_eq!(
        info["reindex_a_to_b"],
        json!([[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]])
    );
    assert!(info["relative_difference_pct"].as_f64().unwrap() < 1e-12);
    assert!(info["intensity_correlation"].as_f64().unwrap() > 0.99999999999);
    Ok(())
}
#[test]
fn read_custom_tables_and_keep_source_lines() -> Result<()> {
    let mut s = Session::example()?;
    s.originals.insert(
        "variable.txt".into(),
        Arc::new(b"header\n 1,2,-1,400,1.2,7\n# row skipped\n2,3,4,67.8,0.18,9\n".to_vec()),
    );
    s.command("HklImport variable.txt separator , converted.hkl -skip=1 -batch")?;
    assert_eq!(s.state.data()?.rows.len(), 2);
    assert_eq!(s.state.data()?.rows[1].batch, 9);
    assert_eq!(s.state.data()?.rows[1].source_row, Some(4));
    s.command("hklimport Co110.hkl fixed 4 4 4 8 8 sample.hkl")?;
    let fixed = s.state.data()?.hkl()?;
    s.command("hklimport Co110.hkl")?;
    assert_eq!(s.state.data()?.hkl()?, fixed);
    Ok(())
}
