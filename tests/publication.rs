use anyhow::Result;
use ariadne_studio::{
    edit::Session,
    io::{cif, records},
    project::Bundle,
    publication, report,
};
use serde_json::json;
#[test]
fn archive_preserves_active_chemistry_and_orbit_information() -> Result<()> {
    let mut s = Session::example()?;
    let n = s.state.model.atoms.len();
    s.command("DFIX 1.399 0.018 C13 C14")?;
    s.command("Cif(_computing_data_collection, 'Local measurements')")?;
    s.command("hklexclude 0 0 1").ok();
    let zip = Bundle::unpack(&report::export(&s, "deposit")?)?;
    for name in [
        "structure.cif",
        "structure.res",
        "structure.hkl",
        "structure.fcf",
        "review.json",
        "tables.docx",
    ] {
        assert!(zip.contains_key(name), "{name}")
    }
    let c = &zip["structure.cif"];
    let blocks = cif::blocks(std::str::from_utf8(c)?)?;
    let b = &blocks[0];
    assert!(b.duplicates.is_empty());
    assert_eq!(records::matches_embedded(b, "res"), Some(true));
    assert_eq!(records::matches_embedded(b, "hkl"), Some(true));
    assert_eq!(b.val(&["computing_data_collection"]), "Local measurements");
    assert!(b.num("diffrn_measured_fraction_theta_max").unwrap() > 0.90);
    assert!(b.num("reflns_number_total").unwrap() > 4000.);
    assert_eq!(
        b.num("diffrn_reflns_limit_h_min").unwrap(),
        s.state.data()?.stats(&s.state.model, false)?["limits"][0][0]
            .as_f64()
            .unwrap()
    );
    let back = Session::open(vec![("sample.cif".into(), c.clone())], None)?;
    assert_eq!(
        back.state.model.atoms.len(),
        n,
        "{:?}",
        back.state.model.notes
    );
    assert!(
        back.state
            .model
            .cards
            .iter()
            .any(|s| s.starts_with("DFIX 1.399"))
    );
    assert_eq!(back.state.model.fvar, s.state.model.fvar);
    assert_eq!(back.state.data()?.rows.len(), s.state.data()?.rows.len());
    let zip2 = Bundle::unpack(&report::export(&back, "cifextract")?)?;
    assert_eq!(zip2["source.res"], zip["structure.res"]);
    Ok(())
}

#[test]
fn import_respects_grouped_metadata_and_current_model() -> Result<()> {
    let mut s = Session::example()?;
    let raw = "data_Q\n_exptl_crystal_colour yellow\n_computing_data_collection 'program x'\n_refine_ls_R_factor_gt 0.9\nloop_\n_audit_author_name\n_audit_author_address\n'Doe, Jane'\n;Dept. 1\nUniversity\n;\n'Doe, John' Lab\n";
    let version = s.revision;
    s.command("Cif _exptl_crystal_colour blue")?;
    s.attach("first.cif", raw.as_bytes().to_vec())?;
    assert_eq!(s.revision, version + 2);
    assert_eq!(s.state.model.metadata["exptl_crystal_colour"], "blue");
    assert_ne!(s.state.model.metrics.r1, Some(0.9));
    let before = json!(s.state.model.cif_tables);
    s.command("cifmerge first.cif -f -fields=_exptl_crystal_colour")?;
    assert_eq!(s.state.model.metadata["exptl_crystal_colour"], "yellow");
    assert_eq!(json!(s.state.model.cif_tables), before);
    let write = cif::write(&s.state.model);
    let block = cif::blocks(&write)?.remove(0);
    assert_eq!(block.col("audit_author_name"), ["Doe, Jane", "Doe, John"]);
    assert_eq!(
        block.col("audit_author_address"),
        ["Dept. 1\nUniversity", "Lab"]
    );
    assert!(s.command("Cif(_cell_length_a,5)").is_err());
    s.command("undo")?;
    assert_eq!(s.state.model.metadata["exptl_crystal_colour"], "blue");
    Ok(())
}

#[test]
fn edited_atom_table_beats_outdated_shelx_record() -> Result<()> {
    let s = Session::example()?;
    let text = report::full_cif(&s, true)?;
    let mut b = cif::blocks(&text)?.remove(0);
    b.cols.get_mut("atom_site_fract_x").unwrap()[0] = "0.31200(3)".into();
    let m = cif::model(&b)?;
    assert_eq!(m.atoms[0].p.x, 0.312);
    assert!(m.notes.iter().any(|v| v.contains("不一致")));
    b.cols.get_mut("shelx_hkl_file").unwrap()[0].push('X');
    assert_eq!(records::matches_embedded(&b, "hkl"), Some(false));
    Ok(())
}

#[test]
fn physical_limits_and_attachments_are_reviewable() -> Result<()> {
    let mut s = Session::example()?;
    s.command(
        "CIF _exptl_absorpt_correction_t_min 0.88 >> CIF _exptl_absorpt_correction_t_max 0.74",
    )?;
    let v = publication::summary(&s)?;
    assert!(
        v["alerts"]
            .as_array()
            .unwrap()
            .iter()
            .any(|issue| issue["code"] == "CIF.TRANS")
    );
    assert_eq!(v["hkl"], true);
    Ok(())
}
