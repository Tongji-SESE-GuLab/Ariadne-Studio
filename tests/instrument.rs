use ariadne_studio::{edit::Session, io, reflections::Data};
const P4: &str = "FILEID SAINT V8
TITLE  Example
CHEM   CHNOCo
CELL   13.123 14.1444 13.5834 90 115.1451 90 2282.378
CELLSD .0028 .0030 .0028 0 .0088 0 1.219
SOURCE GA 1.34138 1.34008 1.34399 2.0
CSIZE  .04 .04 .100 ? -103.15
MORPH block
CCOLOR violet
BRAVAIS Monoclinic(b-unique) P
REF1K H 1 2 3";
#[test]
fn instrument_header_and_temperature_roundtrip() {
    let mut s = Session::open(
        vec![
            ("x.hkl".into(), b"-1 0 0 117.5 10.7 1".to_vec()),
            ("x.p4p".into(), P4.as_bytes().to_vec()),
        ],
        None,
    )
    .unwrap();
    assert_eq!(s.command("p4p(CHEM)").unwrap().payload, "CHNOCo");
    let q = s.command("ExtractCell(x.p4p)").unwrap().message;
    assert_eq!(q.split(',').count(), 22);
    assert!(q.starts_with("P,13.123,14.1444,13.5834,90,115.1451,90,"));
    let m = &s.state.model;
    assert_eq!(m.wavelength, 1.34138);
    assert_eq!(m.cell_su()[4], 0.0088);
    assert_eq!(m.metadata["diffrn_ambient_temperature"], "170.0000");
    assert_eq!(m.sfac, ["C", "H", "N", "O", "Co"]);
    assert!(m.unit.is_empty());
    assert_eq!(s.state.data().unwrap().rows[0].i, 117.5);
    let out = io::read("test.p4p", &io::write(m, "p4p").unwrap()).unwrap();
    assert_eq!(m.cell.params, out.cell.params);
    assert_eq!(out.cell_su(), m.cell_su());
    assert_eq!(out.wavelength, m.wavelength);
    assert_eq!(out.metadata["diffrn_ambient_temperature"], "170.0000");
}
#[test]
fn indexed_reflections() {
    let xds = "!FORMAT=XDS_ASCII    MERGE=FALSE FRIEDEL'S_LAW=FALSE
!UNIT_CELL_CONSTANTS= 11 12 13 90 92.3 90
!SPACE_GROUP_NUMBER= 4
!X-RAY_WAVELENGTH= 0.979
!ITEM_H=3 !ITEM_K=1 !ITEM_L=2 !ITEM_IOBS=5 !ITEM_SIGMA(IOBS)=4
!END_OF_HEADER
1 -4 2 4.5 312.9
!END_OF_DATA";
    let s = Session::open(
        vec![("XDS_ASCII.HKL".into(), xds.as_bytes().to_vec())],
        None,
    )
    .unwrap();
    assert_eq!(s.state.model.group, "P 1 21 1");
    let d = s.state.data().unwrap();
    assert_eq!(d.rows[0].h, [2, 1, -4]);
    assert_eq!(d.rows[0].i, 312.9);
    let mut data = d.clone();
    data.rows[0].excluded = true;
    data.rows[0].batch = 4;
    let loaded = Data::parse("new.csv", &data.csv(), 4).unwrap();
    assert!(loaded.rows[0].excluded);
    assert_eq!(loaded.rows[0].batch, 4);
    let sca = "1\n-987\n11 12 13 90 90 90 P212121\n-1 2 0 32 3.1 14 2.2\n1 1 2 -999 -999 53 4.3";
    let s = Session::open(vec![("sc.sca".into(), sca.as_bytes().to_vec())], None).unwrap();
    assert_eq!(s.state.model.group, "P 21 21 21");
    let d = s.state.data().unwrap();
    assert_eq!(d.rows.len(), 3);
    assert_eq!(d.rows[1].h, [1, -2, 0]);
    assert_eq!(d.rows[2].i, 53.);
}

const CRS: &str = "TITLE test 13
CELL 0.71073 11 12 13 90 91.1 90
ZERR 2 0.01 0.02 0.01 0 0.1 0
LATT Monoclinic P
SPGR P21
SFAC C H O
UNIT 20 38 4
FACE 1 0 0 0.321
FACE -1 0 0 0.201
";
#[test]
fn crs_and_equivalent_reflections_keep_friedel_pairs_distinct() -> anyhow::Result<()> {
    use ariadne_studio::{engine::Config, service::Studio};
    use serde_json::json;
    let mut s = Session::open(
        vec![
            (
                "x.hkl".into(),
                b"1 2 3 200 2\n-1 2 -3 213 2\n-1 -2 -3 206 3\n1 -2 3 219 4\n1 2 -3 521 10".to_vec(),
            ),
            ("x.crs".into(), CRS.as_bytes().to_vec()),
        ],
        None,
    )?;
    assert_eq!(s.command("Crs(sg)")?.message, "P21");
    let m = io::read("cell.crs", &io::write(&s.state.model, "crs")?)?;
    assert_eq!(m.title, "test 13");
    assert_eq!(m.sfac, ["C", "H", "O"]);
    assert_eq!(m.unit, [20., 38., 4.]);
    assert_eq!(m.cell_su()[1], 0.02);
    assert_eq!(
        io::instrument::faces(&m)?,
        [([1, 0, 0], 0.321), ([-1, 0, 0], 0.201)]
    );
    let dir = tempfile::tempdir()?;
    let mut app = Studio::new(s, Config::default(), dir.path().to_owned(), true)?;
    for (eq, fr, expected) in [(false, false, 1), (true, false, 2), (true, true, 4)] {
        let response = app.call(
            "reflections",
            &json!({"hkl":[1,2,3],"equivalent":eq,"friedel":fr}),
        )?;
        let result = &response["result"];
        assert_eq!(result["count"], expected);
        assert_eq!(result["rows"][expected - 1]["index"], expected);
    }
    assert!(
        app.call("reflections", &json!({"hkl":[1,2],"equivalent":true}))
            .is_err()
    );
    Ok(())
}
#[test]
fn editing_crs_keeps_structure_and_validates_indexing() -> anyhow::Result<()> {
    use ariadne_studio::{engine::Config, service::Studio};
    use serde_json::json;
    let mut s = Session::example()?;
    let dir = tempfile::tempdir()?;
    let n = s.state.model.atoms.len();
    assert!(s.attach("x.crs", CRS.as_bytes().to_vec()).is_err());
    let raw = io::write(&s.state.model, "crs")? + "FACE 2 1 3 0.2\n";
    s.attach("x.crs", raw.as_bytes().to_vec())?;
    assert_eq!(io::instrument::faces(&s.state.model)?.len(), 1);
    let mut app = Studio::new(s, Config::default(), dir.path().to_owned(), true)?;
    app.call(
        "replace",
        &json!({"format":"crs","content":raw.replace("0.2\n","0.5\n")}),
    )?;
    assert_eq!(
        io::instrument::faces(&app.session.state.model)?,
        [([2, 1, 3], 0.5)]
    );
    assert_eq!(app.session.state.model.atoms.len(), n);
    assert!(io::read("x.crs", &(raw + "FACE 0 0 0 0.2\n")).is_err());
    Ok(())
}
