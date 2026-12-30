use ariadne_studio::{
    crystal::*,
    edit::Session,
    io::mtz,
    reflections::{Data, Reflection},
};
#[test]
fn every_conventional_asu_maps_consistently() {
    for group in GROUPS.iter() {
        let ops = group_ops(group);
        for h in [[1, 3, 4], [0, 1, 0], [1, 1, 1], [0, -1, -1], [-3, 2, 9]] {
            let (expected, _) = mtz::asu(group, &ops, h).unwrap();
            for item in &ops {
                let k = item.reciprocal(h);
                let (actual, isym) = mtz::asu(group, &ops, k).unwrap();
                assert_eq!(actual, expected, "{} {h:?}", group.xhm);
                let r = ops[(isym - 1) / 2].inv().reciprocal(actual);
                assert_eq!(k, if isym % 2 == 1 { r } else { r.map(|x| -x) });
            }
        }
    }
}
#[test]
fn merged_anomalous_intensities_and_missing_half() {
    let m = Model::new(
        "Title",
        Cell::new([7., 8., 9., 90., 100., 90.]).unwrap(),
        group_ops(group("P21").unwrap()),
    );
    let d = Data {
        rows: vec![
            Reflection::new([1, 2, 3], -2., 1.),
            Reflection::new([-1, -2, -3], 12., 1.),
            Reflection::new([1, 1, 3], 4., 2.),
            Reflection::new([-1, 1, -3], 9., 1.),
        ],
        format: 4,
        ..Default::default()
    };
    let raw = mtz::write(&m, &d).unwrap();
    let session = Session::open(vec![("test.mtz".into(), raw.clone())], None).unwrap();
    let contents = session.state.data().unwrap();
    let rows = &contents.rows;
    assert_eq!(rows.len(), 3);
    assert_eq!(rows.iter().find(|q| q.h == [-1, -2, -3]).unwrap().i, 12.);
    assert_eq!(rows.iter().find(|q| q.h == [1, 2, 3]).unwrap().i, -2.);
    let mean = rows.iter().find(|q| q.h == [1, 1, 3]).unwrap();
    assert!((mean.i - 8.).abs() < 1e-6);
    assert!((mean.sig - 0.8f64.sqrt()).abs() < 1e-6);
    assert_eq!(session.state.model.group, m.group);
    assert!(mtz::read("invalid.mtz", &raw[..100]).is_err());
}

#[test]
fn unmerged_retains_friedel_indices_batch_and_order() {
    let m = Model::new(
        "Reciprocal ASU",
        Cell::new([7., 8., 12., 90., 98., 90.]).unwrap(),
        group_ops(group("P21/c").unwrap()),
    );
    let mut d = Data {
        format: 4,
        ..Default::default()
    };
    for (i, (h, b)) in [
        ([-1, -2, 3], 0),
        ([1, 2, -3], 3),
        ([-1, 2, 3], 8),
        ([-1, 2, 3], 8),
        ([1, -2, -3], -2),
    ]
    .into_iter()
    .enumerate()
    {
        let mut r = Reflection::new(h, i as f64 - 1., 0.25);
        r.batch = b;
        d.rows.push(r)
    }
    let raw = mtz::unmerged(&m, &d).unwrap();
    let (model, read) = mtz::read("unmerged.mtz", &raw).unwrap();
    assert_eq!(read.rows.len(), 5);
    assert_eq!(model.group, m.group);
    for (a, b) in d.rows.iter().zip(read.rows) {
        assert_eq!((a.h, a.batch, a.i, a.sig), (b.h, b.batch, b.i, b.sig))
    }
}
