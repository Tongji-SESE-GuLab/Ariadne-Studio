use ariadne_studio::{
    crystal::*,
    edit::Session,
    io, recognize,
    reflections::{Data, Reflection},
    scattering::Scatter,
    symmetry,
};
use serde_json::json;
use std::sync::atomic::AtomicBool;
#[test]
fn recover_origin_and_project_full_cell() {
    let mut session = Session::example().unwrap();
    let start = session.state.model.clone();
    let count = session.state.data.as_ref().unwrap().rows.len();
    session.command("p1 >> origin 0.1334 -0.274 0.367").unwrap();
    assert_eq!(session.state.model.atoms.len(), 98);
    let found = recognize::recognize(&session.state.model, 0.02, true).unwrap();
    assert_eq!(found.candidates[0].0.no, 2);
    session.command("symmetrize").unwrap();
    let end = &session.state.model;
    assert_eq!(end.group, start.group);
    assert_eq!(end.atoms.len(), 49);
    let a = Scatter::new(&start).unwrap();
    let b = Scatter::new(end).unwrap();
    for r in session.state.data.as_ref().unwrap().rows.iter().step_by(81) {
        assert!((a.fc(r.h).norm() - b.fc(r.h).norm()).abs() < 1e-8);
    }
    assert_eq!(session.state.data.as_ref().unwrap().rows.len(), count);
}
#[test]
fn systematic_absences_and_genuine_equivalents() {
    let mut s = Session::example().unwrap();
    let out = s.command("sge").unwrap().payload;
    assert_eq!(out["groups"][0]["group"], "P -1");
    assert_eq!(out["p1"], 8841);
    assert_eq!(out["friedel"], 4897);
    let m = Model::new(
        "P1",
        Cell::new([9., 11., 12., 90., 103., 90.]).unwrap(),
        vec![Op::identity()],
    );
    let target = Model::new(
        "reference",
        m.cell.clone(),
        group_ops(group("P21/c").unwrap()),
    );
    let mut data = Data {
        format: 4,
        ..Default::default()
    };
    for h in -5..=5 {
        for k in -7..=7 {
            for l in -6..=6 {
                let a = [h, k, l];
                if a == [0; 3] {
                    continue;
                }
                let y = if target.is_absent(a) {
                    0.
                } else {
                    10. + ((h * h + 14 * k * k + 4 * l * l + 7 * h * l).abs() % 90) as f64
                };
                data.rows.push(Reflection::new(a, y, 1.))
            }
        }
    }
    let o = json!({"groups":["P 1","P 21/c","P 21/m","P 21/n","P 21 21 21"]});
    let v = symmetry::rank(&m, &data, &o, &AtomicBool::new(false)).unwrap();
    assert_eq!(v["groups"][0]["number"], 14);
    assert_eq!(v["groups"][0]["group"], "P 1 21/c 1");
    assert_eq!(v["groups"][0]["violations"], 0);
    assert_eq!(v["metric_rejected"][0]["group"], "P 21 21 21");
}
#[test]
fn niggli_primitive_conserve_cartesian_and_reciprocal_geometry() {
    let m=io::read("case.res","CELL 0.71073 14 10 12 90 109 90\nZERR 8 .001 .001 .001 0 .01 0\nLATT 7\nSYMM -X,Y,1/2-Z\nSFAC Cu C\nUNIT 8 8\nTWIN -1 0 0 0 -1 0 0 0 -1 2\nBASF 0.15\nCu1 1 .135 .341 .225 11 .03 .024 .018 .002 -.004 .001\nC1 2 .15 .2 .32 11 .01\nHKLF 4\nEND").unwrap();
    let mut d = Data {
        format: 4,
        ..Default::default()
    };
    for h in [
        [1, 1, 0],
        [2, 0, 4],
        [1, 3, 4],
        [4, 2, 4],
        [0, 0, 1],
        [1, 0, 1],
    ] {
        d.rows.push(Reflection::new(h, 12., 0.33))
    }
    for cmd in ["primitive -a", "niggli -a"] {
        let mut s = Session::new("case.res", m.clone(), Some(d.clone()));
        let before = m.cell.closest(m.atoms[0].p - m.atoms[1].p).2;
        s.command(cmd).unwrap();
        let q = &s.state.model;
        let after = q.cell.closest(q.atoms[0].p - q.atoms[1].p).2;
        assert!((before - after).abs() < 1e-8);
        assert!((q.cell.volume * 2. - m.cell.volume).abs() < 1e-7);
        assert_eq!(q.ops.len(), 4);
        assert_eq!(q.z, 4.);
        assert_eq!(q.unit, vec![4., 4.]);
        let prior = Scatter::new(&m).unwrap();
        let now = Scatter::new(q).unwrap();
        assert_eq!(s.state.data.as_ref().unwrap().rows.len(), 5);
        for (a, b) in d.rows.iter().zip(&s.state.data.as_ref().unwrap().rows) {
            assert!((m.cell.d(a.h) - q.cell.d(b.h)).abs() < 1e-8);
            assert!((prior.fc(a.h) - now.fc(b.h) * 2.).norm() < 1e-8);
        }
        let encoded = io::write(q, "cif").unwrap();
        let round = io::read("cell.cif", &encoded).unwrap();
        assert_eq!(round.ops.len(), q.ops.len());
        s.command("undo").unwrap();
        assert_eq!(s.state.model.ops.len(), 8);
    }
}
