use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::Session,
    io,
    native::observations::Observations,
    nonmero,
    reflections::{Data, Reflection},
    scattering::Scatter,
};
use serde_json::json;
use std::sync::atomic::AtomicBool;
fn partial() -> Result<(Model, Data)> {
    let m = io::read("frag.ins", include_str!("data/cone.ins"))?;
    let mut m = m;
    m.cell = Cell::new([10., 10.012, 9.996, 90., 90., 90.])?;
    let mut d = Data {
        format: 4,
        name: "case.hkl".into(),
        ..Default::default()
    };
    let sc = Scatter::new(&m)?;
    for a in -5i32..=5 {
        for b in -5..=5 {
            for c in -5..=5 {
                let h = [a, b, c];
                if h == [0; 3] {
                    continue;
                }
                // Close to a [111] twofold in a cubic metric. Only index sums
                // divisible by three coincide within the 0.005 A^-1 spot radius.
                let total = a + b + c;
                let y = if total % 3 == 0 {
                    sc.fc(h.map(|x| 2 * total / 3 - x)).norm_sqr()
                } else {
                    0.
                };
                let calc = 1.3 * (0.72 * sc.fc(h).norm_sqr() + 0.28 * y);
                d.rows.push(Reflection::new(h, calc, 0.1 + 0.01 * calc))
            }
        }
    }
    Ok((m, d))
}
#[test]
fn partial_rotation_holdout_and_conversion() -> Result<()> {
    let (m, d) = partial()?;
    let mut options = json!({"max_index":3,"tolerance":0.005});
    let info = nonmero::search(&m, &d, &options, &AtomicBool::new(false))?;
    let first = &info["laws"][0];
    eprintln!("best {first}");
    assert_eq!(first["direction"], json!([1, 1, 1]));
    assert!(first["positive_holdout"] == true && first["holdout_wr2"].as_f64().unwrap() < 1e-6);
    assert!((first["fraction"].as_f64().unwrap() - 0.28).abs() < 1e-8);
    let n = d
        .rows
        .iter()
        .filter(|q| q.h.iter().sum::<i32>() % 3 == 0)
        .count();
    assert_eq!(first["overlaps"], n);
    options["matrix"] = first["matrix"].clone();
    options["fraction"] = first["fraction"].clone();
    let mut m2 = m.clone();
    let hkl5 = nonmero::convert(&mut m2, &d, &options)?;
    assert_eq!(hkl5.rows.len(), d.rows.len() + n);
    let obs = Observations::new(&m2, &hkl5, &json!({"same_phase":true}))?;
    assert_eq!(obs.data.len(), d.rows.len());
    let sc = Scatter::new(&m2)?;
    let mut max = 0f64;
    for q in &obs.data {
        let y = q
            .components
            .iter()
            .map(|&(id, h)| 1.3 * obs.fractions[id] * sc.fc(h).norm_sqr())
            .sum::<f64>();
        max = max.max((y - q.row.i).abs());
    }
    assert!(max < 1e-7, "{max}");
    let mut s = Session::new("test.ins", m, Some(d));
    let cmd = s.command("testr -n=3 -d=0.005 -t=0.25")?;
    assert_eq!(cmd.payload["engine"], "rust");
    let line = first["matrix"]
        .as_array()
        .unwrap()
        .iter()
        .flat_map(|r| r.as_array().unwrap())
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(" ");
    s.command(&format!("partialtwin 0.28 {line}"))?;
    assert_eq!(s.state.data()?.format, 5);
    s.command("undo")?;
    assert_eq!(s.state.data()?.format, 4);
    Ok(())
}
#[test]
fn cannot_fit_copied_same_phase_without_signal_or_cancellation() -> Result<()> {
    let (mut m, d) = partial()?;
    let opts = json!({"matrix":[[1,0,0],[0,1,0],[0,0,1]]});
    assert!(nonmero::convert(&mut m, &d, &opts).is_err());
    assert!(nonmero::search(&m, &d, &json!({}), &AtomicBool::new(true)).is_err());
    Ok(())
}
