use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::Session,
    engine::har,
    io, project,
    scattering::{self, Scatter},
    tsc::Table,
};
use rustfft::num_complex::Complex64;
use serde_json::json;
use std::f64::consts::TAU;

const SOURCE: &[u8] =
    b"TITLE: test\nSCATTERERS: O1 C1\nAD: FALSE\nDATA:\n1 0 0 6.1,0.4 4.2,-0.15\n";
fn sample() -> Result<Model> {
    io::read(
        "mo.ins",
        "TITL sites\n    test.res\n    created by SHELXL\nCELL 0.71073 10 11 12 90 90 90\nLATT -1\nSFAC C O\nUNIT 1 1\nC1 1 .2 .3 .4 11 .04\nO1 2 .31 .4 .31 11 .02\nHKLF 4\nEND\n",
    )
}
#[test]
fn conjugation_precedes_dispersion_and_labels_follow_atoms() -> Result<()> {
    let mut m = sample()?;
    m.tsc = Some(Table::read(&m, "x.tsc", SOURCE)?);
    let expected = |m: &Model, h: i32| {
        m.atoms
            .iter()
            .map(|a| {
                let (f0, f1) = if a.el == "C" {
                    (4.2, -0.15)
                } else {
                    (6.1, 0.4)
                };
                let [r, i] = scattering::site_dispersion(m, a);
                let t = h as f64;
                Complex64::new(f0 + r, t * f1 + i)
                    * Complex64::from_polar((-TAU * TAU * 0.005 * a.u).exp(), TAU * t * a.p.x)
            })
            .sum::<Complex64>()
    };
    let f = Scatter::new(&m)?;
    for h in [-1, 1] {
        assert!((f.fc([h, 0, 0]) - expected(&m, h)).norm() < 1e-10)
    }
    let raw = m.tsc.as_ref().unwrap().binary();
    m.atoms.reverse();
    let restored = Table::read(&m, "x.tscb", &raw)?;
    assert_eq!(restored.binary(), raw);
    assert_eq!(
        Table::read(&m, "x.tsc", restored.text().as_bytes())?.binary(),
        raw
    );
    assert!(restored.check(&m, [2, 0, 0]).is_err());
    let explicit = String::from_utf8(SOURCE.to_vec())?.replace("FALSE", "TRUE");
    let ad = Table::read(&m, "y.tsc", explicit.as_bytes())?;
    assert!(ad.check(&m, [-1, 0, 0]).is_err());
    assert_eq!(ad.column(&m, &m.atoms[1])?.1, Complex64::default());
    for n in 0..raw.len() {
        assert!(Table::read(&m, "short.tscb", &raw[..n]).is_err())
    }
    Ok(())
}
#[test]
fn per_atom_ids_and_roundtrip_with_undo() -> Result<()> {
    let m = sample()?;
    let mut b = vec![];
    let h = "TITLE: demo\nSCATTERER_IDS\n";
    b.extend((h.len() as u32).to_le_bytes());
    b.extend(h.as_bytes());
    b.extend(2u32.to_le_bytes());
    let mut tokens = vec![];
    for a in m.atoms.iter().rev() {
        let mut id = vec![];
        for &x in a.p.iter() {
            id.extend(((x * i32::MAX as f64 / 16.).round() as i32).to_le_bytes())
        }
        id.extend([0, 0, a.z(), 0]);
        tokens.push(format!(
            "{:016x}{:016x}",
            u64::from_le_bytes(id[..8].try_into()?),
            u64::from_le_bytes(id[8..].try_into()?)
        ));
        b.extend(id)
    }
    b.extend(1u32.to_le_bytes());
    for i in [1i32, 0, 0] {
        b.extend(i.to_le_bytes())
    }
    for x in [6.1f64, 0.4, 4.2, -0.15] {
        b.extend(x.to_le_bytes())
    }
    let s0 = Table::read(&m, "x.tsc", SOURCE)?;
    let by_id = Table::read(&m, "y.tscb", &b)?;
    assert_eq!(by_id.binary(), s0.binary());
    let text = String::from_utf8(SOURCE.to_vec())?.replace(
        "SCATTERERS: O1 C1",
        &format!("SCATTERER_IDS: {}", tokens.join(" ")),
    );
    assert_eq!(
        Table::read(&m, "x.tsc", text.as_bytes())?.binary(),
        s0.binary()
    );
    let mut s = Session::new("mo.ins", m, None);
    s.attach("y.tscb", b)?;
    s.command("name C1 C3")?;
    assert!(s.state.model.tsc.is_none());
    let saved = project::serialize(&s)?;
    let mut r = project::restore(&saved)?;
    r.command("undo")?;
    assert_eq!(r.state.model.tsc.as_ref().unwrap().binary(), s0.binary());
    r.command("tsc off")?;
    r.command("tsc y.tscb")?;
    assert_eq!(r.command("tsc")?.payload["columns"], 2);
    Ok(())
}
#[test]
fn export_and_jobs_preserve_parameters() -> Result<()> {
    let mut s = Session::new("a.ins", sample()?, None);
    let res = io::write(&s.state.model, "res")?;
    assert!(res.contains("REM test.res\nREM created by SHELXL"));
    let a = s
        .command("har PBE/def2-tzvp 2 -charge=-1 -cycles=8")?
        .payload;
    assert_eq!(
        a["options"],
        json!({"method":"PBE","basis":"def2-tzvp","rounds":2,"charge":-1,"cycles":8})
    );
    assert_eq!(
        s.command("har 'in data.wfn'")?.payload["options"]["file"],
        "in data.wfn"
    );
    assert!(s.command("har iam file.wfn").is_err());
    assert!(s.command("har -cycles=8.1").is_err());
    let p = s.command("XYZCluster_4NoSpherA2 2 C1")?.payload;
    assert_eq!(p["sites"], json!([0]));
    let xyz = har::cluster(&s.state.model, &[0], 2.)?;
    assert_eq!(xyz.lines().count(), 4);
    assert_eq!(
        io::read("model.cif", &har::input_cif(&s.state.model))?
            .atoms
            .len(),
        2
    );
    Ok(())
}
