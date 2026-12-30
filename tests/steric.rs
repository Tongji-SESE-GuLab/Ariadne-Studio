use anyhow::Result;
use ariadne_studio::{crystal::*, edit::Session, io};
#[test]
fn olex2_reference_angles_and_wrapped_substituents() -> Result<()> {
    let m = io::read("cone.ins", include_str!("data/cone.ins"))?;
    let mut s = Session::new("cone.ins", m, None);
    for command in ["", "origin .49 .48 .45 >> wrap"] {
        if !command.is_empty() {
            s.command(command)?;
        }
        for (cmd, target) in [
            ("tolman", 117.687),
            ("tolman -mpd=2.42 -chd=1.083", 116.414),
        ] {
            let info = s.command(cmd)?.payload;
            let value = info[0]["angle_deg"]
                .as_f64()
                .unwrap_or_else(|| panic!("{info}"));
            assert!((value - target).abs() < 0.00051, "{value}");
            assert_eq!(info[0]["groups"].as_array().unwrap().len(), 3);
        }
    }
    Ok(())
}
#[test]
fn volume_of_overlapping_spheres_and_part_choice() -> Result<()> {
    let mut m = Model::new(
        "spheres",
        Cell::new([20., 20., 20., 90., 90., 90.])?,
        vec![Op::identity()],
    );
    m.atoms.push(Atom::new("Ni1", "Ni", V::repeat(0.5)));
    m.atoms.push(Atom::new("C1", "C", V::new(0.5, 0.5, 0.625)));
    let a = m.atoms[1].vdw();
    let r: f64 = 3.5;
    let d: f64 = 2.5;
    let expected = 100. * (r + a - d).powi(2) * (d * d + 2. * d * (r + a) - 3. * (r - a).powi(2))
        / (16. * d * r.powi(3));
    let mut s = Session::new("spheres", m, None);
    let cmd = "vbur Ni1 C1 -scale=1.0 -n=180";
    let info = s.command(cmd)?.payload;
    let val = info["buried_pct"].as_f64().unwrap();
    eprintln!("buried={val}%, expected={expected}%");
    assert!((val - expected).abs() < 0.009);
    for j in 0..4 {
        assert!((info["octant_pct"][j].as_f64().unwrap() - 2. * val).abs() < 0.001);
        assert_eq!(info["octant_pct"][j + 4], 0.);
    }
    let one = &mut s.state.model.atoms[1];
    one.part = 1;
    let mut two = one.clone();
    two.label = "C2".into();
    two.part = 2;
    two.p.z = 0.375;
    s.state.model.atoms.push(two);
    assert!(s.command(cmd).is_err());
    let more = s.command(&format!("{cmd} -part=2"))?.payload;
    assert!((more["buried_pct"].as_f64().unwrap() - val).abs() < 1e-9);
    Ok(())
}
