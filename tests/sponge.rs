use anyhow::Result;
use ariadne_studio::{
    crystal::{Atom, V},
    edit::Session,
    io,
    native::rigid,
};
use serde_json::{Value, json};

fn host() -> Result<Session> {
    Session::open(
        vec![(
            "nodes.ins".into(),
            include_bytes!("../examples/sponge/nodes.ins").to_vec(),
        )],
        None,
    )
}

#[test]
fn three_metal_anchors_across_boundaries_and_reversible_preview() -> Result<()> {
    let mut s = host()?;
    let before = json!(s.state.model);
    let r = s.command("分析晶体海绵")?.payload;
    assert_eq!(r["nodes"].as_array().unwrap().len(), 3);
    assert_eq!(r["linked"], 3);
    let first = &r["ligands"][0];
    assert!(
        first["anchors"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a["translation"] != json!([0, 0, 0]))
    );
    for d in first["distances"].as_array().unwrap() {
        assert!((d.as_f64().unwrap() - 2.055).abs() < 1e-5)
    }
    s.command("预览海绵骨架")?;
    let screen = s.describe()?;
    let tmp = screen["scene"]["temporary"].as_u64().unwrap();
    assert!(tmp >= 6);
    let group = &first["references"];
    for k in [0, 3, 6] {
        let p = |i: usize| serde_json::from_value::<V>(group[i]["pos"].clone()).unwrap();
        for i in 1..=2 {
            assert!(((p(k + i) - p(k)).norm() - 2.57).abs() < 1e-5);
        }
    }
    assert_eq!(
        screen["view"]["tools"][0]["positions"]
            .as_array()
            .unwrap()
            .len(),
        24
    );
    assert_eq!(
        screen["view"]["tools"][0]["lines"]
            .as_array()
            .unwrap()
            .len(),
        54
    );
    s.command("关闭配体预览")?;
    assert!(s.state.view.tools.is_empty());
    assert_eq!(before, json!(s.state.model));
    assert!(s.undo.is_empty());
    Ok(())
}

#[test]
fn restrained_and_rigid_ligands_export_with_correct_ring_boundaries() -> Result<()> {
    let mut s = host()?;
    let n = s.command("sponge.fit_ligand ZN1 ZN2 ZN3 -r -h")?.payload;
    assert_eq!(n["added"], 36);
    let report = s.command("restcheck")?.payload;
    assert_eq!(report["rows"], 75);
    assert!(report["max"].as_f64().unwrap() < 0.002);
    let m = io::read("placed.res", &io::write(&s.state.model, "res")?)?;
    assert_eq!(
        m.atoms.iter().filter(|a| a.is_h() && a.afix == 43).count(),
        12
    );
    assert_eq!(m.atoms.iter().filter(|a| a.el == "N").count(), 6);
    assert_eq!(m.atoms.iter().filter(|a| a.el == "C").count(), 18);
    assert_eq!(s.command("sponge.build_net")?.payload["added"], 0);
    s.command("undo")?;
    assert_eq!(s.state.model.atoms.len(), 9);
    assert!(s.command("sponge.build_net -h -rc").is_err());
    s.command("sponge.build_net -rc")?;
    let res = io::write(&s.state.model, "res")?;
    assert_eq!(res.matches("AFIX 66 1.34").count(), 1);
    assert_eq!(res.matches("AFIX 66 1.37").count(), 3);
    let m = io::read("rigid.res", &res)?;
    let groups = rigid::specifications(&m)?;
    assert_eq!(groups.len(), 4);
    assert!(
        groups
            .iter()
            .all(|(sites, _, code)| sites.len() == 6 && *code == 66)
    );
    Ok(())
}

#[test]
fn missing_atoms_are_added_without_replacing_measured_positions_or_guests() -> Result<()> {
    let mut s = host()?;
    let design = s.command("sponge.test")?.payload;
    let frac = |k: usize| {
        serde_json::from_value::<V>(design["ligands"][0]["atoms"][k]["frac"].clone()).unwrap()
    };
    let p = frac(0) + V::new(1.0004, 0., 0.);
    s.state.model.atoms.push(Atom::new("CK", "C", p));
    let r = s.command("sponge.fit_ligands")?.payload;
    assert_eq!(r["added"], 23);
    assert_eq!(s.state.model.atoms[9].p, p);
    s.command("undo")?;
    s.state.model.atoms.push(Atom::new("OG", "O", frac(1)));
    let before = json!(s.state.model);
    let d = s.command("sponge.analyse")?.payload;
    assert_eq!(d["ligands"][0]["conflicts"], 1);
    assert!(s.command("sponge.build_net").is_err());
    assert_eq!(json!(s.state.model), before);
    s.command("sponge.fix_mu")?;
    assert!(
        s.state.model.atoms[..9]
            .iter()
            .all(|a| a.fixed[0] && a.fixed[4])
    );
    assert!(!s.state.model.atoms[10].fixed[0]);
    s.command("sponge.free")?;
    assert!(
        s.state
            .model
            .atoms
            .iter()
            .all(|a| !a.fixed[0] && !a.fixed[4])
    );
    assert_eq!(
        s.command("sponge.analyse")?.payload["ligands"][0]["mean_sigma"],
        Value::Null
    );
    Ok(())
}

#[test]
fn density_guides_three_independent_ring_torsions_across_cell_boundaries() -> Result<()> {
    use ariadne_studio::density::{Grid, idx};
    use nalgebra::{Rotation3, Unit};
    let mut s = host()?;
    let design = s.command("sponge.test")?.payload;
    let frame = &s.state.model.cell;
    let pos = |k: usize| {
        frame.a
            * serde_json::from_value::<V>(design["ligands"][0]["atoms"][k]["frac"].clone()).unwrap()
    };
    let dims = [180; 3];
    let mut rho = vec![0.0f32; dims.iter().product()];
    let truth = [27.0_f64, -53., 72.];
    // Put Gaussian maxima on the four side carbons in each arm. Supply
    // independent noise far from the ligand to give the map a realistic RMS.
    for (k, degrees) in truth.into_iter().enumerate() {
        let start = 6 + 6 * k;
        let x = pos(start);
        let axis = Unit::new_normalize(pos(start + 3) - x);
        let rot = Rotation3::from_axis_angle(&axis, degrees.to_radians());
        for j in [1, 2, 4, 5] {
            let q = x + rot * (pos(start + j) - x);
            let c = (q * 6.).map(|v| v.round() as i32);
            for h in -5..=5 {
                for k in -5..=5 {
                    for l in -5..=5 {
                        let loc = [c[0] + h, c[1] + k, c[2] + l];
                        let distance = (V::from(loc.map(|v| v as f64)) / 6. - q).norm();
                        rho[idx(dims, loc)] +=
                            (2.8 * (-0.5 * (distance / 0.24).powi(2)).exp()) as f32;
                    }
                }
            }
        }
    }
    for (i, v) in rho.iter_mut().enumerate() {
        if i / (180 * 180) < 32 || i / (180 * 180) > 148 {
            *v = if i % 2 == 1 { 1.6 } else { -1.6 }
        }
    }
    s.grid = Some(std::sync::Arc::new(Grid::new("difference", dims, rho)?));
    let r = s.command("sponge.analyse")?.payload;
    assert_eq!(r["density"], true);
    let predicted = &r["ligands"][0]["torsions"];
    for (k, v) in truth.into_iter().enumerate() {
        assert!(
            (predicted[k].as_f64().unwrap() - v).abs() < 4.,
            "{predicted}"
        );
    }
    let blank = s.command("sponge.analyse -nomap")?.payload;
    assert_eq!(blank["ligands"][0]["torsions"], json!([0., 0., 0.]));
    Ok(())
}
