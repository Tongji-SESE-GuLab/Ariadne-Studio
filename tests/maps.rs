use ariadne_studio::{crystal::*, density::*, io, reflections::*};
#[test]
fn analytic_single_harmonic_and_ccp4() {
    let m = Model::new(
        "P1",
        Cell::new([8., 8., 8., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    let mut r = Reflection::new([1, 0, 0], 4., 0.1);
    r.fc = Some(1.);
    r.phase = Some(90.);
    let d = Data {
        rows: vec![r],
        format: 4,
        ..Default::default()
    };
    let g = fourier(&m, &d, "fcf", 0.25).unwrap();
    assert!((g.sample(V::new(0.25, 0.2, 0.1)) - 2. / 512.).abs() < 1e-8);
    assert!((g.sample(V::new(-0.25, 0.2, 0.1)) + 2. / 512.).abs() < 1e-8);
    let raw = g.ccp4(&m);
    let check = Grid::from_ccp4(&m, &raw).unwrap();
    assert_eq!(check.values, g.values);
}
#[test]
fn electron_maps() {
    let m = io::read("res", include_str!("../examples/Co110.res")).unwrap();
    let d = Data::parse("Co110.hkl", include_str!("../examples/Co110.hkl"), 4).unwrap();
    let fc = fourier(&m, &d, "fc", 0.18).unwrap();
    let first = fc.peaks.iter().find(|a| a.value > 0.).unwrap();
    let p = m.atoms[0].p;
    assert!(
        m.ops
            .iter()
            .any(|o| m.cell.closest(o.apply(p) - first.p).2 < 0.07)
    );
    let pat = fourier(&m, &d, "patterson", 0.2).unwrap();
    assert_eq!(pat.max as f32, pat.values[0]);
    let diff = fourier(&m, &d, "difference", 0.18).unwrap();
    let q = m.atoms.iter().find(|a| a.label == "Q1").unwrap().p;
    let dist = diff
        .peaks
        .iter()
        .filter(|a| a.value > 0.)
        .take(5)
        .flat_map(|p| m.ops.iter().map(move |s| s.apply(q) - p.p))
        .map(|x| m.cell.closest(x).2)
        .fold(f64::INFINITY, f64::min);
    println!(
        "Fo-Fc peak {:.4} min {:.4} nearest Q1 {:.4} A",
        diff.max, diff.min, dist
    );
    assert!(dist < 0.25);
    if let Ok(p) = std::env::var("WORK") {
        std::fs::write(std::path::Path::new(&p).join("Co110.map"), diff.ccp4(&m)).unwrap();
    }
}
#[test]
fn isolated_sphere_void() {
    let mut m = Model::new(
        "P1",
        Cell::new([10., 10., 10., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    m.atoms.push(Atom::new("C1", "C", V::zeros()));
    let g = voids(&m, 0., 0.125).unwrap();
    let vol = 1000. - g.info["volume"].as_f64().unwrap();
    assert!((vol - 4. / 3. * std::f64::consts::PI * m.atoms[0].vdw().powi(3)).abs() < 0.5);
    assert_eq!(g.info["components"][0]["dimension"], 3)
}
#[test]
fn isosurface_units_orientation_and_periodicity() {
    use ariadne_studio::{crystal::*, density, surface};
    let m = Model::new(
        "sphere",
        Cell::new([8., 8., 8., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    let dims = [32; 3];
    let values = (0..32768)
        .map(|i| (2. - 8. * (density::frac(dims, i) - V::repeat(0.5)).norm()) as f32)
        .collect();
    let g = density::Grid::new("sphere", dims, values).unwrap();
    let a = surface::contour(&m, &g, 0., [0., 1., 0., 1., 0., 1.], false).unwrap();
    let b = surface::contour(&m, &g, 0., [-0.5, 0.5, 0., 1., 0., 1.], false).unwrap();
    assert!((a.area / (16. * std::f64::consts::PI) - 1.).abs() < 0.01);
    assert!((a.area - b.area).abs() < 1e-8);
    assert_eq!(a.bytes().len(), a.vertices.len() * 24);
    for t in a.vertices.chunks(3) {
        let p = |i: usize| V::from_fn(|k, _| t[i][k] as f64);
        assert!(
            (p(1) - p(0))
                .cross(&(p(2) - p(0)))
                .dot(&(p(0) - V::repeat(4.)))
                > 0.
        );
    }
}

#[test]
fn split_signed_electrons_and_merge_periodic_edges() {
    let m = Model::new(
        "P1",
        Cell::new([8., 8., 8., 90., 90., 90.]).unwrap(),
        vec![Op::identity()],
    );
    let dims = [8; 3];
    let mut rho = vec![0.; 512];
    let mut inside = vec![-1.; 512];
    for (h, e) in [
        ([7, 2, 3], -0.5),
        ([0, 2, 3], 2.),
        ([1, 2, 3], 1.),
        ([4, 4, 4], 0.2),
    ] {
        rho[idx(dims, h)] = e;
        inside[idx(dims, h)] = 1.;
    }
    rho[0] = 99.;
    let diff = Grid::new("difference", dims, rho).unwrap();
    let space = Grid::new("void", dims, inside).unwrap();
    let c = integrated(&m, &space, &diff).unwrap();
    assert_eq!(c["component_count"], 2);
    let r = &c["components"][0];
    assert_eq!(r["dimension"], 0);
    assert_eq!(r["positive"], 3.);
    assert_eq!(r["negative"], -0.5);
    assert_eq!(r["electrons"], 2.5);
    assert_eq!(r["peak_frac"], serde_json::json!([0., 0.25, 0.375]));
    assert!((c["electrons"].as_f64().unwrap() - 2.7).abs() < 1e-6);
}
#[test]
fn mask_readout_and_dry_query_agree_with_explicit_voxel_sum() {
    let mut s = ariadne_studio::edit::Session::example().unwrap();
    s.command("kill $F").unwrap();
    let a = s.command("voide 1.2 0.25 -mask 5").unwrap();
    assert!(s.grid.is_none() && s.state.fab.is_none());
    let g = s.command("mask 1.2 0.25 5").unwrap();
    let b = s.command("voide -grid").unwrap();
    assert_eq!(a.payload, b.payload);
    assert_eq!(b.payload["electrons"], g.payload["info"]["electrons"]);
    let grid = s.grid.as_ref().unwrap();
    let n = grid.values.len();
    let sum =
        grid.values.iter().map(|v| *v as f64).sum::<f64>() * s.state.model.cell.volume / n as f64;
    let total = b.payload["electrons"].as_f64().unwrap();
    assert!((total - sum).abs() < 1e-8);
    assert!(
        (total
            - g.payload["info"]["iterations"][4]["electrons"]
                .as_f64()
                .unwrap())
        .abs()
            < 1e-5
    );
    assert!(total > 0.);
}

#[test]
fn mask_options_control_support_and_iterations() {
    let mut s = ariadne_studio::edit::Session::example().unwrap();
    s.command("kill $F").unwrap();
    for bad in [
        "mask 1.2 bad",
        "mask 1.2 .25 1.5",
        "mask -shrnk=.5",
        "mask -shrink=xyz",
        "mask 1.2 .25 0",
        "mask 1.2 .25 1 3",
        "calcsolv -shrink=1.5",
        "void -p=?",
        "voide -fcf -mask",
        "voide 1 0.3 4",
    ] {
        assert!(s.command(bad).is_err(), "{bad}");
    }
    assert!(s.state.fab.is_none());
    let dry = s.command("voide 1.2 0.4 -mask -shrink=1").unwrap();
    let grid = s.command("mask -p=1.2 -r=.4 -shrink=1").unwrap();
    assert_eq!(dry.payload, grid.payload["info"]["integral"]);
    assert_eq!(dry.payload["iterations"].as_array().unwrap().len(), 10);
    assert!(s.command("voide 1.5 -grid").is_err());
    assert_eq!(s.command("voide -grid").unwrap().payload, dry.payload);
    let support = s.command("voide 1.2 0.4 -diff -swept").unwrap();
    let min = s.command("voide 1.2 0.4 -diff -shrink=0").unwrap();
    assert!(support.payload["volume"].as_f64().unwrap() > min.payload["volume"].as_f64().unwrap());
}

#[test]
fn mask_record_follows_project_refinement_and_cif() {
    use ariadne_studio::{edit::Session, project, report};
    let mut s = Session::example().unwrap();
    s.command("kill $F >> mask 1.2 0.3 3").unwrap();
    s.command("abin").unwrap();
    s.command("maskcontent 1 'unresolved guest'").unwrap();
    s.command("map diff 0.3").unwrap();
    let q = s.command("maskinfo").unwrap().payload;
    assert_eq!(q["active"], true);
    assert_eq!(q["components"][0]["content"], "unresolved guest");
    assert_eq!(q["cycles"], 3);
    let mut back = project::restore(&project::serialize(&s).unwrap()).unwrap();
    assert_eq!(q, back.command("maskinfo").unwrap().payload);
    let cif = report::full_cif(&back, true).unwrap();
    let mut imported = Session::open(vec![("example.cif".into(), cif.into_bytes())], None).unwrap();
    let r = imported.command("maskinfo").unwrap().payload;
    assert_eq!(r["program"], "Ariadne Studio");
    assert_eq!(r["has_fab"], true);
    assert_eq!(r["active"], true);
    assert_eq!(r["components"][0]["content"], "unresolved guest");
    assert!((q["electrons"].as_f64().unwrap() - r["electrons"].as_f64().unwrap()).abs() < 1e-7);
    assert!(imported.command("calcr").is_ok());
    assert!(
        String::from_utf8(report::export(&back, "html").unwrap())
            .unwrap()
            .contains("unresolved guest")
    );
    back.attach("outside.fab", b"1 2 3 0.3 0.2\n0 0 0 0 0\n".to_vec())
        .unwrap();
    assert!(back.state.mask.is_none());
    back.command("undo").unwrap();
    assert_eq!(back.command("maskinfo").unwrap().payload, q);
    back.command("maskcontent 1 ?").unwrap();
    assert!(back.command("maskinfo").unwrap().payload["components"][0]["content"].is_null());
}
#[test]
fn preserves_external_cavity_table_without_assigning_software() {
    let m = ariadne_studio::edit::Session::example()
        .unwrap()
        .state
        .model;
    for prefix in ["platon_squeeze", "smtbx_masks"] {
        let source = format!(
            "data_x\n_{prefix}_special_details 'as supplied'\nloop_\n_{prefix}_void_nr\n_{prefix}_void_volume\n_{prefix}_void_count_electrons\n_{prefix}_void_content\n1 74.2 21.4 ?\n2 79 20.6 'one molecule'\n"
        );
        let block = &io::cif::blocks(&source).unwrap()[0];
        let record = ariadne_studio::solvent::Record::read(block).unwrap();
        assert_eq!(record.electrons, 42.);
        assert!(record.components[0].centroid.is_none());
        let mut output = "data_x\n".to_owned();
        record.write(&m, &mut output).unwrap();
        let b = &io::cif::blocks(&output).unwrap()[0];
        assert_eq!(b.col(&format!("{prefix}_void_content"))[1], "one molecule");
        assert!(!output.contains("_ariadne_mask_"));
    }
}

#[test]
fn script_invalidation_preserves_new_maps_and_rolls_back_on_failure() -> anyhow::Result<()> {
    use ariadne_studio::edit::Session;
    let mut s = Session::example()?;
    s.command("kill $F >> mask 1.2 0.3 3")?;
    assert_eq!(s.undo.len(), 1);
    let integral = s.command("voide -grid")?.payload;
    assert_eq!(integral["iterations"].as_array().unwrap().len(), 3);
    let n = s.state.model.atoms.len();
    assert!(s.command("kill C12 >> voide -grid").is_err());
    assert_eq!(s.state.model.atoms.len(), n);
    assert_eq!(s.command("voide -grid")?.payload, integral);
    s.command("undo")?;
    assert!(s.state.fab.is_none() && s.state.model.atoms.len() > n);
    Ok(())
}

#[test]
fn mask_follows_change_of_coordinates_and_discards_incompatible_cell() -> anyhow::Result<()> {
    use ariadne_studio::{edit::Session, scattering, solvent};
    let mut s = Session::example()?;
    s.command("kill $F >> mask 1.2 0.3 3 >> ABIN")?;
    let r = |s: &Session| -> anyhow::Result<f64> {
        let st = &s.state;
        Ok(scattering::evaluate(
            &st.model,
            st.data()?,
            false,
            st.fab.as_deref().map(String::as_str),
        )?
        .r1_all)
    };
    let original = r(&s)?;
    let centre = |s: &Session| {
        V::from(
            s.state.mask.as_ref().unwrap().components[0]
                .centroid
                .unwrap(),
        )
    };
    let p = centre(&s);
    s.command("origin 1/8 0 1/4")?;
    assert!((centre(&s) - wrap(p + V::new(0.125, 0., 0.25))).norm() < 1e-8);
    assert!((r(&s)? - original).abs() < 1e-9);
    s.command("reindex 0 0 1 0 -1 0 1 0 0")?;
    assert!((r(&s)? - original).abs() < 1e-9);
    s.command("inv >> inv")?;
    assert!((r(&s)? - original).abs() < 1e-9);
    s.command("cellset 9 10 11 90 95 90")?;
    assert!(!solvent::active(&s.state.model) && s.state.fab.is_none() && s.state.mask.is_none());
    s.command("undo")?;
    assert!((r(&s)? - original).abs() < 1e-9);
    s.command("sg P1")?;
    assert!(!solvent::active(&s.state.model) && s.state.fab.is_none());
    Ok(())
}
