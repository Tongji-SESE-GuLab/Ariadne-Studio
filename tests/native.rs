use ariadne_studio::{
    crystal::*,
    edit::Session,
    engine, io,
    native::{
        ls::refine,
        observations::{Kernel, Observations},
        params::{Point, Vars},
        restraint::Restraints,
    },
    reflections::{Data, Reflection},
};
use nalgebra::DVector;
use serde_json::json;
use std::sync::atomic::AtomicBool;

fn sample() -> (Model, Data) {
    let s = Session::example().unwrap();
    let mut m = s.state.model;
    m.atoms.retain(|a| !a.is_q());
    (m, (*s.state.data.unwrap()).clone())
}
fn derivatives(m: &Model, d: &Data, o: serde_json::Value) {
    let obs = Observations::new(m, d, &o).unwrap();
    let mut p = Point::new(m, obs.fractions.clone());
    p.k = 0.214;
    let vars = Vars::new(m, &mut p, &o, &mut vec![]).unwrap();
    let kernel = Kernel::new(m, None).unwrap();
    let mut buf = kernel.work(vars.names.len());
    let mut max = 0.0_f64;
    for r in obs.data.iter().skip(obs.data.len() / 3).take(4) {
        let mut grad = vec![0.; vars.names.len()];
        let y = kernel.predict(&mut buf, &p, r, Some((&vars, &mut grad)));
        assert!(y.is_finite());
        for (j, &v) in grad.iter().enumerate() {
            let mut dir = DVector::zeros(grad.len());
            let eps = 1e-6;
            dir[j] = eps;
            let plus = kernel.predict(&mut buf, &p.step(&vars, &dir, 1.), r, None);
            let minus = kernel.predict(&mut buf, &p.step(&vars, &dir, -1.), r, None);
            let numeric = (plus - minus) / (2. * eps);
            let delta = (v - numeric).abs() / (1. + numeric.abs());
            max = max.max(delta);
            assert!(
                delta < 2e-5,
                "{} analytic={v} finite={numeric} delta={delta}",
                vars.names[j]
            );
        }
    }
    println!(
        "{} analytic derivatives, max normalized error {max:e}",
        vars.names.len()
    );
}
#[test]
fn finite_differences_with_riding_h_fvar_extinction_and_twinning() {
    let (mut m, d) = sample();
    m.fvar.push(0.63);
    m.atoms[2].sof = Some(21.);
    m.atoms[2].occ = 0.63;
    m.atoms[3].sof = Some(-21.);
    m.atoms[3].occ = 0.37;
    m.cards.push("EXTI 0.00007".into());
    m.cards.push("SWAT 0.22 0.18".into());
    derivatives(
        &m,
        &d,
        json!({"twin_laws":[[[-1,0,0],[0,-1,0],[0,0,-1]]],"fractions":[0.7,0.3]}),
    );
    m.ops = vec![Op::identity()];
    m.group = "P 1".into();
    let mut rows = vec![];
    for r in &d.rows[30..40] {
        let mut a = *r;
        a.batch = -1;
        let mut b = *r;
        b.batch = 2;
        b.h[0] += 3;
        rows.extend([a, b])
    }
    let data = Data {
        format: 5,
        rows,
        ..Default::default()
    };
    assert_eq!(
        Observations::new(&m, &data, &json!({"same_phase":true}))
            .unwrap()
            .data
            .len(),
        10
    );
    derivatives(
        &m,
        &data,
        json!({"same_phase":true,"fractions":[0.55,0.45]}),
    )
}
#[test]
fn special_position_fixes_origin_and_isotropic_tensor() {
    let mut m = Model::new(
        "NaCl",
        Cell::new([5.64, 5.64, 5.64, 90., 90., 90.]).unwrap(),
        group_ops(group("F m -3 m").unwrap()),
    );
    for (k, n) in [("Na", 0.), ("Cl", 0.5)] {
        let mut a = Atom::new(k, k, V::repeat(n));
        a.aniso = Some([0.02, 0.02, 0.02, 0., 0., 0.]);
        m.atoms.push(a);
    }
    let mut p = Point::new(&m, vec![1.]);
    let vars = Vars::new(&m, &mut p, &json!({}), &mut vec![]).unwrap();
    assert_eq!(vars.names.len(), 3);
    assert!(
        vars.sites
            .iter()
            .all(|t| t.xyz.is_empty() && t.adp.len() == 1)
    );
    let mut data = Data {
        format: 4,
        ..Default::default()
    };
    for h in [
        [1, 1, 1],
        [2, 0, 0],
        [2, 2, 0],
        [3, 1, 1],
        [4, 0, 0],
        [5, 3, 1],
    ] {
        data.rows.push(Reflection::new(h, 50., 1.))
    }
    derivatives(&m, &data, json!({}))
}
#[test]
fn refine_real_observations_and_compare_unconstrained_scattering() {
    let (m, d) = sample();
    let stop = AtomicBool::new(false);
    let fit = refine(&m, &d, &json!({"hydrogens":"fixed"}), None, &stop, None).unwrap();
    let v = &fit.detail["metrics"];
    println!("R1 {:?}, wR2 {:?}", v["r1_gt"], v["wr2"]);
    assert_eq!(fit.detail["success"], true);
    assert_eq!(v["jacobian_rank"], 298);
    assert_eq!(v["n_work"], 4897);
    assert!((fit.model.metrics.r1.unwrap() - 0.03114794).abs() < 0.00004);
    assert!((fit.model.metrics.wr2.unwrap() - 0.08215816).abs() < 0.00004);
    assert!(fit.model.atoms[0].sigma.unwrap().x > 0.);
    let mut start = m.clone();
    start.atoms[0].p.x += 0.008;
    let other = refine(&start, &d, &json!({"cycles":15}), None, &stop, None).unwrap();
    let metrics = &other.detail["metrics"];
    assert!(
        metrics["final_objective"].as_f64().unwrap()
            < metrics["initial_objective"].as_f64().unwrap()
    );
    assert!(other.model.metrics.r1.unwrap() < 0.033);
    let a = io::read("res", &io::write(&other.model, "res").unwrap()).unwrap();
    for (x, y) in a.atoms.iter().zip(&other.model.atoms) {
        assert!((x.p - y.p).norm() < 2e-7);
        assert!((x.u - y.u).abs() < 2e-7)
    }
    assert!(refine(&m, &d, &json!({}), None, &AtomicBool::new(true), None).is_err());
    assert!(
        engine::Config::default().list()["engines"]
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["id"] == "rust" && e["available"] == true)
    )
}
#[test]
fn distances_fvars_and_shared_adp_are_active() {
    let (mut m, d) = sample();
    let id = |k: &str| {
        m.atoms
            .iter()
            .position(|a| a.label.eq_ignore_ascii_case(k))
            .unwrap()
    };
    let i = id("N11");
    let j = id("N21");
    m.cards.extend(
        [
            "DFIX 1.95 0.01 CO N11",
            "FLAT 0.04 CO N11 N12 N21",
            "SADI 0.02 CO N11 CO N21",
            "EADP N11 N21",
            "RIGU 0.02 CO N11 N21",
            "SIMU 0.04 0.08 2.1 CO N11 N21",
        ]
        .map(str::to_string),
    );
    let rest = Restraints::new(&m, true, &mut vec![]).unwrap();
    let mut p = Point::new(&m, vec![1.]);
    let vars = Vars::new(&m, &mut p, &json!({}), &mut vec![]).unwrap();
    let (r, jac) = rest.jacobian(&p, &vars);
    assert!(r.len() > 10 && r.norm() > 0. && jac.norm() > 0.);
    assert!(
        (r[0] - ((m.cell.a * (p.positions[0] - p.positions[i])).norm() - 1.95) / 0.01).abs() < 1e-8
    );
    let fit = refine(
        &m,
        &d,
        &json!({"cycles":4}),
        None,
        &AtomicBool::new(false),
        None,
    )
    .unwrap();
    assert_eq!(fit.model.atoms[i].aniso, fit.model.atoms[j].aniso);
    assert!(fit.detail["metrics"]["n_restraints"].as_u64().unwrap() > 0)
}

#[test]
fn nonlinear_body_and_shared_adp_jacobians() {
    let mut s = Session::example().unwrap();
    s.command("rigid C24 C25 C26 C27 >> xf.rm.ShareADP1 F21 F22 F23 >> radp F11 F12")
        .unwrap();
    let txt = io::write(&s.state.model, "ins").unwrap();
    assert!(txt.contains("REM AS1 RADP 120 F21"));
    let m = io::read("source.ins", &txt).unwrap();
    let d = s.state.data().unwrap();
    derivatives(&m, d, json!({}));
    let id = |x| ariadne_studio::edit::select::atom_id(&m, x).unwrap();
    let length = |a: &Model| (a.cell.a * (a.atoms[id("C24")].p - a.atoms[id("C26")].p)).norm();
    let out = refine(
        &m,
        d,
        &json!({"cycles":5}),
        None,
        &AtomicBool::new(false),
        None,
    )
    .unwrap();
    assert!((length(&out.model) - length(&m)).abs() < 1e-9);
    assert!(out.model.metrics.r1.unwrap() < 0.05);
    for (a, b) in [("F21", "F22"), ("F21", "F23"), ("F11", "F12")] {
        let spec = |label| {
            let u = out.model.atoms[id(label)].u_cart(&m.cell);
            V::new(u.determinant(), u.trace(), u.norm())
        };
        assert!((spec(a) - spec(b)).norm() < 1e-10);
    }
}

#[test]
fn refine_solvent_damping_from_unperturbed_shelx_default() {
    let (mut m, d) = sample();
    let sc = ariadne_studio::scattering::Scatter::new(&m).unwrap();
    let mut clean = Data {
        format: 4,
        ..Default::default()
    };
    for t in d.rows.iter().take(8500) {
        let b = 2. * std::f64::consts::PI.powi(2) / m.cell.d(t.h).powi(2);
        let i = 1.716 * sc.fc(t.h).norm_sqr() * (1. - 0.38 * (-b * 1.35).exp()).powi(2);
        clean.rows.push(Reflection::new(t.h, i, i * 0.01 + 0.5))
    }
    m.cards.push("SWAT 0 2".into());
    let opt = json!({"cycles":20,"xyz":false,"adp":false,"hydrogen":"fixed","rotors":false,"occupancy":false});
    let fit = refine(&m, &clean, &opt, None, &AtomicBool::new(false), None).unwrap();
    let stage = Point::new(&fit.model, vec![1.]);
    println!(
        "SWAT {:?}, R1 {:?}, {} parameters",
        stage.swat, fit.model.metrics.r1, fit.detail["metrics"]["n_parameters"]
    );
    assert!((stage.swat[0] - 0.38).abs() < 1e-5 && (stage.swat[1] - 1.35).abs() < 1e-5);
    assert!(
        fit.detail["standard_uncertainties"]["SWAT.U"]
            .as_f64()
            .unwrap()
            > 0.
    );
}

#[test]
fn successive_rigid_waters_keep_separate_rotations() {
    let (_, d) = sample();
    let model = io::shelx::read(
        "TITL two independent waters
CELL 0.71073 7.9387 16.1296 7.7557 90 99.691 90
LATT 1
SFAC O H
UNIT 4 8
AFIX 6
O1 1 -0.00178 0.11228 0.00465 11 0.019
H1a 2 0.02664 0.10093 -0.09631 11 -1.5
H1b 2 -0.03971 0.16291 0.00389 11 -1.5
AFIX 0
AFIX 6
O2 1 0.39822 0.01228 0.20465 11 0.021
H2a 2 0.42664 0.00093 0.10369 11 -1.5
H2b 2 0.36029 0.06291 0.20389 11 -1.5
AFIX 0
HKLF 4
END",
    )
    .unwrap();
    let res = io::shelx::write(&model, false).unwrap();
    assert_eq!(res.matches("AFIX 6").count(), 2);
    let m = io::shelx::read(&res).unwrap();
    let b = ariadne_studio::native::rigid::specifications(&m).unwrap();
    assert_eq!(b.len(), 2);
    assert_eq!(b[1].0, vec![3, 4, 5]);
    derivatives(&m, &d, json!({}));
}

#[test]
fn scaled_rotating_adp_is_refined_written_and_reloaded() -> anyhow::Result<()> {
    let mut s = Session::example()?;
    s.command("xf.rm.ShareADP F11 F12 -s")?;
    s.state.model.atoms.retain(|a| !a.is_q());
    s.command("xf.rm.UpdateCR(olex2.constraint.rotating_adp,0,1.25,10,20,30)")?;
    let model = &s.state.model;
    let d = s.state.data()?;
    derivatives(model, d, json!({}));
    let fit = refine(
        model,
        d,
        &json!({"cycles":5}),
        None,
        &AtomicBool::new(false),
        None,
    )?;
    let id = |x| ariadne_studio::edit::select::atom_id(model, x).unwrap();
    let master = id("F11");
    let slave = id("F12");
    let scale = fit.model.atoms[slave].u / fit.model.atoms[master].u;
    assert!((scale - 1.25).abs() > 0.01);
    assert!(fit.model.metrics.r1.unwrap() < 0.06);
    let res = io::write(&fit.model, "res")?;
    assert!(res.contains("olex2.constraint.rotating_adp F11 F12"));
    let raw = io::read("model.res", &res)?;
    assert_eq!(
        raw.cards.iter().filter(|c| c.starts_with("RADP")).count(),
        1
    );
    let mut p = Point::new(&raw, vec![1.]);
    let vars = Vars::new(&raw, &mut p, &json!({}), &mut vec![])?;
    assert!(vars.names.iter().any(|n| n == "radp.F12.log_scale"));
    assert!((p.thermal[slave].trace() / p.thermal[master].trace() - scale).abs() < 1e-10);
    let old = fit.model.atoms[slave].u_cart(&fit.model.cell);
    assert!((p.thermal[slave] - old).norm() < 1e-5);
    let only = res
        .lines()
        .filter(|l| !l.starts_with("REM AS1 "))
        .collect::<Vec<_>>()
        .join("\n");
    let olex = io::read("model.res", &only)?;
    assert_eq!(
        olex.cards.iter().filter(|s| s.starts_with("RADP")).count(),
        1
    );
    let mut p = Point::new(&olex, vec![1.]);
    Vars::new(&olex, &mut p, &json!({}), &mut vec![])?;
    assert!((p.thermal[slave] - old).norm() < 1e-5);
    Ok(())
}
#[test]
fn smtbx_conventions_and_updatecr_match_on_xyz_and_single_axis() -> anyhow::Result<()> {
    let mut m = Model::new(
        "ADP",
        Cell::new([10., 10., 10., 90., 90., 90.])?,
        vec![Op::identity()],
    );
    let base = tensor([0.06, 0.05, 0.03, 0.012, 0.007, 0.003]);
    for i in 0..5 {
        let mut a = Atom::new(
            &format!("C{}", i + 1),
            "C",
            V::new(0.1 + 0.2 * i as f64, 0.1, 0.3),
        );
        a.aniso = Some(m.cell.cif_u(base));
        a.u = base.trace() / 3.;
        m.atoms.push(a)
    }
    let mut s = Session::new("adp.ins", m, None);
    s.command("xf.rm.ShareADP C1 C2 -s")?;
    s.command("xf.rm.UpdateCR(olex2.constraint.rotating_adp,0,1.25,10,20,30)")?;
    let m = &mut s.state.model;
    // Olex2 1.5 smtbx on a 10 Å orthogonal cell with nonzero cross terms.
    let expected = tensor([
        0.06004873295152604,
        0.07640113752819559,
        0.0385501295202784,
        0.014951937207837732,
        9.345104848207733e-05,
        0.009811091951272489,
    ]);
    assert!((m.atoms[1].u_cart(&m.cell) - expected).norm() < 1e-12);
    m.cards
        .push("RADP 110 C3 C4 C5 @vector C1 C2 @angles 110 220 @vary 1 0".into());
    s.command("xf.rm.UpdateCR(olex2.constraint.rotated_adp,0,30)")?;
    let m = &s.state.model;
    let expected = tensor([
        0.06,
        0.04759807621135334,
        0.03240192378864669,
        0.013892304845413265,
        6.217782649107271e-05,
        -0.007160254037844393,
    ]);
    assert!((m.atoms[3].u_cart(&m.cell) - expected).norm() < 1e-12);
    let mut p = Point::new(m, vec![1.]);
    let vars = Vars::new(m, &mut p, &json!({}), &mut vec![])?;
    let j = vars
        .names
        .iter()
        .position(|n| n == "radp.C4.angle")
        .unwrap();
    let mut d = DVector::zeros(vars.names.len());
    d[j] = 1e-6;
    let derivative = (p.step(&vars, &d, 1.).thermal[3] - p.step(&vars, &d, -1.).thermal[3]) / 2e-6;
    let analytic = vars.sites[3].adp.iter().find(|(k, _)| *k == j).unwrap().1;
    assert!((derivative - analytic).norm() < 1e-9);
    let saved = io::write(m, "ins")?;
    let only = saved
        .lines()
        .filter(|l| !l.starts_with("REM AS1 "))
        .collect::<Vec<_>>()
        .join("\n");
    let mut s = Session::new("olex.ins", io::read("ins", &only)?, None);
    s.command("xf.rm.UpdateCR(olex2.constraint.rotated_adp,1,90)")?;
    assert!(
        (s.state.model.atoms[4].u_cart(&s.state.model.cell)
            - tensor([0.06, 0.03, 0.05, 0.007, -0.012, -0.003]))
        .norm()
            < 1e-9
    );
    assert!(
        s.command("xf.rm.UpdateCR(olex2.constraint.rotated_adp,2,90)")
            .is_err()
    );
    s.command("name C3 C7")?;
    let text = io::write(&s.state.model, "res")?;
    assert!(text.contains("olex2.constraint.rotated_adp C7 C5"));
    Ok(())
}

#[test]
fn interactive_rotation_is_atomic_and_follows_cartesian_frame_changes() -> anyhow::Result<()> {
    use ariadne_studio::native::shared::describe;
    let mut s = Session::example()?;
    let before = json!(s.state.model);
    let trial = s.command("radp -preview F11 F12")?.payload;
    assert_eq!(trial[0]["type"], "rotating_adp");
    assert_eq!(before, json!(s.state.model));
    s.command("让 F11 和 F12 旋转共享 ADP 并精修尺度")?;
    assert_eq!(
        trial[0]["u_target"],
        describe(&s.state.model)?[0]["u_target"]
    );
    assert_eq!(true, describe(&s.state.model)?[0]["refine_scale"]);
    let index = trial[0]["card"].as_u64().unwrap();
    s.command(&format!(
        "radp -edit={index} @size 1.225 @xyz 27 19 -20 @fixed"
    ))?;
    let entry = describe(&s.state.model)?[0].clone();
    assert_eq!(false, entry["refine_scale"]);
    assert_eq!(false, entry["refine_rotation"]);
    s.command("radp F21 F22 F23 @angles 243 120 @vary 1 0")?;
    let before = json!(s.state.model);
    for wrong in [
        "radp C11 F12",
        "eadp F11 F12",
        "radp F23 C13",
        "eadp C15 F23",
        "radp C12 C13 @size -1",
    ] {
        assert!(s.command(wrong).is_err(), "{wrong}");
        assert_eq!(before, json!(s.state.model))
    }
    s.command("EADP C12 C13")?;
    assert!(s.command("radp C12 F13").is_err());
    for step in [
        "inv",
        "reindex 0 1 0 1 0 0 0 0 1",
        "reindex 0 0 1 1 0 0 0 1 0",
        "inv",
    ] {
        s.command(step)?;
        let m = &s.state.model;
        let mut p = Point::new(m, vec![1.]);
        Vars::new(m, &mut p, &json!({}), &mut vec![])?;
        for r in describe(m)? {
            let i = ariadne_studio::edit::select::atom_id(m, r["target"].as_str().unwrap())?;
            assert!(
                (p.thermal[i] - m.atoms[i].u_cart(&m.cell)).norm() < 1e-10,
                "{step} {r}"
            )
        }
    }
    Ok(())
}

#[test]
fn linked_tensor_tracks_renames_site_edits_and_external_removal() -> anyhow::Result<()> {
    use ariadne_studio::native::shared::describe;
    let mut s = Session::example()?;
    s.command("radp F11 F12 @size 1.225 @xyz 27 19 -20 @s >> radp F21 F22 F23")?;
    s.command("F11.Ueq=0.0325 >> name F11 F31 >> resi 2 F31 F12")?;
    let r = describe(&s.state.model)?;
    assert_eq!(r[0]["source"], "F31_2");
    assert_eq!(r[0]["target"], "F12_2");
    let a = ariadne_studio::edit::select::atom_id(&s.state.model, "F12_2")?;
    assert!((s.state.model.atoms[a].u - 0.0325 * 1.225).abs() < 1e-12);
    assert!(s.command("setval U11 0.123 F12_2").is_err());
    assert!(s.command("isot F12_2").is_err());
    let res = io::write(&s.state.model, "res")?;
    let changed = res.replace("ASdir1 S21 C21", "ASdir1 C21 S21");
    let updated = io::read("external.res", &changed)?;
    assert_eq!(
        describe(&updated)?[1]["direction"]["sites"],
        json!(["C21", "S21"])
    );
    let fewer = changed
        .lines()
        .filter(|l| !l.contains("olex2.constraint.rotated_adp"))
        .collect::<Vec<_>>()
        .join("\n");
    let edited = io::read("external.res", &fewer)?;
    assert_eq!(describe(&edited)?.len(), 1);
    let no_extras = fewer.split("REM <olex2.extras>").next().unwrap().to_owned()
        + fewer.split("REM </olex2.extras>").nth(1).unwrap();
    let edited = io::read("external.res", &no_extras)?;
    assert!(describe(&edited)?.is_empty());
    Ok(())
}
