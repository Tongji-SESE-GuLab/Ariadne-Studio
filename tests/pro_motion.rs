use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    edit::Session,
    engine::{self, Config, Run},
    io,
    reflections::{Data, Reflection},
    scattering::Scatter,
};
use serde_json::{Value, json};
use std::sync::atomic::AtomicBool;

const CODED: &str = "TITL Mixed positional and thermal FVAR
CELL 0.71073 8 9 11 83 88 97
LATT 1
SFAC C O N Cl
UNIT 4 2 2 2
FVAR 1 0.63
SUMP 0.63 0.01 1 2
N1 3 20.5 0.310 0.4 11 20.08 .04 10.025 .005 -20.004 0.001
C1 1 0.13 0.20 0.34 21 20.07
C2 1 0.19 0.22 0.36 -21 .019
O1 2 0.21 0.54 0.63 11 .031
CL1 4 0.44 0.54 0.70 11 .030
HKLF 4
END";

fn data(m: &Model) -> Result<Data> {
    let scatter = Scatter::new(m)?;
    let mut rows = vec![];
    for h in 1..=8 {
        for k in -6..=6 {
            for l in -5..=5 {
                let hkl = [h, k, l];
                let ic = 1.16 * scatter.fc(hkl).norm_sqr();
                rows.push(Reflection::new(hkl, ic, 0.16 + 0.01 * ic));
            }
        }
    }
    Ok(Data {
        name: "observations.hkl".into(),
        rows,
        format: 4,
        notes: vec![],
    })
}
fn fit(m: &Model, d: &Data, o: Value) -> Result<(Model, Value)> {
    let req = Run {
        engine: "ariadne-pro".into(),
        action: "refine".into(),
        options: o,
    };
    let dir = tempfile::tempdir()?;
    let out = engine::run(
        &Config::default(),
        &req,
        m,
        Some(d),
        None,
        dir.path(),
        &AtomicBool::new(false),
    )?;
    println!(
        "{} x {:?} R1all {:.8} geometry {} warnings {:?}",
        out.details["metrics"]["n_work"],
        out.details["metrics"]["n_parameters"],
        out.model.as_ref().unwrap().metrics.r1_all.unwrap(),
        out.details["geometry_parameters"],
        out.notes
    );
    Ok((out.model.unwrap(), out.details))
}

#[test]
fn shared_variable_layout_and_limits() -> Result<()> {
    let m = io::read("example.res", CODED)?;
    let d = data(&m)?;
    let req = engine::pro::request(&m, Some(&d), "refine", &json!({}))?;
    let motion = &req["shelx_parameters"]["motion"];
    let k = motion["fvars"][0]["column"].as_u64().unwrap() as usize;
    assert_eq!(motion["names"][k], "FVAR2");
    assert_eq!(motion["start"][k], 0.63);
    assert!(motion["lower"][k].as_f64().unwrap().abs() < 1e-9);
    assert_eq!(motion["upper"][k], 1.);
    assert_eq!(req["shelx_restraints"]["links"][0]["parameter"], "FVAR2");
    for (key, n) in [("xyz", 1), ("u", 2), ("occ", 2)] {
        let count = motion["fields"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|item| item[1] == key && item[2].as_array().unwrap().contains(&json!(k)))
            .count();
        assert_eq!(count, n);
    }
    let hold = engine::pro::request(&m, Some(&d), "refine", &json!({"adp":false}))?;
    assert_eq!(hold["shelx_parameters"]["motion"]["fvars"], json!([]));
    assert_eq!(hold["shelx_restraints"]["links"][0]["fixed"], 0.63);
    Ok(())
}
#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn mixed_xyz_occupancy_adp_constraint_roundtrip_and_covariance() -> Result<()> {
    let mut m = io::read("example.res", CODED)?;
    let d = data(&m)?;
    io::shelx::replace_fvars(&mut m, vec![1., 0.588])?;
    m.atoms[0].p.y += 0.005;
    let mut errors = vec![];
    for method in ["analytic", "finite_difference"] {
        let (model, result) = fit(
            &m,
            &d,
            json!({"cycles":35,"parameters":{"jacobian":method}}),
        )?;
        assert!(model.metrics.r1_all.unwrap() < 1e-6);
        let su = result["shelx_variables"][0]["su"].as_f64().unwrap();
        errors.push(su);
        println!("{method} FVAR2 {:.10} ± {su:.9}", model.fvar[1]);
        assert!((model.fvar[1] - 0.63).abs() < 1e-7);
        assert_eq!(result["shelx_restraints"]["rows"], 1);
        assert!(result["shelx_restraints"]["initial"].as_f64().unwrap() > 17.);
        assert!(result["shelx_restraints"]["final"].as_f64().unwrap() < 1e-8);
        let a = &model.atoms[0];
        let us = a.aniso_su.unwrap();
        assert!((a.sigma.unwrap().x - 0.5 * su).abs() < 1e-9);
        assert!((us[0] - 0.08 * su).abs() < 1e-9);
        assert!((us[4] - 0.004 * su).abs() < 1e-9);
        assert!(us[2] < 1e-9);
        assert!((model.atoms[1].occ_su.unwrap() - su).abs() < 1e-9);
        assert!((model.atoms[1].u_su.unwrap() - 0.07 * su).abs() < 1e-9);
        let copy = io::read("again.res", &io::write(&model, "res")?)?;
        for (a, b) in copy.atoms.iter().zip(&model.atoms) {
            assert_eq!(a.coord_code, b.coord_code);
            assert_eq!(a.sof, b.sof);
            assert_eq!(a.u_code, b.u_code);
            assert!((a.p - b.p).norm() < 1e-7);
            assert!((a.u_cart(&copy.cell) - b.u_cart(&model.cell)).norm() < 1e-7)
        }
    }
    assert!((errors[0] / errors[1] - 1.).abs() < 1e-5);
    Ok(())
}
#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn rigid_group_rotates_and_preserves_geometry() -> Result<()> {
    let m = io::read(
        "rigid.res",
        "CELL 0.71073 10 11 12 83 88 97\nLATT 1\nSFAC C N Cl\nUNIT 6 2 2\nFVAR 1\nREM AS1 RIGID C1 C2 C3 N1\nC1 1 0.345 0.23 0.45 11 .025\nC2 1 0.213 0.23 0.48 11 .03\nC3 1 0.176 0.32 0.57 11 .02\nN1 2 0.274 0.358 0.595 11 .028\nCL1 3 0.41 0.61 0.37 11 .04\nHKLF 4\nEND",
    )?;
    let rot = nalgebra::Rotation3::new(V::new(0.05, -0.09, 0.077));
    let mut truth = m.clone();
    let origin = m.atoms[..4].iter().map(|a| a.p).sum::<V>() / 4.;
    for a in &mut truth.atoms[..4] {
        a.p = origin + V::new(0.004, -0.005, 0.003) + m.cell.inv * rot * m.cell.a * (a.p - origin);
    }
    let d = data(&truth)?;
    let (fit, result) = fit(&m, &d, json!({"cycles":30}))?;
    assert_eq!(result["geometry_parameters"]["rigid"], 1);
    assert!(fit.metrics.r1_all.unwrap() < 1e-6);
    for (i, a) in fit.atoms[..4].iter().enumerate() {
        assert!((m.cell.a * (a.p - truth.atoms[i].p)).norm() < 1e-6);
        for j in 0..i {
            assert!(
                ((m.cell.a * (a.p - fit.atoms[j].p)).norm()
                    - (m.cell.a * (m.atoms[i].p - m.atoms[j].p)).norm())
                .abs()
                    < 1e-10
            );
        }
    }
    assert!(fit.xyz_cov.is_some());
    Ok(())
}
#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn co110_riding_groups_and_uncertainties() -> Result<()> {
    let s = Session::example()?;
    let (fit, r) = fit(
        &s.state.model,
        s.state.data()?,
        json!({"cycles":16,"hydrogens":"riding","weight_cycles":2}),
    )?;
    assert_eq!(r["geometry_parameters"]["rotors"], 2);
    assert_eq!(r["geometry_parameters"]["riding_geometry"], 8);
    assert!(fit.metrics.r1.unwrap() < 0.034);
    let q = &fit.metrics;
    assert_eq!(q.rank, q.parameters);
    assert_eq!(
        q.dof,
        Some(q.reflections.unwrap() as i64 - q.parameters.unwrap() as i64)
    );
    assert!(
        q.shift
            .is_some_and(|x| x > 0. && x.is_finite() && x >= q.mean_shift.unwrap())
    );
    assert!(q.shift_parameter.as_ref().is_some_and(|s| !s.is_empty()));
    assert!(q.wr2_gt.is_some_and(|x| x > 0. && x < 0.09));
    assert!(q.sigma_rmse.unwrap() > 0.);
    assert_eq!(
        r["metrics"]["max_shift_parameter"],
        json!(q.shift_parameter)
    );
    assert!(fit.xyz_cov.is_some());
    let mut pivot = None;
    for (a, b) in fit
        .atoms
        .iter()
        .zip(s.state.model.atoms.iter().filter(|a| !a.is_q()))
    {
        if !a.is_h() {
            pivot = Some((a, b));
            continue;
        }
        let (p, q) = pivot.unwrap();
        let length = |x: V| (fit.cell.a * x).norm();
        assert!((length(a.p - p.p) - length(b.p - q.p)).abs() < 1e-7);
        assert!((a.u + p.u * b.u_link.unwrap()).abs() < 1e-8);
        assert!(a.sigma.is_some() && a.u_su.is_some())
    }
    Ok(())
}

#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn noncrystallographic_copies_share_internal_coordinates() -> Result<()> {
    let mut m = io::read(
        "pairs.res",
        "CELL 0.71073 11 10 12 83 88 97\nLATT 1\nSFAC C N Cl\nUNIT 8 4 2\nFVAR 1\nREM AS1 SAMEGROUP 2 C1 C2 N1 C3 C4 N2\nC1 1 0.345 0.23 0.45 11 .025\nC2 1 0.213 0.23 0.48 11 .03\nN1 2 0.176 0.32 0.57 11 .02\nC3 1 0.627 0.34 0.23 11 .025\nC4 1 0.73 0.43 0.26 11 .03\nN2 2 0.75 0.50 0.36 11 .02\nCL1 3 0.415 0.613 0.371 11 .04\nHKLF 4\nEND",
    )?;
    let copy = |m: &mut Model, d: V, angles: V| {
        let rot = nalgebra::Rotation3::new(angles);
        let p = m.atoms[0].p;
        for i in 0..3 {
            m.atoms[i + 3].p = d + m.cell.inv * rot * m.cell.a * (m.atoms[i].p - p);
        }
    };
    copy(&mut m, V::new(0.673, 0.343, 0.245), V::new(0.2, 0.53, 1.2));
    let mut truth = m.clone();
    truth.atoms[1].p.y += 0.002;
    copy(
        &mut truth,
        V::new(0.67, 0.345, 0.25),
        V::new(0.23, 0.50, 1.24),
    );
    let d = data(&truth)?;
    let (model, result) = fit(&m, &d, json!({"cycles":25,"adp":false}))?;
    assert_eq!(result["geometry_parameters"]["copies"], 1);
    assert!(model.metrics.r1_all.unwrap() < 1e-6);
    for i in 0..3 {
        assert!((m.cell.a * (model.atoms[i + 3].p - truth.atoms[i + 3].p)).norm() < 1e-6);
    }
    Ok(())
}
#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn zero_cycles_do_not_move_the_input_or_report_convergence() -> Result<()> {
    let mut m = io::read("coded.res", CODED)?;
    let d = data(&m)?;
    io::shelx::replace_fvars(&mut m, vec![1., 0.59])?;
    let (model, details) = fit(&m, &d, json!({"cycles":0}))?;
    assert_eq!(details["status"], "evaluation");
    assert!(model.metrics.shift.is_none() && model.metrics.mean_shift.is_none());
    assert!(details["success"].is_null());
    assert!((model.fvar[1] - 0.59).abs() < 1e-10);
    for (a, b) in m.atoms.iter().zip(&model.atoms) {
        assert!((a.p - b.p).norm() < 1e-10);
        assert!((a.u_cart(&model.cell) - b.u_cart(&model.cell)).norm() < 1e-10)
    }
    Ok(())
}
