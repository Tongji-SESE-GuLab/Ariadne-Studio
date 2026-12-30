use anyhow::Result;
use ariadne_studio::{
    crystal::*,
    engine::{self, Config, Run},
    io,
    reflections::{Data, Reflection},
    scattering::Scatter,
};
use serde_json::json;
use std::sync::atomic::AtomicBool;

const TEST: &str = "TITL linked disorder
CELL 0.71073 8 9 11 83 88 97
LATT 1
SFAC C O H
UNIT 4 4 2
FVAR 1 0.63
O1 2 0.18 0.25 0.435 11 0.034
PART 1
C1A 1 10.24 0.41 0.385 21 0.0280
AFIX 43
H1A 3 0.36 0.407 0.382 21 -1.2
AFIX 0
O2A 2 0.10 0.56 0.425 20.7 0.023
PART 2
C1B 1 0.27 0.43 0.412 -21 0.032
O2B 2 0.19 0.57 0.37 -20.7 0.028
PART 0
HKLF 4
END";

fn example() -> Result<(Model, Data)> {
    let mut m = io::read("linked.res", TEST)?;
    let s = Scatter::new(&m)?;
    let mut rows = vec![];
    for h in 1..=9 {
        for k in -6..=6 {
            for l in -5..=5 {
                let hkl = [h, k, l];
                let ic = 0.76 * s.fc(hkl).norm_sqr();
                rows.push(Reflection::new(hkl, ic, 0.25 + 0.02 * ic));
            }
        }
    }
    io::shelx::replace_fvars(&mut m, vec![1., 0.51])?;
    m.atoms[1].p.y += 0.005;
    m.atoms[2].p.y += 0.005;
    m.atoms[1].u = 0.024;
    m.atoms[2].u = 0.024 * 1.2;
    Ok((
        m,
        Data {
            name: "trial".into(),
            rows,
            format: 4,
            notes: vec![],
        },
    ))
}
#[test]
fn links_are_signed_and_per_site() -> Result<()> {
    let (m, d) = example()?;
    let req = engine::pro::request(&m, Some(&d), "refine", &json!({"hydrogens":"riding"}))?;
    let project = &req["shelx_parameters"];
    let occ = &project["occupancies"][0];
    assert_eq!(occ["number"], 2);
    assert_eq!(occ["terms"].as_array().unwrap().len(), 5);
    let minor = &occ["terms"][4];
    assert!((minor["slope"].as_f64().unwrap() + 0.7).abs() < 1e-12);
    assert!((minor["offset"].as_f64().unwrap() - 0.7).abs() < 1e-12);
    assert_eq!(project["riders"][0]["parent"], "C1A");
    assert_eq!(project["fixed_xyz"]["C1A"], json!([0]));
    Ok(())
}

#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn exact_constrained_model_and_analytic_jacobian() -> Result<()> {
    let (m, d) = example()?;
    let mut runs = vec![];
    for jac in ["analytic", "finite_difference"] {
        let req = Run {
            engine: "ariadne-pro".into(),
            action: "refine".into(),
            options: json!({"cycles":30,"hydrogens":"riding","parameters":{"jacobian":jac}}),
        };
        let dir = tempfile::tempdir()?;
        let out = engine::run(
            &Config::default(),
            &req,
            &m,
            Some(&d),
            None,
            dir.path(),
            &AtomicBool::new(false),
        )?;
        let r = out.model.unwrap();
        println!(
            "{jac} R1 {:?} p {:.9} su {:?}, {} variables",
            r.metrics.r1, r.fvar[1], r.atoms[1].occ_su, out.details["metrics"]["n_parameters"]
        );
        assert!(r.metrics.r1.unwrap() < 1e-6);
        assert!((r.fvar[1] - 0.63).abs() < 1e-6);
        assert!((r.atoms[1].p.x - 0.24).abs() < 1e-12);
        assert!((r.atoms[1].p.y - 0.41).abs() < 1e-6);
        assert!((r.atoms[2].u - 1.2 * 0.028).abs() < 1e-6);
        assert!((r.atoms[5].occ - 0.7 * 0.37).abs() < 1e-6);
        assert!(r.xyz_cov.is_some());
        let su = r.atoms[1].occ_su.unwrap();
        assert!(su > 0. && (r.atoms[5].occ_su.unwrap() - 0.7 * su).abs() < 1e-10);
        assert!((r.atoms[2].u_su.unwrap() - 1.2 * r.atoms[1].u_su.unwrap()).abs() < 1e-10);
        let copy = io::read("again.res", &io::write(&r, "res")?)?;
        for (a, b) in r.atoms.iter().zip(&copy.atoms) {
            assert_eq!(a.sof, b.sof);
            assert!((a.occ - b.occ).abs() < 1e-7)
        }
        runs.push(r);
    }
    let (a, b) = (&runs[0], &runs[1]);
    for (x, y) in a
        .xyz_cov
        .as_ref()
        .unwrap()
        .iter()
        .zip(b.xyz_cov.as_ref().unwrap().iter())
    {
        assert!((x - y).abs() < 1e-6 * x.abs() + 1e-12)
    }
    Ok(())
}

#[test]
fn default_with_no_provider_can_still_run_a_local_refinement() -> Result<()> {
    let mut cfg = Config::default();
    cfg.paths
        .insert("ariadne-pro".into(), "missing-runtime".into());
    let mut r = Run {
        engine: "default".into(),
        action: "refine".into(),
        options: json!({}),
    };
    assert_eq!(
        ariadne_studio::jobs::resolve(&cfg, r.clone())?.engine,
        "rust"
    );
    r.engine = "ariadne-pro".into();
    assert!(ariadne_studio::jobs::resolve(&cfg, r).is_err());
    Ok(())
}

#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn combined_solution_keeps_both_candidates_and_correct_provenance() -> Result<()> {
    use ariadne_studio::{jobs::Job, project};
    let mut s = project::read_paths(
        &["examples/Co110.ins".into(), "examples/Co110.hkl".into()],
        None,
    )?;
    let mut r: Run = serde_json::from_value(s.command("autosolve ariadne-pro")?.payload)?;
    assert_eq!(r.options["workflow"], "studio-pro");
    r.options["trials"] = json!(3);
    r.options["keep"] = json!(1);
    r.options["algorithm"] = json!("patterson");
    let tmp = tempfile::tempdir()?;
    let mut j = Job::start(
        &Config::default(),
        r,
        &s,
        "co",
        tmp.path().to_owned(),
        false,
    )?;
    let result = j.outcome()?;
    assert_eq!(result.details["chosen_engine"], "ariadne-pro");
    assert_eq!(result.details["comparison"]["observations"], 4897);
    assert_eq!(
        result.details["pro"]["result"]["metrics"]["identifiable"],
        true
    );
    assert!(
        j.preview(Some("candidate-1.cif"))?["metrics"]["r1"]
            .as_f64()
            .unwrap()
            < 0.04
    );
    assert!(
        j.preview(Some("candidate-2.cif"))?["metrics"]["r1"]
            .as_f64()
            .unwrap()
            < 0.04
    );
    j.apply(&mut s, "co", None)?;
    assert_eq!(
        s.state.model.metadata["computing_structure_solution"],
        "Ariadne Studio (Rust)"
    );
    assert_eq!(
        s.state.model.metadata["computing_structure_refinement"],
        "Ariadne Pro"
    );
    s.command("undo")?;
    assert!(s.state.model.atoms.is_empty());
    Ok(())
}

#[test]
fn fab_indices_follow_merged_observations_with_translation_phases() -> Result<()> {
    let mut m = io::read(
        "a.ins",
        "CELL 0.71073 10 11 12 90 92 90\nLATT -1\nSYMM -X,1/2+Y,-Z\nSFAC C O\nUNIT 2 2\nC1 1 .22 .18 .13 11 .032\nO2 2 .11 .41 .16 11 .021\nHKLF 4\nEND",
    )?;
    m.cards.push("ABIN".into());
    let d = Data {
        format: 4,
        rows: vec![
            Reflection::new([2, 1, 1], 12., 0.2),
            Reflection::new([-2, 1, -1], 14., 0.25),
        ],
        ..Default::default()
    };
    let q =
        engine::pro::request_with_fab(&m, Some(&d), Some("2 1 1 15 7.3\n"), "refine", &json!({}))?;
    let h = &q["reflections"]["hkl"][0];
    let row = q["corrections"]["fab"][0].as_array().unwrap();
    assert_eq!(
        q["corrections"]["coverage"],
        json!({"matched":[1],"total":[1]})
    );
    for i in 0..3 {
        assert_eq!(h[i], row[i]);
    }
    let sign = if h[0] == 2 { 1. } else { -1. };
    assert!((row[3].as_f64().unwrap() - sign * 15.).abs() < 1e-8);
    assert!((row[4].as_f64().unwrap() - sign * 7.3).abs() < 1e-8);
    let (mut m, mut d) = example()?;
    m.cards.push("ABIN".into());
    d.rows.truncate(80);
    let fab = d
        .rows
        .iter()
        .map(|r| format!("{} {} {} 3.2 0\n", r.h[0], r.h[1], r.h[2]))
        .collect::<String>();
    let req = engine::pro::request_with_fab(&m, Some(&d), Some(&fab), "refine", &json!({}))?;
    let keys = req["corrections"]["fab"]
        .as_array()
        .unwrap()
        .iter()
        .map(|r| r.as_array().unwrap()[..3].to_vec())
        .collect::<Vec<_>>();
    for h in req["reflections"]["hkl"].as_array().unwrap() {
        assert!(keys.contains(h.as_array().unwrap()))
    }
    Ok(())
}

fn adp_reference() -> Result<(Model, Data, Model)> {
    use ariadne_studio::edit::Session;
    let mut m = Model::new(
        "ordered ADPs",
        Cell::new([9., 10., 11., 84., 98., 92.])?,
        group_ops(group("P -1").unwrap()),
    );
    m.wavelength = 0.71073;
    for (i, p) in [
        [0.15, 0.2, 0.3],
        [0.23, 0.24, 0.43],
        [0.4, 0.23, 0.12],
        [0.79, 0.52, 0.73],
        [0.22, 0.44, 0.77],
    ]
    .iter()
    .enumerate()
    {
        let mut a = Atom::new(&format!("C{}", i + 1), "C", V::from(*p));
        let u = tensor([0.062, 0.041, 0.021, 0.005, 0.004, -0.006]);
        a.aniso = Some(m.cell.cif_u(u));
        a.u = u.trace() / 3.;
        m.atoms.push(a)
    }
    let mut s = Session::new("linked.ins", m, None);
    s.command("xf.rm.ShareADP C1 C2 -s")?;
    s.state
        .model
        .cards
        .push("RADP 120 C3 C4 C5 @vector C1 C2 @angles 240 120 @vary 0 1".into());
    s.command(
        "xf.rm.UpdateCR(rotating_adp,0,1.25,-10,20,30) >> xf.rm.UpdateCR(rotated_adp,1,124)",
    )?;
    let reference = s.state.model.clone();
    let scatter = Scatter::new(&reference)?;
    let mut rows = vec![];
    for h in 1..=7 {
        for k in -6..=6 {
            for l in -5..=5 {
                let h = [h, k, l];
                let ic = 1.2 * scatter.fc(h).norm_sqr();
                rows.push(Reflection::new(h, ic, 0.2 + 0.012 * ic));
            }
        }
    }
    s.state.model.atoms[0].p.y += 0.002;
    s.command(
        "xf.rm.UpdateCR(rotating_adp,0,1.13,-12,18,32) >> xf.rm.UpdateCR(rotated_adp,1,118)",
    )?;
    Ok((
        s.state.model,
        Data {
            name: "adp.hkl".into(),
            rows,
            format: 4,
            notes: vec![],
        },
        reference,
    ))
}
#[test]
fn projection_freezes_only_the_dependent_tensor() -> Result<()> {
    let (m, d, _) = adp_reference()?;
    let req = engine::pro::request(&m, Some(&d), "refine", &json!({}))?;
    let flags = req["structure"]["atoms"]
        .as_array()
        .unwrap()
        .iter()
        .map(|a| a["refine_u"].as_bool().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(flags, [true, false, true, false, false]);
    assert_eq!(
        req["shelx_parameters"]["rotations"][2]["refine_rotation"],
        true
    );
    let options = json!({"controls":false});
    let ignored = engine::pro::request(&m, Some(&d), "refine", &options)?;
    assert!(
        ignored["shelx_parameters"]["rotations"].is_null()
            && ignored["structure"]["atoms"][1]["refine_u"] == true
    );
    Ok(())
}
#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn pro_rotations_and_covariance() -> Result<()> {
    let (m, d, reference) = adp_reference()?;
    let mut candidates = vec![];
    for jac in ["analytic", "finite_difference"] {
        let req = Run {
            engine: "ariadne-pro".into(),
            action: "refine".into(),
            options: json!({"cycles":35,"parameters":{"jacobian":jac}}),
        };
        let dir = tempfile::tempdir()?;
        let out = engine::run(
            &Config::default(),
            &req,
            &m,
            Some(&d),
            None,
            dir.path(),
            &AtomicBool::new(false),
        )?;
        let fit = out.model.unwrap();
        let rotated = &out.details["rotated_adp"];
        println!(
            "{jac} R1(all) {:?}, scale {}, last angle {}, warnings {:?}",
            fit.metrics.r1_all, rotated[0]["scale"], rotated[2]["angle"], out.notes
        );
        assert!(fit.metrics.r1_all.unwrap() < 1e-6);
        assert!((rotated[0]["scale"].as_f64().unwrap() - 1.25).abs() < 1e-5);
        assert!((rotated[2]["angle"].as_f64().unwrap() - 124.).abs() < 1e-4);
        for (a, b) in fit.atoms.iter().zip(&reference.atoms) {
            assert!((a.p - b.p).norm() < 1e-6);
            assert!((a.u_cart(&fit.cell) - b.u_cart(&reference.cell)).norm() < 1e-6);
            assert!(a.aniso_su.is_some(), "{:?}", out.notes);
        }
        candidates.push(fit)
    }
    for (a, b) in candidates[0].atoms.iter().zip(&candidates[1].atoms) {
        for (x, y) in a.aniso_su.unwrap().into_iter().zip(b.aniso_su.unwrap()) {
            assert!((x - y).abs() < 1e-4 * x.abs() + 1e-10, "{x} / {y}");
        }
    }
    Ok(())
}

#[test]
#[ignore = "requires the local Ariadne Pro SDK"]
fn coupled_restraints_match_rust_and_constrain_occupancy() -> Result<()> {
    use ariadne_studio::{edit::Session, native::restraint};
    let (mut m, d) = example()?;
    // Force a measurable shift away from the exact-data optimum. The
    // independent Pro JSON term must also contribute, exactly once.
    m.cards.extend(
        [
            "SUMP 0.66 0.0001 1 2",
            "EQIV $1 -X,-Y,-Z",
            "DFIX 10.0 0.08 O1 O2A_$1",
            "SADI 0.04 O1 C1A O1 C1B",
            "DELU 0.01 O1 C1A",
            "AANGLE 125 10 C1A O1 O2A",
            "AVOL 0.012 0.005 O1 O2A",
            "AUEQ 0 0.02 O1 O2A",
            "ATORSION 40 8 H1A C1A O1 O2A",
        ]
        .map(str::to_owned),
    );
    let mut values = vec![];
    for jac in ["analytic", "finite_difference"] {
        let opt = json!({"cycles":40,"parameters":{"jacobian":jac},"hydrogens":"riding",
          "restraints":[{"type":"distance","atoms":["O1","C1A"],"target":1.57,"sigma":0.02}]});
        let req = Run {
            engine: "ariadne-pro".into(),
            action: "refine".into(),
            options: opt,
        };
        let tmp = tempfile::tempdir()?;
        let r = engine::run(
            &Config::default(),
            &req,
            &m,
            Some(&d),
            None,
            tmp.path(),
            &AtomicBool::new(false),
        )?;
        let model = r.model.unwrap();
        let details = &r.details["shelx_restraints"];
        let metrics = &r.details["metrics"];
        let checked = restraint::inspect(&model)?;
        let initial = restraint::inspect(&m)?;
        let to = |q: &serde_json::Value| q.as_f64().unwrap();
        println!(
            "{jac} p={} su={:?}, residuals {} evaluations {}",
            model.fvar[1], model.atoms[1].occ_su, details["rows"], details["evaluations"]
        );
        assert_eq!(details["groups"].as_array().unwrap().len(), 8);
        assert_eq!(
            details["rows"].as_u64().unwrap() + 1,
            metrics["restraint_residual_count"].as_u64().unwrap()
        );
        assert!((to(&details["initial"]) - to(&initial["final"])).abs() < 1e-6_f64);
        assert!((to(&details["final"]) - to(&checked["final"])).abs() < 1e-6_f64);
        let extra = ((model.cell.a * (model.atoms[0].p - model.atoms[1].p)).norm() - 1.57) / 0.02;
        assert!(
            (to(&details["final"]) + extra * extra - to(&metrics["restraint_sum_squares"])).abs()
                < 1e-6_f64
        );
        assert!(model.fvar[1] > 0.644 && model.fvar[1] < 0.66);
        values.push((model.fvar[1], model.atoms[1].occ_su.unwrap()));
    }
    assert!((values[0].0 - values[1].0).abs() < 1e-7);
    assert!((values[0].1 / values[1].1 - 1.).abs() < 1e-4);
    let mut s = Session::example()?;
    s.command("DFIX 10.04 0.02 N11 N21@2_555 >> RIGU 0.004 CO N11 N21 >> SIMU 0.04 0.08 2.1 CO N11 N21 >> ISOR 0.1 F11 >> FLAT 0.04 C13 C14 C15 C16")?;
    let tmp = tempfile::tempdir()?;
    let req = Run {
        engine: "ariadne-pro".into(),
        action: "refine".into(),
        options: json!({"cycles":6,"weight_cycles":1}),
    };
    let fit = engine::run(
        &Config::default(),
        &req,
        &s.state.model,
        Some(s.state.data()?),
        None,
        tmp.path(),
        &AtomicBool::new(false),
    )?;
    let detail = &fit.details["shelx_restraints"];
    let model = fit.model.unwrap();
    let checked = restraint::inspect(&model)?;
    assert_eq!(detail["rows"], 32);
    assert!(model.metrics.r1.unwrap() < 0.033);
    for (q, r) in detail["groups"]
        .as_array()
        .unwrap()
        .iter()
        .zip(checked["groups"].as_array().unwrap())
    {
        assert!((q["final"].as_f64().unwrap() - r["final"].as_f64().unwrap()).abs() < 1e-6);
    }
    Ok(())
}
