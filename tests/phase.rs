use ariadne_studio::{io, native::phase, project};
use serde_json::{Value, json};
use std::{path::PathBuf, sync::atomic::AtomicBool};

#[test]
#[ignore = "native phase search evaluation with specified dataset"]
fn evaluate() {
    let path = std::env::var("SAMPLE").unwrap_or("examples/Co110.ins".into());
    let base = PathBuf::from(path);
    let tmp = tempfile::tempdir().unwrap();
    let work =
        std::env::var_os("PHASE_OUTPUT").map_or_else(|| tmp.path().to_owned(), PathBuf::from);
    if work != tmp.path() {
        std::fs::create_dir(&work).expect("set PHASE_OUTPUT to a new empty folder")
    }
    let s = project::read_paths(&[base.clone(), base.with_extension("hkl")], None).unwrap();
    let mut m = s.state.model.clone();
    m.atoms.clear();
    let now = std::time::Instant::now();
    let o: Value = serde_json::from_str(&std::env::var("PHASE").unwrap_or("{}".into())).unwrap();
    let result = phase::search(
        &m,
        s.state.data().unwrap(),
        &o,
        &AtomicBool::new(false),
        None,
    )
    .unwrap();
    for t in result.details["attempts"].as_array().unwrap() {
        println!("{t}")
    }
    println!("elapsed {:.2} seconds", now.elapsed().as_secs_f64());
    for (i, c) in result.candidates.iter().enumerate() {
        let p = work.join(format!(
            "{}-solution-{i}.res",
            base.file_stem().unwrap().to_string_lossy()
        ));
        println!(
            "{} {} r1 {:.4} {}",
            c.method,
            c.model.atoms.len(),
            c.r1,
            p.display()
        );
        std::fs::write(p, io::write(&c.model, "res").unwrap()).unwrap()
    }
    if std::env::var_os("TYPE_TEST").is_some() {
        let c = &result.candidates[0];
        let a = ariadne_studio::native::typing::assign(
            &c.model,
            s.state.data().unwrap(),
            &AtomicBool::new(false),
        )
        .unwrap();
        let p = work.join(format!(
            "{}-typed",
            base.file_stem().unwrap().to_string_lossy()
        ));
        std::fs::write(p.with_extension("json"), a.details.to_string()).unwrap();
        let fit = ariadne_studio::native::ls::refine(
            &a.model,
            s.state.data().unwrap(),
            &json!({"cycles":12,"wght":[0.06,0.1]}),
            None,
            &AtomicBool::new(false),
            None,
        )
        .unwrap();
        println!("typed R1 {:?}", fit.model.metrics.r1);
        std::fs::write(
            p.with_extension("res"),
            io::write(&fit.model, "res").unwrap(),
        )
        .unwrap()
    }
    assert!(!result.candidates.is_empty());
    assert_ne!(result.details, json!(null))
}

/// An INS without sites and raw diffraction intensities are sufficient. Load
/// reference coordinates only after the output has been generated.
#[test]
fn recover_known_sites_from_observations_only() {
    use ariadne_studio::{crystal::*, engine};
    let empty = project::read_paths(
        &["examples/Co110.ins".into(), "examples/Co110.hkl".into()],
        None,
    )
    .unwrap();
    let s = &empty.state;
    assert!(s.model.atoms.is_empty());
    let dir = tempfile::tempdir().unwrap();
    let req = engine::Run {
        engine: "rust".into(),
        action: "autosolve".into(),
        options: json!({"trials":3,"keep":1,"algorithm":"patterson"}),
    };
    let out = engine::run(
        &Default::default(),
        &req,
        &s.model,
        s.data().ok(),
        None,
        dir.path(),
        &AtomicBool::new(false),
    )
    .unwrap();
    let result = out.model.unwrap();
    println!("Final {:?} {:?}", result.metrics, out.notes);
    println!("{}", out.details["stages"]);
    let reference = io::read("reference.res", include_str!("../examples/Co110.res")).unwrap();
    let reference_sites = reference
        .atoms
        .iter()
        .filter(|a| !a.is_h() && !a.is_q())
        .collect::<Vec<_>>();
    let hits = result
        .atoms
        .iter()
        .filter(|a| !a.is_h())
        .collect::<Vec<_>>();
    assert_eq!(hits.len(), reference_sites.len());
    assert_eq!(result.group, reference.group);
    let mut errors = vec![];
    for atom in reference_sites {
        let error = hits
            .iter()
            .filter(|b| b.el == atom.el)
            .flat_map(|b| result.orbit(b.p))
            .map(|(_, p)| result.cell.closest(p - atom.p).2)
            .fold(f64::INFINITY, f64::min);
        assert!(error < 0.06, "{}: {error}", atom.label);
        errors.push(error)
    }
    let rms = (errors.iter().map(|x| x * x).sum::<f64>() / errors.len() as f64).sqrt();
    assert!(rms < 0.025);
    assert!(result.metrics.r1.unwrap() < 0.065);
    let candidate: Model =
        serde_json::from_slice(&std::fs::read(dir.path().join("candidate-1.json")).unwrap())
            .unwrap();
    assert_eq!(candidate.metrics.r1, result.metrics.r1);
    assert!(candidate.atoms[0].sigma.is_some());
    assert_eq!(out.details["phase_search"]["n_atoms_cell"], 66);
    let blank = phase::blank(&reference);
    assert!(blank.atoms.is_empty());
    assert!(
        phase::search(
            &blank,
            s.data().unwrap(),
            &json!({}),
            &AtomicBool::new(true),
            None
        )
        .is_err()
    );
}
