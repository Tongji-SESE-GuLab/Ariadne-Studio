use ariadne_studio::{engine::*, io, reflections::*};
use serde_json::json;
use std::{path::PathBuf, sync::atomic::AtomicBool};
#[test]
#[ignore = "requires installed crystallographic programs"]
fn backends() {
    let cfg = Config::default();
    let m = io::read("res", include_str!("../examples/Co110.res")).unwrap();
    let r = Data::parse("Co110.hkl", include_str!("../examples/Co110.hkl"), 4).unwrap();
    let providers=std::env::var("VERIFY").unwrap_or_else(|_|"ariadne-pro:inspect ariadne-pro:refine ariadne-pro:solve shelxt:solve shelxl:refine olex2c:reference platon:check".into());
    let mut errors = vec![];
    for provider in providers.split_whitespace() {
        let (engine, action) = provider.split_once(':').unwrap();
        let root =
            PathBuf::from(std::env::var_os("WORK").unwrap_or_else(|| std::env::temp_dir().into()));
        let dir = tempfile::Builder::new()
            .prefix("studio-case-")
            .tempdir_in(root)
            .unwrap()
            .keep();
        let req = Run {
            engine: engine.into(),
            action: action.into(),
            options: json!({"cycles":12,"trials":2,"iterations":150,"command":"info CO"}),
        };
        println!("{engine} {action} {}", dir.display());
        match run(
            &cfg,
            &req,
            &m,
            Some(&r),
            None,
            &dir,
            &AtomicBool::new(false),
        ) {
            Ok(o) => {
                let model = o.model.as_ref();
                println!(
                    "{engine} {action} {:.2}s n={:?} R1={:?} wR2={:?} gof={:?} converged={:?}",
                    o.elapsed,
                    model.map(|x| x.atoms.len()),
                    model.and_then(|x| x.metrics.r1),
                    model.and_then(|x| x.metrics.wr2),
                    model.and_then(|x| x.metrics.gof),
                    o.details["success"]
                );
                if action == "refine" {
                    assert!(model.unwrap().metrics.r1.unwrap() < 0.05);
                }
                if action == "solve" {
                    assert!(model.unwrap().atoms.len() > 10);
                }
                if action == "inspect" {
                    assert_eq!(o.details["atoms"], 49);
                }
                if action == "reference" {
                    assert!(o.details["text"].as_str().unwrap().contains("0.099"));
                }
                if action == "check" {
                    assert!(o.details["text"].as_str().is_some_and(|x| x.len() > 50));
                }
            }
            Err(e) => {
                println!("ERROR {e:#}");
                errors.push(provider)
            }
        }
    }
    assert!(errors.is_empty(), "{errors:?}");
}
