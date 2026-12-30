use ariadne_studio::{io, reflections::*, scattering};
#[test]
fn co110_observed() {
    let m = io::read("res", include_str!("../examples/Co110.res")).unwrap();
    let r = Data::parse("Co110.hkl", include_str!("../examples/Co110.hkl"), 4).unwrap();
    let stats = r.stats(&m, true).unwrap();
    println!("{} {} {}", stats["all"], stats["unique"], stats["r_int"]);
    let f = scattering::eval(&m, &r, true).unwrap();
    println!("factors {} {} {} {}", f.n, f.scale, f.r1_all, f.r1.unwrap());
    assert!((f.r1.unwrap() - 0.0312).abs() < 0.012);
    assert!(f.n > 4750);
    let fcf = scattering::fcf(&m, &f);
    let d = Data::parse("1.fcf", &fcf, 4).unwrap();
    assert_eq!(d.rows.len(), f.rows.len());
    assert!(d.rows.iter().all(|r| r.phase.is_some()));
}
#[test]
fn attached_hkl() {
    let Some(base) = std::env::var_os("S") else {
        return;
    };
    let s =
        std::fs::read_to_string(std::path::Path::new(&base).join("sucrose/sucrose.cif")).unwrap();
    let m = io::read("cif", &s).unwrap();
    let d = Data::parse("sucrose.cif", &s, 4).unwrap();
    let h =
        std::fs::read_to_string(std::path::Path::new(&base).join("sucrose/sucrose.hkl")).unwrap();
    let r = Data::parse("sucrose.hkl", &h, 4).unwrap();
    println!("attached {} external {}", d.rows.len(), r.rows.len());
    assert_eq!(d.rows.len(), r.rows.len());
    assert!((d.rows[0].i - r.rows[0].i).abs() < 0.0001);
    let f = scattering::eval(&m, &d, true).unwrap();
    println!("sucrose {} r1 {:.5}", f.n, f.r1.unwrap());
    assert!(f.r1.unwrap() < 0.06)
}
