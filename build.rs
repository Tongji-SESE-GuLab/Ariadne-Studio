use std::{env, fs, path::Path};
fn add(dir: &Path, out: &mut String) {
    let mut files = fs::read_dir(dir)
        .unwrap()
        .map(|x| x.unwrap().path())
        .collect::<Vec<_>>();
    files.sort();
    for p in files {
        if p.file_name().unwrap().to_string_lossy().starts_with('.') || p.is_symlink() {
            continue;
        }
        if p.is_dir() {
            add(&p, out);
            continue;
        }
        let name = p
            .strip_prefix("ui")
            .unwrap()
            .to_str()
            .unwrap()
            .replace('\\', "/");
        let asset = p.canonicalize().unwrap();
        out.push_str(&format!("({name:?},include_bytes!({asset:?})),\n"));
    }
}
fn main() {
    println!("cargo:rerun-if-changed=ui");
    if env::var_os("CARGO_FEATURE_MAC_WINDOW").is_some()
        && env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("macos")
    {
        println!("cargo:rerun-if-changed=platform/macos/Studio.m");
        let obj = Path::new(&env::var_os("OUT_DIR").unwrap()).join("studio_mac.o");
        let arch = match env::var("CARGO_CFG_TARGET_ARCH").as_deref() {
            Ok("aarch64") => "arm64",
            Ok("x86_64") => "x86_64",
            _ => panic!("Unsupported macOS architecture"),
        };
        let status = std::process::Command::new("xcrun")
            .args([
                "clang",
                "-arch",
                arch,
                "-mmacosx-version-min=14.0",
                "-fobjc-arc",
                "-O2",
                "-Wall",
                "-c",
                "platform/macos/Studio.m",
                "-o",
            ])
            .arg(&obj)
            .status()
            .expect("Xcode Command Line Tools");
        assert!(status.success(), "AppKit shell compilation");
        println!("cargo:rustc-link-arg-bin=ariadne-studio={}", obj.display());
        for f in ["Cocoa", "WebKit"] {
            println!("cargo:rustc-link-lib=framework={f}");
        }
        println!("cargo:rustc-link-lib=objc");
    }
    let mut code = String::from("static ASSETS:&[(&str,&[u8])]=&[\n");
    add(Path::new("ui"), &mut code);
    code += "];\n";
    fs::write(
        Path::new(&env::var_os("OUT_DIR").unwrap()).join("ui.rs"),
        code,
    )
    .unwrap();
}
