//! The command line ends every error with its code (docs/manual/errors.md) and exit code 1
use std::process::Command;

fn run(args: &[&str]) -> (i32, String) {
    let o = Command::new(env!("CARGO_BIN_EXE_kir-wgs")).args(args).output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned())
}

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("kirwgs-cli-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

#[test]
fn no_arguments() {
    let (c, e) = run(&[]);
    assert_eq!(c, 1);
    assert!(e.contains("error KW-E001"), "{e}");
}

#[test]
fn database_missing() {
    let d = tmp("db");
    let missing = d.join("nodb");
    let (c, e) = run(&[missing.to_str().unwrap(), "a.fq", "b.fq", d.join("out").to_str().unwrap()]);
    assert_eq!(c, 1);
    assert!(e.contains("error KW-E002"), "{e}");
    // a folder without kirdb.json.gz
    let (c, e) = run(&[d.to_str().unwrap(), "a.fq", "b.fq", d.join("out").to_str().unwrap()]);
    assert_eq!(c, 1);
    assert!(e.contains("error KW-E002"), "{e}");
}

#[test]
fn build_db_needs_kir_dat() {
    let d = tmp("bdb");
    let f = d.join("hla.dat");
    std::fs::write(&f, "ID   HLA00001; SV 1; standard; DNA; HUM; 3503 BP.\n").unwrap();
    let (c, e) = run(&["build-db", f.to_str().unwrap(), d.join("out").to_str().unwrap()]);
    assert_eq!(c, 1);
    assert!(e.contains("error KW-E030"), "{e}");
    let (c, e) = run(&["build-db", d.join("none.dat").to_str().unwrap(), d.join("out").to_str().unwrap()]);
    assert_eq!(c, 1);
    assert!(e.contains("error KW-E010"), "{e}");
}
