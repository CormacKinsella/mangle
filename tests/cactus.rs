//! `--cactus` / `--pggb` / `--zip`: seqfile contents, gzip output and which FASTAs are written.
use std::path::Path;
use std::process::{Command, Output};

fn run(extra: &[&str], out: &Path) -> Output {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures");
    Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--mode", "ladder"])
        .args(extra)
        .arg("-o")
        .arg(out)
        .arg("-s")
        .arg(ex.join("micro_spec.csv"))
        .arg(ex.join("input.fasta"))
        .output()
        .unwrap()
}

fn tmp(name: &str) -> std::path::PathBuf {
    let d = std::env::temp_dir().join(format!("mangle_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

#[test]
fn seqfile_lists_absolute_product_paths() {
    let out = tmp("cactus");
    let r = run(&["--cactus"], &out);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let seqfile = std::fs::read_to_string(out.join("cactus_seqfile.txt")).unwrap();
    for line in seqfile.lines() {
        let (name, path) = line.split_once('\t').unwrap();
        assert!(!name.contains('.') && !name.contains('#'));
        assert!(Path::new(path).is_absolute() && Path::new(path).exists(), "{path}");
    }
    assert_eq!(seqfile.lines().count(), 2);
    assert!(String::from_utf8_lossy(&r.stderr).contains("cactus version 4"));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn zip_writes_gzip_for_cactus_and_pggb() {
    let out = tmp("zip");
    let r = run(&["--cactus", "--pggb", "--zip"], &out);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    for f in ["pggb.fa.gz", "product_0000.fa.gz", "product_0001.fa.gz"] {
        assert_eq!(&std::fs::read(out.join(f)).unwrap()[..2], &[0x1f, 0x8b], "{f}");
    }
    assert!(std::fs::read_to_string(out.join("cactus_seqfile.txt")).unwrap().contains("product_0001.fa.gz"));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn zip_alone_compresses_products() {
    let out = tmp("zipalone");
    let r = run(&["--zip"], &out);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert_eq!(&std::fs::read(out.join("product_0001.fa.gz")).unwrap()[..2], &[0x1f, 0x8b]);
    assert!(!out.join("product_0001.fa").exists());
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn pggb_alone_skips_products_but_cactus_keeps_them() {
    let out = tmp("pggbonly");
    assert!(run(&["--pggb"], &out).status.success());
    assert!(out.join("pggb.fa").exists() && !out.join("product_0001.fa").exists());
    std::fs::remove_dir_all(&out).unwrap();
    let out = tmp("pggbcactus");
    assert!(run(&["--pggb", "--cactus"], &out).status.success());
    assert!(out.join("pggb.fa").exists() && out.join("product_0001.fa").exists());
    std::fs::remove_dir_all(&out).unwrap();
}
