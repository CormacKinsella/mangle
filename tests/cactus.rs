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
    assert!(String::from_utf8_lossy(&r.stderr).contains("cactus v4.0.0"));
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

/// `--pggb` writes a samtools-style `.fai`: each line must point at the first base of its record
/// and give the right length and line geometry (checked against the FASTA itself).
#[test]
fn pggb_writes_faidx_matching_the_fasta() {
    let out = tmp("fai");
    let r = run(&["--pggb", "--line_width", "61"], &out);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    let fa = std::fs::read(out.join("pggb.fa")).unwrap();
    let fai = std::fs::read_to_string(out.join("pggb.fa.fai")).unwrap();
    let headers = fa.split(|&b| b == b'\n').filter(|l| l.first() == Some(&b'>')).count();
    assert_eq!(fai.lines().count(), headers);
    for line in fai.lines() {
        let f: Vec<&str> = line.split('\t').collect();
        let (len, off, lb, lw): (usize, usize, usize, usize) =
            (f[1].parse().unwrap(), f[2].parse().unwrap(), f[3].parse().unwrap(), f[4].parse().unwrap());
        assert_eq!(&fa[off - f[0].len() - 2..off - 1], format!(">{}", f[0]).as_bytes());
        assert_eq!((lb, lw), (len.min(61), len.min(61) + 1));
        // the sequence read through the index is the record's lines joined
        let nl = len.div_ceil(lb);
        let raw: Vec<u8> = fa[off..off + len + nl - 1].iter().copied().filter(|&b| b != b'\n').collect();
        assert_eq!(raw.len(), len, "{}", f[0]);
        assert!(raw.iter().all(|b| b.is_ascii_alphabetic()));
    }
    assert!(!out.join("pggb.fa.gz.gzi").exists());
    std::fs::remove_dir_all(&out).unwrap();
}

/// With `--zip` the `.fai` is the same (uncompressed offsets) and a `.gzi` appears whose first
/// field counts the (compressed, uncompressed) pairs that follow.
#[test]
fn pggb_zip_writes_fai_and_gzi() {
    let out = tmp("faigz");
    let r = run(&["--pggb", "--zip"], &out);
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    assert!(out.join("pggb.fa.gz.fai").exists());
    let gzi = std::fs::read(out.join("pggb.fa.gz.gzi")).unwrap();
    let n = u64::from_le_bytes(gzi[..8].try_into().unwrap()) as usize;
    assert_eq!(gzi.len(), 8 + 16 * n);
    std::fs::remove_dir_all(&out).unwrap();
}
