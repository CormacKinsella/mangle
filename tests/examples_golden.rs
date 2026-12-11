//! Byte-level check of every file mangle writes for `examples/`, in both modes (a `--vcf` run plus the `pggb.fa` of a `--pggb` run).
//! Each output file is pinned by name and md5 (mangle.log is skipped: it holds a timestamp). The example
//! inputs are pinned too, so a failure is clearly either "inputs edited" or "output changed".
//! If a change to the output is intended, replace the lists below with the "actual" listing the failure prints.
use std::path::Path;
use std::process::Command;

fn md5_hex(path: &Path) -> String {
    format!("{:x}", md5::compute(std::fs::read(path).unwrap()))
}

fn listing(dir: &Path) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .filter(|n| n != "mangle.log")
        .collect();
    names.sort();
    names.iter().map(|n| format!("{n} {}", md5_hex(&dir.join(n)))).collect()
}

/// Runs mangle with `extra` flags and returns the listing of what it wrote.
fn run_with(mode: &str, extra: &[&str]) -> Vec<String> {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let out = std::env::temp_dir().join(format!("mangle_examples_golden_{}_{mode}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let run = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--seed", "42", "--mode", mode])
        .args(extra)
        .arg("-o")
        .arg(&out)
        .arg("-s")
        .arg(ex.join("variant_spec.tsv"))
        .arg(ex.join("input.fasta"))
        .output()
        .unwrap();
    assert!(run.status.success(), "{}", String::from_utf8_lossy(&run.stderr));
    let got = listing(&out);
    std::fs::remove_dir_all(&out).unwrap();
    got
}

/// Normal run (with VCFs) plus the `pggb.fa` of a `--pggb` run, which must not write per-product FASTAs.
fn run_mode(mode: &str) -> Vec<String> {
    let mut got = run_with(mode, &["--vcf"]);
    let pggb = run_with(mode, &["--pggb"]);
    assert!(pggb.iter().all(|l| !l.starts_with("product_")), "--pggb alone wrote products: {pggb:?}");
    got.extend(pggb.into_iter().filter(|l| l.starts_with("pggb.fa ")));
    got.sort();
    got
}

fn check(what: &str, got: Vec<String>, want: &[&str]) {
    assert_eq!(got, want, "{what} changed; actual listing:\n{:#?}", got);
}

#[test]
fn example_inputs_unchanged() {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let got: Vec<String> =
        ["input.fasta", "panSN_input.fasta", "variant_spec.tsv"].iter().map(|n| format!("{n} {}", md5_hex(&ex.join(n)))).collect();
    check("example inputs", got, INPUTS);
}

#[test]
fn examples_cumulative_output_is_byte_identical() {
    check("cumulative output", run_mode("cumulative"), CUMULATIVE);
}

#[test]
fn examples_single_output_is_byte_identical() {
    check("single output", run_mode("single"), SINGLE);
}

const INPUTS: &[&str] = &[
    "input.fasta 4a3d92312afbdaae3b031de493f4fdae",
    "panSN_input.fasta 858d72b37536f3b114d29ba266b72921",
    "variant_spec.tsv bcef94a9dbd028453c3dce64f960d5b2",
];
const CUMULATIVE: &[&str] = &[
    "pggb.fa 9fc24a07c077b0472fe1b7e84045b495",
    "product_0000.fa 99148d1c661f9394ee201568dbd08c74",
    "product_0001.fa 9f38764a59f3aca218ad57b61d7bb53d",
    "product_0001.vcf 88fe799b4b8d10af0cbf8d7042e88c32",
    "product_0002.fa ca21f08f92e022225b0daed2b44bd80e",
    "product_0002.vcf afa8eb60948a0d292178829f76d16d94",
    "product_0003.fa 42ae41b920da04d6ac083000bde07c9f",
    "product_0003.vcf 4d7b4cc1f3aa7ebaf60bd700c3e347d4",
    "product_0004.fa 84010d4917d9b42d454f3ac6239508ad",
    "product_0004.vcf 78589304b1fa8d4c18ff9b9bb5b03963",
    "product_0005.fa 02eac3432e55ac69acf57047ee094899",
    "product_0005.vcf 5a97da178d980fcd088ec3069cb6d2d3",
    "product_0006.fa 6b00fd13187d3d19a8089fb714e2b33d",
    "product_0006.vcf 9c029cdf9cab63504d94edb17367ee76",
    "product_0007.fa c23bc4191466d3a92765e835c01b1c5c",
    "product_0007.vcf cf7870cc5bc6e18c8c0fe6eb4046c497",
    "products.tsv 8a43eec7f57c60e73a5dd61eb36730ff",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
];
const SINGLE: &[&str] = &[
    "pggb.fa 692349847fa3cee987a69916b2b1c6bf",
    "product_0000.fa 99148d1c661f9394ee201568dbd08c74",
    "product_0001.fa 9f38764a59f3aca218ad57b61d7bb53d",
    "product_0001.vcf 88fe799b4b8d10af0cbf8d7042e88c32",
    "product_0002.fa ca21f08f92e022225b0daed2b44bd80e",
    "product_0002.vcf afa8eb60948a0d292178829f76d16d94",
    "product_0003.fa 4fcb57704cbac93daa6157fbb9e13b8b",
    "product_0003.vcf 619ca036392b58631449261ddf8adf85",
    "product_0004.fa c5269d80ededb80643361ccaf3456484",
    "product_0004.vcf d631bf10e646855c21c05fbc3779b7c1",
    "product_0005.fa 6656a4605c3a15b6b273af9840b3c8bb",
    "product_0005.vcf 3646acff731327b525d825eec18fa665",
    "product_0006.fa a78b62a0eb07860de4808fb6b78c35c8",
    "product_0006.vcf fac7a3b0466145448d6e7b87ab443b72",
    "product_0007.fa 27d47554e047fb8beb1aa8fa5f27e7c5",
    "product_0007.vcf 3034520ad02cce8f46449c9fbd2e30f7",
    "products.tsv 6e7c1ff4409fdb471cb915b4f4a2f29b",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
];
