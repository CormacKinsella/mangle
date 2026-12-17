//! Byte-level check of every file mangle writes for the copies of the example inputs in `tests/fixtures/` (so tweaking `examples/` never breaks tests), in each mode (a `--vcf --cactus` run plus the `pggb.fa` of a `--pggb` run).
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
    // The Cactus seqfile holds absolute paths into the (per-process) output directory: hash it with that prefix masked.
    let root = std::fs::canonicalize(dir).unwrap().display().to_string();
    names
        .iter()
        .map(|n| match n.as_str() {
            "cactus_seqfile.txt" => {
                let text = std::fs::read_to_string(dir.join(n)).unwrap().replace(&root, "<out>");
                format!("{n} {:x}", md5::compute(text))
            }
            _ => format!("{n} {}", md5_hex(&dir.join(n))),
        })
        .collect()
}

/// Runs mangle with `extra` flags and returns the listing of what it wrote.
fn run_with(mode: &str, extra: &[&str]) -> Vec<String> {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures");
    let out = std::env::temp_dir().join(format!("mangle_examples_golden_{}_{mode}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let run = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--seed", "42", "--mode", mode])
        .args(extra)
        .arg("-o")
        .arg(&out)
        .arg("-s")
        .arg(ex.join(if mode == "mix" { "mix_spec.csv" } else { "variant_spec.csv" }))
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
    let mut got = run_with(mode, &["--vcf", "--cactus"]);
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
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures");
    let got: Vec<String> =
        ["input.fasta", "panSN_input.fasta", "variant_spec.csv", "mix_spec.csv"].iter().map(|n| format!("{n} {}", md5_hex(&ex.join(n)))).collect();
    check("example inputs", got, INPUTS);
}

#[test]
fn examples_ladder_output_is_byte_identical() {
    check("ladder output", run_mode("ladder"), LADDER);
}

#[test]
fn examples_mix_output_is_byte_identical() {
    check("mix output", run_mode("mix"), MIX);
}

#[test]
fn examples_star_output_is_byte_identical() {
    check("star output", run_mode("star"), STAR);
}

const INPUTS: &[&str] = &[
    "input.fasta 4a3d92312afbdaae3b031de493f4fdae",
    "panSN_input.fasta 858d72b37536f3b114d29ba266b72921",
    "variant_spec.csv d2faddd542b6c2453c11ef5c20726397",
    "mix_spec.csv 254515df9b210ddf3df0c04307e3ac9e",
];
const LADDER: &[&str] = &[
    "cactus_seqfile.txt 44774220cdd2468ac242ed703b49523b",
    "pggb.fa 9fc24a07c077b0472fe1b7e84045b495",
    "product_0000.fa 99148d1c661f9394ee201568dbd08c74",
    "product_0001.fa 9f38764a59f3aca218ad57b61d7bb53d",
    "product_0002.fa ca21f08f92e022225b0daed2b44bd80e",
    "product_0003.fa 42ae41b920da04d6ac083000bde07c9f",
    "product_0004.fa 84010d4917d9b42d454f3ac6239508ad",
    "product_0005.fa 02eac3432e55ac69acf57047ee094899",
    "product_0006.fa 6b00fd13187d3d19a8089fb714e2b33d",
    "product_0007.fa c23bc4191466d3a92765e835c01b1c5c",
    "products.tsv 8a43eec7f57c60e73a5dd61eb36730ff",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
    "variants.vcf af477daacbc3e17d5d83deaa5d5930e4",
];
const MIX: &[&str] = &[
    "cactus_seqfile.txt 202c4ee0c6168d4424ea39a5971bd157",
    "pggb.fa 9e90f8f4ce48a8d45ebd2964d26634d4",
    "product_0000.fa 99148d1c661f9394ee201568dbd08c74",
    "product_0001.fa e8163daaabc3041397480903a907911e",
    "product_0002.fa ccaee7c1aae22fe2a7fa2181d2e35a8a",
    "product_0003.fa cdf87014493d6fc01cf0ad52c7a61471",
    "product_0004.fa dbf00568870b884b99d977681cb64de7",
    "product_0005.fa 91a1475a170979832fca76507fae951b",
    "product_0006.fa a858dd7ea2cf82bcb582b199799d6816",
    "product_0007.fa 98c95e0148106972fd40e10b67f64084",
    "product_0008.fa 90a8cd97809bc8434d577a9c3c16d5b8",
    "product_0009.fa a7c356784f2361ee3f16bd6edc8de18b",
    "product_0010.fa ec603e29eb9c06ca698b7f3d4874764b",
    "products.tsv ea45fd970445a2312ede515897b497d6",
    "resolved_catalogue.tsv 01820224c1ad760bc8f8c2f50063be31",
    "variants.bed cb7c17aea3f16212ab2ae49be6036508",
    "variants.vcf 15dfb43dc96065b6645964f4e75e064c",
];
const STAR: &[&str] = &[
    "cactus_seqfile.txt 44774220cdd2468ac242ed703b49523b",
    "pggb.fa 692349847fa3cee987a69916b2b1c6bf",
    "product_0000.fa 99148d1c661f9394ee201568dbd08c74",
    "product_0001.fa 9f38764a59f3aca218ad57b61d7bb53d",
    "product_0002.fa ca21f08f92e022225b0daed2b44bd80e",
    "product_0003.fa 4fcb57704cbac93daa6157fbb9e13b8b",
    "product_0004.fa c5269d80ededb80643361ccaf3456484",
    "product_0005.fa 6656a4605c3a15b6b273af9840b3c8bb",
    "product_0006.fa a78b62a0eb07860de4808fb6b78c35c8",
    "product_0007.fa 27d47554e047fb8beb1aa8fa5f27e7c5",
    "products.tsv 6e7c1ff4409fdb471cb915b4f4a2f29b",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
    "variants.vcf 5925661763b25b0f4949370ae2bebcd2",
];
