//! Byte-level check of every file mangle writes for `examples/`, in both modes with `--vcf --combined`.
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

fn run_mode(mode: &str) -> Vec<String> {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let out = std::env::temp_dir().join(format!("mangle_examples_golden_{}_{mode}", std::process::id()));
    let _ = std::fs::remove_dir_all(&out);
    let run = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--seed", "42", "--vcf", "--combined", "--mode", mode, "-o"])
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

fn check(what: &str, got: Vec<String>, want: &[&str]) {
    assert_eq!(got, want, "{what} changed; actual listing:\n{:#?}", got);
}

#[test]
fn example_inputs_unchanged() {
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("examples");
    let got: Vec<String> =
        ["input.fasta", "variant_spec.tsv"].iter().map(|n| format!("{n} {}", md5_hex(&ex.join(n)))).collect();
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
    "variant_spec.tsv b05ee08118b4d9107465d793c362edb8",
];
const CUMULATIVE: &[&str] = &[
    "combined.fa 7fb8b9400c09c13a15819542ff746970",
    "product_0000.fa 80cf91a7894309df6e1f790ede1d2afe",
    "product_0001.fa 84c7f3e2ba66be8adccdfb6020677d8d",
    "product_0001.vcf 88fe799b4b8d10af0cbf8d7042e88c32",
    "product_0002.fa 1637d3a82189042510b88a15ec0d4d35",
    "product_0002.vcf afa8eb60948a0d292178829f76d16d94",
    "product_0003.fa 161853288caac15a9544dd0c310f7646",
    "product_0003.vcf 4d7b4cc1f3aa7ebaf60bd700c3e347d4",
    "product_0004.fa 2c893447b5ff5c80f36d14d8c8404c3d",
    "product_0004.vcf 78589304b1fa8d4c18ff9b9bb5b03963",
    "product_0005.fa 0d93dc4687db0f80fb0d82dc16294f61",
    "product_0005.vcf 5a97da178d980fcd088ec3069cb6d2d3",
    "product_0006.fa 9339c6e054116c2fd755e541aa0f8320",
    "product_0006.vcf 9c029cdf9cab63504d94edb17367ee76",
    "product_0007.fa 7e0257e21bfc8fbd97df94c6844bed39",
    "product_0007.vcf cf7870cc5bc6e18c8c0fe6eb4046c497",
    "products.tsv 8a43eec7f57c60e73a5dd61eb36730ff",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
];
const SINGLE: &[&str] = &[
    "combined.fa ec41b0e7ee0bc43ef47b7087b7276b16",
    "product_0000.fa 80cf91a7894309df6e1f790ede1d2afe",
    "product_0001.fa 84c7f3e2ba66be8adccdfb6020677d8d",
    "product_0001.vcf 88fe799b4b8d10af0cbf8d7042e88c32",
    "product_0002.fa 1637d3a82189042510b88a15ec0d4d35",
    "product_0002.vcf afa8eb60948a0d292178829f76d16d94",
    "product_0003.fa 3bcbac283b06af0e9a2e44ea2638c733",
    "product_0003.vcf 619ca036392b58631449261ddf8adf85",
    "product_0004.fa 55dca6fbd0c495f47a2cbecc28bc6014",
    "product_0004.vcf d631bf10e646855c21c05fbc3779b7c1",
    "product_0005.fa e55b446d149f4e0941441184703d70ec",
    "product_0005.vcf 3646acff731327b525d825eec18fa665",
    "product_0006.fa 41c89901ff207683cd38970a0bf3fe2c",
    "product_0006.vcf fac7a3b0466145448d6e7b87ab443b72",
    "product_0007.fa e2de2a7ffb96fd487452a22c71d0c201",
    "product_0007.vcf 3034520ad02cce8f46449c9fbd2e30f7",
    "products.tsv 6e7c1ff4409fdb471cb915b4f4a2f29b",
    "resolved_catalogue.tsv 8af5d5f3471488b45543ebb5ca42c917",
    "variants.bed a31287fab0ac5774127750c475048fbe",
];
