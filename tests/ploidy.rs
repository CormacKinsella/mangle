//! `--ploidy` and PanSN input: how ploidy is settled and how haplotypes are labelled in the output.
use std::path::Path;
use std::process::{Command, Output};

fn ex(name: &str) -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures").join(name)
}

fn run(input: &Path, extra: &[&str], out: &Path) -> Output {
    let _ = std::fs::remove_dir_all(out);
    Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--mode", "ladder"])
        .args(extra)
        .arg("-o")
        .arg(out)
        .arg("-s")
        .arg(ex("variant_spec.csv"))
        .arg(input)
        .output()
        .unwrap()
}

fn tmp(name: &str) -> std::path::PathBuf {
    std::env::temp_dir().join(format!("mangle_ploidy_{name}_{}", std::process::id()))
}

fn headers(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path).unwrap().lines().filter_map(|l| l.strip_prefix('>').map(String::from)).collect()
}

fn stderr(r: &Output) -> String {
    String::from_utf8_lossy(&r.stderr).into_owned()
}

#[test]
fn pansn_input_sets_ploidy_without_a_flag() {
    let out = tmp("infer");
    let r = run(&ex("panSN_input.fasta"), &[], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    assert_eq!(headers(&out.join("product_0001_h1.fa")), ["product_0001#1#chr1"]);
    assert_eq!(headers(&out.join("product_0001_h2.fa")), ["product_0001#2#chr1"]);
    assert!(!out.join("product_0001.fa").exists());
    assert!(std::fs::read_to_string(out.join("mangle.log")).unwrap().contains("ploidy: 2"));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn pansn_input_and_matching_ploidy_agree() {
    let out = tmp("agree");
    let r = run(&ex("panSN_input.fasta"), &["--ploidy", "2"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    // haplotype 1 of the reference is the haploid sample product_0000_ref; the rest keep the product name
    assert_eq!(headers(&out.join("product_0000_h1.fa")), ["product_0000_ref#0#chr1"]);
    assert_eq!(headers(&out.join("product_0000_h2.fa")), ["product_0000#2#chr1"]);
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn pansn_input_and_different_ploidy_is_an_error_and_writes_nothing() {
    let out = tmp("disagree");
    for p in ["1", "3"] {
        let r = run(&ex("panSN_input.fasta"), &["--ploidy", p], &out);
        assert!(!r.status.success());
        assert!(stderr(&r).contains("disagrees with the input"), "{}", stderr(&r));
        assert!(!out.exists(), "a refused run must not write anything");
    }
}

#[test]
fn plain_input_with_ploidy_is_cloned_into_haplotypes() {
    let out = tmp("plain");
    let r = run(&ex("input.fasta"), &["--ploidy", "3"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    for h in 1..=3 {
        assert_eq!(headers(&out.join(format!("product_0002_h{h}.fa"))), [format!("product_0002#{h}#NC_076886.1")]);
    }
    // every variant is on exactly one haplotype (heterozygous): each BED row names one haplotype record
    let bed = std::fs::read_to_string(out.join("variants.bed")).unwrap();
    assert!(bed.lines().all(|l| l.split('\t').next().unwrap().contains("_hap")));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn without_ploidy_plain_input_is_haplotype_zero() {
    let out = tmp("haploid");
    let r = run(&ex("input.fasta"), &[], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    assert_eq!(headers(&out.join("product_0001.fa")), ["product_0001#0#NC_076886.1"]);
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn cactus_seqfile_has_one_line_per_haplotype_file() {
    let out = tmp("cactus");
    let r = run(&ex("input.fasta"), &["--ploidy", "2", "--cactus"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    let sf = std::fs::read_to_string(out.join("cactus_seqfile.txt")).unwrap();
    let first: Vec<&str> = sf.lines().next().unwrap().split('\t').collect();
    assert_eq!(first[0], "product_0000_ref");
    assert!(first[1].ends_with("product_0000_h1.fa"));
    assert!(sf.contains("product_0000#2\t") && sf.contains("product_0001#1\t") && sf.contains("product_0001#2\t"));
    assert!(std::fs::read_to_string(out.join("mangle.log")).unwrap().contains("--reference product_0000_ref "));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn bad_pansn_input_is_refused() {
    let dir = tmp("badinput");
    std::fs::create_dir_all(&dir).unwrap();
    let cases = [
        ("two_samples.fa", ">A#1#c\nACGTACGTAC\n>B#1#c\nACGTACGTAC\n", "more than one sample"),
        ("mixed.fa", ">A#1#c\nACGTACGTAC\n>plain\nACGTACGTAC\n", "mixes PanSN"),
        ("dup.fa", ">A#1#c\nACGTACGTAC\n>A#1#c\nACGTACGTAC\n", "more than once"),
        ("nonnumeric.fa", ">A#x#c\nACGTACGTAC\n", "whole number"),
    ];
    for (file, text, msg) in cases {
        let p = dir.join(file);
        std::fs::write(&p, text).unwrap();
        let out = dir.join("out");
        let r = run(&p, &[], &out);
        assert!(!r.status.success(), "{file} should fail");
        assert!(stderr(&r).contains(msg), "{file}: {}", stderr(&r));
    }
    std::fs::remove_dir_all(&dir).unwrap();
}

fn run_spec(input: &Path, spec: &str, extra: &[&str], out: &Path) -> Output {
    let _ = std::fs::remove_dir_all(out);
    let sp = std::env::temp_dir().join(format!("mangle_ploidy_spec_{}_{}.tsv", std::process::id(), out.file_name().unwrap().to_string_lossy()));
    std::fs::write(&sp, spec).unwrap();
    let r = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(["--mode", "ladder"])
        .args(extra)
        .arg("-o")
        .arg(out)
        .arg("-s")
        .arg(&sp)
        .arg(input)
        .output()
        .unwrap();
    std::fs::remove_file(&sp).unwrap();
    r
}

fn fasta_files(dir: &Path) -> Vec<std::path::PathBuf> {
    let mut v: Vec<_> = std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().path()).filter(|p| p.extension().is_some_and(|e| e == "fa")).collect();
    v.sort();
    v
}

#[test]
fn estimate_matches_bytes_written_with_ploidy() {
    for extra in [&["--ploidy", "3"][..], &["--ploidy", "3", "--pggb", "--cactus"][..]] {
        let out = tmp("estimate");
        let r = run(&ex("input.fasta"), extra, &out);
        assert!(r.status.success(), "{}", stderr(&r));
        let written: u64 = fasta_files(&out).iter().map(|p| std::fs::metadata(p).unwrap().len()).sum();
        let log = std::fs::read_to_string(out.join("mangle.log")).unwrap();
        let est: u64 = log.lines().find_map(|l| l.strip_prefix("estimated_output_bytes: ")).unwrap().parse().unwrap();
        assert_eq!(est, written, "{extra:?}");
        std::fs::remove_dir_all(&out).unwrap();
    }
}

#[test]
fn unmodified_product_haplotype_files_equal_the_pansn_input() {
    let out = tmp("identity");
    let r = run(&ex("panSN_input.fasta"), &[], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    let seqs = |p: &Path| -> Vec<String> {
        std::fs::read_to_string(p).unwrap().split('>').skip(1).map(|r| r.lines().skip(1).collect::<String>()).collect()
    };
    let input = seqs(&ex("panSN_input.fasta"));
    assert_eq!(input.len(), 2);
    assert_eq!(seqs(&out.join("product_0000_h1.fa")), [input[0].clone()]);
    assert_eq!(seqs(&out.join("product_0000_h2.fa")), [input[1].clone()]);
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn a_single_variant_changes_exactly_one_haplotype_file() {
    // heterozygous: with one variant, one haplotype file differs from the unmodified product and the others are identical
    for seed in ["1", "2", "3", "4", "5"] {
        let out = tmp("het");
        let r = run_spec(&ex("input.fasta"), "id,type,length,parent,copies,count,freq\nv1,del,40,,,,\n", &["--ploidy", "3", "--seed", seed], &out);
        assert!(r.status.success(), "{}", stderr(&r));
        let differs = (1..=3)
            .filter(|h| {
                let rec = |p: &str| std::fs::read_to_string(out.join(format!("product_{p}_h{h}.fa"))).unwrap().split_once('\n').unwrap().1.to_string();
                rec("0000") != rec("0001")
            })
            .count();
        assert_eq!(differs, 1, "seed {seed}");
        std::fs::remove_dir_all(&out).unwrap();
    }
}

#[test]
fn nested_variants_stay_on_their_parents_haplotype() {
    let spec = "id,type,length,parent,copies,count,freq\na,inv,200,,,,\na1,snp,,a,,,\nb,inv,200,,,,\nb1,snp,,b,,,\nb2,del,10,b,,,\n";
    for seed in ["1", "2", "3", "4", "5", "6"] {
        let out = tmp("nest");
        let r = run_spec(&ex("input.fasta"), spec, &["--ploidy", "4", "--seed", seed], &out);
        assert!(r.status.success(), "{}", stderr(&r));
        let bed = std::fs::read_to_string(out.join("variants.bed")).unwrap();
        let contig = |id: &str| bed.lines().map(|l| l.split('\t').collect::<Vec<_>>()).find(|f| f[3] == id).unwrap()[0].to_string();
        assert_eq!(contig("a"), contig("a1"), "seed {seed}");
        assert_eq!(contig("b"), contig("b1"), "seed {seed}");
        assert_eq!(contig("b"), contig("b2"), "seed {seed}");
        std::fs::remove_dir_all(&out).unwrap();
    }
}

#[test]
fn pggb_holds_every_haplotype_of_every_product() {
    let out = tmp("pggb");
    let r = run(&ex("panSN_input.fasta"), &["--pggb"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    assert!(fasta_files(&out).iter().all(|p| p.file_name().unwrap() == "pggb.fa"), "pggb alone writes no per-product FASTAs");
    let h = headers(&out.join("pggb.fa"));
    // variant_spec.csv -> product_0000 plus its products, each with both haplotypes
    assert!(h.len() >= 4 && h.len().is_multiple_of(2));
    assert!(h.contains(&"product_0000_ref#0#chr1".to_string()) && h.contains(&"product_0000#2#chr1".to_string()));
    assert!(!h.contains(&"product_0000#1#chr1".to_string()));
    // product_0000_ref counts with product_0000, and `-V` names it
    let products = h.iter().map(|x| x.split('#').next().unwrap().trim_end_matches("_ref")).collect::<std::collections::BTreeSet<_>>().len();
    assert_eq!(h.len(), products * 2);
    assert!(std::fs::read_to_string(out.join("mangle.log")).unwrap().contains("-V product_0000_ref"));
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn zip_with_ploidy_compresses_each_haplotype_file() {
    let out = tmp("zip");
    let r = run(&ex("input.fasta"), &["--ploidy", "2", "--zip"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    for h in [1, 2] {
        let bytes = std::fs::read(out.join(format!("product_0001_h{h}.fa.gz"))).unwrap();
        assert_eq!(&bytes[..2], [0x1f, 0x8b]);
    }
    assert!(!out.join("product_0001.fa.gz").exists());
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn haplotype_file_names_are_padded_but_headers_are_not() {
    let out = tmp("pad");
    let r = run(&ex("input.fasta"), &["--ploidy", "12"], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    let names: Vec<String> = fasta_files(&out).iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect();
    assert_eq!(names.iter().filter(|n| n.starts_with("product_0001_")).count(), 12);
    assert!(names.contains(&"product_0001_h01.fa".to_string()) && names.contains(&"product_0001_h12.fa".to_string()));
    assert_eq!(headers(&out.join("product_0001_h10.fa")), ["product_0001#10#NC_076886.1"]);
    std::fs::remove_dir_all(&out).unwrap();
    // below ten haplotypes there is no padding
    let r = run(&ex("input.fasta"), &["--ploidy", "9"], &out);
    assert!(r.status.success());
    assert!(out.join("product_0001_h9.fa").exists());
    std::fs::remove_dir_all(&out).unwrap();
}

#[test]
fn ploidy_above_twelve_is_refused() {
    let out = tmp("toomany");
    let r = run(&ex("input.fasta"), &["--ploidy", "13"], &out);
    assert!(!r.status.success());
    assert!(!out.exists());
    let dir = tmp("toomany_pansn");
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("p.fa");
    let text: String = (1..=13).map(|h| format!(">S#{h}#c\nACGTACGTACGTACGTACGT\n")).collect();
    std::fs::write(&fa, text).unwrap();
    let r = run(&fa, &[], &dir.join("out"));
    assert!(!r.status.success());
    assert!(stderr(&r).contains("at most 12"), "{}", stderr(&r));
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn two_contig_pansn_input_gives_both_contigs_in_each_haplotype_file() {
    let out = tmp("twochr");
    let r = run(&ex("panSN_input_2chr.fasta"), &[], &out);
    assert!(r.status.success(), "{}", stderr(&r));
    assert!(std::fs::read_to_string(out.join("mangle.log")).unwrap().contains("ploidy: 2"));
    for (h, name) in [(1, "product_0001_h1.fa"), (2, "product_0001_h2.fa")] {
        assert_eq!(headers(&out.join(name)), [format!("product_0001#{h}#chr1"), format!("product_0001#{h}#chr2")]);
    }
    std::fs::remove_dir_all(&out).unwrap();
}
