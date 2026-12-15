use mangle::apply::{contig_len, render_contig_vec};
use mangle::io::{FastaWriter, Reference};
use mangle::limits::{OutputShape, check_output_size, estimate_output_bytes};
use mangle::plan::resolve;
use mangle::sets::{Mode, build_sets};
use mangle::spec::{parse_size, parse_spec};
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::process::Command;

fn random_ref(len: usize, seed: u64) -> Reference {
    let mut r = ChaCha8Rng::seed_from_u64(seed);
    let s: String = (0..len).map(|_| b"ACGT"[r.gen_range(0..4)] as char).collect();
    Reference::from_pairs(&[("chr1", &s), ("chr2", &s[..len / 2])])
}

// every type, with nesting inside inv, dup, cnv and ins
const SPEC: &str = "id,type,length,parent,copies,count,freq\n\
    a,inv,60,,,,\na1,snp,,a,,,\na2,ins,7,a,,,\na3,dup,5,a,,,\n\
    b,cnv,30,,4,,\nb1,snp,,b,,,\nb2,del,4,b,,,\n\
    c,ins,25,,,,\nc1,inv,10,c,,,\nc2,snp,,c,,,\n\
    d,dup,40,,,,\ne,del,20,,,,\n";

fn shape(pggb: bool) -> OutputShape {
    OutputShape { products: true, pggb, line_width: 80 }
}

#[test]
fn computed_lengths_match_rendered_sequence() {
    for seed in 0..30 {
        let refs = random_ref(3000, seed);
        let plan = resolve(&parse_spec(SPEC).unwrap(), &refs, seed, 10).unwrap();
        for mode in [Mode::Ladder, Mode::Star] {
            for s in build_sets(&plan, mode, false, &Default::default()) {
                for c in 0..2 {
                    assert_eq!(contig_len(&plan, &refs, &s.active, c), render_contig_vec(&plan, &refs, &s.active, c).len(), "seed {seed} {}", s.name);
                }
            }
        }
    }
}

#[test]
fn estimate_equals_bytes_actually_written() {
    for width in [1usize, 7, 80, 100_000] {
        let refs = random_ref(3000, 5);
        let plan = resolve(&parse_spec(SPEC).unwrap(), &refs, 5, 10).unwrap();
        let sets = build_sets(&plan, Mode::Ladder, false, &Default::default());
        let mut written = 0u64;
        for s in &sets {
            let mut buf: Vec<u8> = Vec::new();
            {
                let mut w = FastaWriter::new(vec![Box::new(&mut buf)], width, None);
                for (ci, name) in ["chr1", "chr2"].iter().enumerate() {
                    w.begin(&format!("{}#0#{}", s.name, name)).unwrap();
                    w.seq(&render_contig_vec(&plan, &refs, &s.active, ci)).unwrap();
                    w.end().unwrap();
                }
                w.flush().unwrap();
            }
            written += buf.len() as u64;
        }
        let sh = OutputShape { products: true, pggb: false, line_width: width };
        assert_eq!(estimate_output_bytes(&plan, &refs, &sets, &sh), written, "width {width}");
    }
}

#[test]
fn drop_input_and_pggb_change_the_estimate() {
    let refs = random_ref(3000, 9);
    let plan = resolve(&parse_spec(SPEC).unwrap(), &refs, 9, 10).unwrap();
    let with = build_sets(&plan, Mode::Star, false, &Default::default());
    let without = build_sets(&plan, Mode::Star, true, &Default::default());
    let (e_with, e_without) = (estimate_output_bytes(&plan, &refs, &with, &shape(false)), estimate_output_bytes(&plan, &refs, &without, &shape(false)));
    assert!(e_with > e_without, "the unchanged input is counted unless dropped");
    assert_eq!(estimate_output_bytes(&plan, &refs, &with, &shape(true)), 2 * e_with);
    let pggb_only = OutputShape { products: false, ..shape(true) };
    assert_eq!(estimate_output_bytes(&plan, &refs, &with, &pggb_only), e_with, "--pggb alone writes one copy");
}

#[test]
fn limit_is_enforced() {
    let refs = random_ref(3000, 9);
    let plan = resolve(&parse_spec(SPEC).unwrap(), &refs, 9, 10).unwrap();
    let sets = build_sets(&plan, Mode::Ladder, false, &Default::default());
    let est = estimate_output_bytes(&plan, &refs, &sets, &shape(false));
    assert_eq!(check_output_size(&plan, &refs, &sets, &shape(false), est).unwrap(), est);
    let err = check_output_size(&plan, &refs, &sets, &shape(false), est - 1).unwrap_err().to_string();
    assert!(err.contains("--max_output_size"), "{err}");
}

#[test]
fn size_suffixes_and_overflow() {
    assert_eq!(parse_size("10g").unwrap(), 10_000_000_000);
    assert_eq!(parse_size("500M").unwrap(), 500_000_000);
    assert_eq!(parse_size("2k").unwrap(), 2000);
    assert_eq!(parse_size("1_000").unwrap(), 1000);
    assert!(parse_size("99999999999999999999g").is_err());
    assert!(parse_size("20000000000g").is_err());
    assert!(parse_size("abc").is_err());
}

#[test]
fn cli_refuses_before_writing_anything() {
    let dir = std::env::temp_dir().join(format!("mangle_limits_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("in.fa");
    let spec = dir.join("spec.csv");
    std::fs::write(&fa, format!(">chr1\n{}\n", "ACGT".repeat(2500))).unwrap();
    std::fs::write(&spec, "id,type,length,parent,copies,count,freq\nv1,inv,100,,,,\nv2,del,50,,,,\n").unwrap();
    let out = dir.join("out");
    let run = |limit: &str| {
        Command::new(env!("CARGO_BIN_EXE_mangle"))
            .args(["--mode", "ladder", "-s", spec.to_str().unwrap(), "-o", out.to_str().unwrap(), "--max_output_size", limit, fa.to_str().unwrap()])
            .output()
            .unwrap()
    };
    let bad = run("10k"); // 3 sequences of ~10 kb
    assert!(!bad.status.success());
    assert!(String::from_utf8_lossy(&bad.stderr).contains("max_output_size"));
    assert!(!out.exists(), "nothing may be written when refused");
    assert!(run("1m").status.success());
    assert!(out.join("product_0000.fa").exists());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn oversized_variants_are_rejected_regardless_of_seed() {
    // growth = len for ins/dup, len x (copies-1) for cnv; limit 1 GB, cnv copies <= 500
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,cnv,100m,,11,,\n").is_ok()); // exactly 1 GB
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,cnv,100m,,12,,\n").is_err());
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,cnv,10,,501,,\n").is_err());
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,ins,2g,,,,\n").is_err());
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,dup,2g,,,,\n").is_err());
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,ins,1k-2g,,,,\n").is_err(), "the top of a range counts, so the seed can't matter");
    assert!(parse_spec("id,type,length,parent,copies,count,freq\na,inv,5g,,,,\n").is_ok(), "types that don't grow are not limited here");
}

#[test]
fn overlong_line_is_refused_not_read() {
    let dir = std::env::temp_dir().join(format!("mangle_line_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ok = dir.join("ok.fa");
    let bad = dir.join("bad.fa");
    std::fs::write(&ok, ">c\nACGTACGT\nACGT\n").unwrap();
    std::fs::write(&bad, format!(">c\n{}\n", "A".repeat(100))).unwrap();
    assert!(mangle::io::read_fasta_with_limits(&ok, 10, 5).is_ok());
    let err = mangle::io::read_fasta_with_limits(&bad, 10, 5).unwrap_err().to_string();
    assert!(err.contains("longer than"), "{err}");
    let nohdr = dir.join("nohdr.fa");
    std::fs::write(&nohdr, "ACGT\n>c\nACGT\n").unwrap();
    let err = mangle::io::read_fasta(&nohdr).unwrap_err().to_string();
    assert!(err.contains("not a valid FASTA header") && err.contains("line 1"), "{err}");
    let empty = dir.join("empty.fa");
    std::fs::write(&empty, ">a\n>b\nACGT\n").unwrap();
    let err = mangle::io::read_fasta(&empty).unwrap_err().to_string();
    assert!(err.contains("'a' is empty"), "{err}");
    let many = dir.join("many.fa");
    std::fs::write(&many, ">a\nA\n>b\nA\n>c\nA\n").unwrap();
    assert!(mangle::io::read_fasta_with_limits(&many, 100, 2).is_err());
    assert!(mangle::io::read_fasta_with_limits(&many, 100, 3).is_ok());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn absurdly_long_variant_is_an_error_not_a_panic() {
    let refs = random_ref(1000, 1);
    for t in ["del", "ins", "inv"] {
        let spec = parse_spec(&format!("id,type,length,parent,copies,count,freq\na,{t},18446744073709551615,,,,\n")).ok();
        // ins is refused earlier by the size limit; del/inv reach placement
        if let Some(s) = spec {
            assert!(resolve(&s, &refs, 1, 10).is_err(), "{t}");
        }
    }
}

#[test]
fn product_numbers_are_padded_to_fit_the_run() {
    let refs = random_ref(200_000, 3);
    let names = |n: usize, drop: bool| {
        let spec: String = std::iter::once("id,type,length,parent,copies,count,freq\n".to_string()).chain((1..=n).map(|i| format!("v{i},snp,,,,,\n"))).collect();
        let plan = resolve(&parse_spec(&spec).unwrap(), &refs, 1, 0).unwrap();
        build_sets(&plan, Mode::Ladder, drop, &Default::default()).into_iter().map(|s| s.name).collect::<Vec<_>>()
    };
    let small = names(3, false);
    assert_eq!(small, ["product_0000", "product_0001", "product_0002", "product_0003"]);
    assert_eq!(names(9998, false).last().unwrap(), "product_9998"); // 9999 products including product_0000: 4 digits
    let edge = names(9999, false); // 10000 products including product_0000: 5 digits
    assert_eq!((edge[0].as_str(), edge[9999].as_str()), ("product_00000", "product_09999"));
    assert_eq!(names(9999, true)[0], "product_00001"); // same names with --drop_input, minus product_00000
    assert_eq!(names(3, true)[0], "product_0001");
}

#[test]
fn protein_fasta_is_refused_by_the_alphabet_sample() {
    let dir = std::env::temp_dir().join(format!("mangle_alphabet_test_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let write = |name: &str, text: String| {
        let p = dir.join(name);
        std::fs::write(&p, text).unwrap();
        mangle::io::read_fasta(&p)
    };
    let err = write("prot.fa", ">p\nMKVLAAGIVGLLLAQPEFHTWYRSMKVLAAGIVGLLLA\n".into()).unwrap_err().to_string();
    assert!(err.contains("record 'p'") && err.contains("not nucleotide codes"), "{err}");
    // a protein record after good DNA records is still named
    let mixed = ">d1\nACGTACGTAC\n>d2\nACGTACGTAC\n>bad2\nMKVLAAGIVG\n".to_string();
    assert!(write("mixed.fa", mixed).unwrap_err().to_string().contains("record 'bad2'"));
    // DNA in any case, IUPAC codes, U, and long N runs are all fine
    assert!(write("dna.fa", ">d\nacgtACGTNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNNRYKMSWBDHVu\n".into()).is_ok());
    // only the first 100 bases of the first 5 records are sampled: junk later in a record or in record 6 is not looked at
    let late = format!(">a\n{}{}\n", "A".repeat(100), "M".repeat(500));
    assert!(write("late.fa", late).is_ok());
    let rec6 = (1..=6).map(|i| format!(">r{i}\n{}\n", if i == 6 { "MKVLAAGIVG" } else { "ACGTACGTAC" })).collect::<String>();
    assert!(write("rec6.fa", rec6).is_ok());
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn non_empty_outdir_is_refused_unless_allowed() {
    let dir = std::env::temp_dir().join(format!("mangle_outdir_test_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("in.fa");
    std::fs::write(&fa, format!(">c\n{}\n", "ACGT".repeat(500))).unwrap();
    let spec = dir.join("s.csv");
    std::fs::write(&spec, "id,type,length,parent,copies,count,freq\nv1,inv,100,,,,\n").unwrap();
    let out = dir.join("out");
    let run = |extra: &[&str]| {
        Command::new(env!("CARGO_BIN_EXE_mangle"))
            .args(["--mode", "ladder", "-s", spec.to_str().unwrap(), "-o", out.to_str().unwrap(), fa.to_str().unwrap()])
            .args(extra)
            .output()
            .unwrap()
    };
    assert!(run(&[]).status.success(), "a missing outdir is fine");
    let again = run(&[]);
    assert!(!again.status.success());
    assert!(String::from_utf8_lossy(&again.stderr).contains("already has files"));
    assert!(run(&["--allow_overwrite"]).status.success());
    assert!(run(&["--allow-overwrite"]).status.success(), "hyphen spelling works too");
    std::fs::remove_dir_all(&out).unwrap();
    std::fs::create_dir(&out).unwrap();
    assert!(run(&[]).status.success(), "an existing empty outdir is fine");
    std::fs::remove_dir_all(&dir).unwrap();
}

// ---- caps added for mix / products / input ----

fn cli(dir: &std::path::Path, spec: &str, extra: &[&str]) -> (bool, String) {
    let _ = std::fs::remove_dir_all(dir);
    std::fs::create_dir_all(dir).unwrap();
    let (fa, sp) = (dir.join("in.fa"), dir.join("s.csv"));
    let mut r = ChaCha8Rng::seed_from_u64(3);
    let seq: String = (0..300_000).map(|_| b"ACGT"[r.gen_range(0..4)] as char).collect();
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    std::fs::write(&sp, format!("id,type,length,parent,copies,count,freq\n{spec}")).unwrap();
    let o = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(extra)
        .args(["-s", sp.to_str().unwrap(), "-o", dir.join("out").to_str().unwrap(), fa.to_str().unwrap()])
        .output()
        .unwrap();
    (o.status.success(), String::from_utf8_lossy(&o.stderr).into_owned())
}

#[test]
fn products_are_capped() {
    let dir = std::env::temp_dir().join(format!("mangle_cap_products_{}", std::process::id()));
    let (ok, err) = cli(&dir, "s,snp,,,,10,\n", &["--products", "101"]);
    assert!(!ok && err.contains("--products must be between 1 and 100"), "{err}");
    assert!(!dir.join("out").exists());
    assert!(cli(&dir, "s,snp,,,,10,\n", &["--products", "100"]).0);
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn variants_times_products_is_capped_in_mix_only_and_before_anything_is_written() {
    let dir = std::env::temp_dir().join(format!("mangle_cap_cells_{}", std::process::id()));
    // 2600 x 100 = 260,000 > 250,000
    let (ok, err) = cli(&dir, "s,snp,,,,2600,\n", &["--products", "100"]);
    assert!(!ok && err.contains("variants x 100 products"), "{err}");
    assert!(!dir.join("out").exists(), "nothing may be written when refused");
    // 2500 x 100 = exactly the limit
    assert!(cli(&dir, "s,snp,,,,2500,\n", &["--products", "100"]).0);
    // ladder has no such product count, so the cap does not apply
    let (ok, err) = cli(&dir, "s,snp,,,,300,\n", &["--mode", "ladder"]);
    assert!(ok && !err.contains("products is over"), "{err}");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn spec_row_cap_is_10000() {
    let row = |n: usize| format!("id,type,length,parent,copies,count,freq\na,snp,,,,{n},\n");
    assert!(parse_spec(&row(10_000)).is_ok());
    assert!(parse_spec(&row(10_001)).is_err());
}

#[test]
fn input_caps_apply_by_default() {
    let dir = std::env::temp_dir().join(format!("mangle_cap_input_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let many = dir.join("many.fa");
    std::fs::write(&many, (0..1001).map(|i| format!(">c{i}\nACGT\n")).collect::<String>()).unwrap();
    assert!(mangle::io::read_fasta(&many).unwrap_err().to_string().contains("more than 1000 sequences"));
    std::fs::write(&many, (0..1000).map(|i| format!(">c{i}\nACGT\n")).collect::<String>()).unwrap();
    assert!(mangle::io::read_fasta(&many).is_ok());
    let long = dir.join("long.fa");
    std::fs::write(&long, format!(">c\n{}\n", "A".repeat(20_000_001))).unwrap();
    assert!(mangle::io::read_fasta(&long).unwrap_err().to_string().contains("longer than 20000000 bytes"));
    std::fs::write(&long, format!(">c\n{}\n", "A".repeat(19_999_999))).unwrap();
    assert!(mangle::io::read_fasta(&long).is_ok(), "the newline counts towards the line length");
    std::fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn few_placement_tries_still_place_a_moderately_dense_catalogue() {
    // about 40% of the reference covered by 1 kb inversions plus their min_gap (measured: 100 tries started to fail near 60%)
    let refs = random_ref(100_000, 9);
    let spec = parse_spec("id,type,length,parent,copies,count,freq\nv,inv,1k,,,60,\ns,snp,,,,200,\n").unwrap();
    for seed in 0..20 {
        if let Err(e) = resolve(&spec, &refs, seed, 10) {
            panic!("seed {seed}: {e:#}")
        }
    }
}

#[test]
fn an_overcrowded_reference_is_refused_with_a_clear_message() {
    let refs = random_ref(10_000, 1);
    // fits the quick footprint check (needs ~13.2 kb of 15 kb) but is too crowded to place in 1000 tries
    let spec = parse_spec("id,type,length,parent,copies,count,freq\ns,inv,100,,,120,\n").unwrap();
    let err = resolve(&spec, &refs, 1, 10).map(|_| ()).unwrap_err().to_string();
    assert!(err.contains("after 1000 random positions") && err.contains("already placed") && err.contains("list the largest variants first"), "{err}");
}
