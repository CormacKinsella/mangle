//! Counts, and `mix` mode: variants shared among products by frequency.
use mangle::io::Reference;
use mangle::plan::{Plan, resolve};
use mangle::sets::{MixParams, Mode, build_sets};
use mangle::spec::{Freq, parse_spec};
use std::process::Command;

const HEAD: &str = "id,type,length,parent,copies,count,freq\n";

fn refs() -> Reference {
    let seq: String = (0..20_000usize).map(|i| b"ACGT"[(i * i / 7 + i) % 4] as char).collect();
    Reference::from_pairs(&[("chr1", &seq)])
}

fn plan(rows: &str, seed: u64) -> Plan {
    resolve(&parse_spec(&format!("{HEAD}{rows}")).unwrap(), &refs(), seed, 10).unwrap()
}

fn mix(plan: &Plan, products: usize, seed: u64) -> Vec<Vec<bool>> {
    let p = MixParams { products, freq: Freq::Unset, seed };
    // product_0000 (unmodified) comes first and is dropped here
    build_sets(plan, Mode::Mix, true, &p).into_iter().map(|s| s.active).collect()
}

#[test]
fn counts_expand_and_children_go_on_distinct_parents() {
    for seed in 1..20 {
        let plan = plan("p,inv,200,,,4,\nc,snp,,p,,2,\ns,snp,,,,3,\nd,del,10,p,,,\n", seed);
        let ids: Vec<&str> = plan.nodes.iter().map(|n| n.id.as_str()).collect();
        assert_eq!(ids, ["p_1", "p_2", "p_3", "p_4", "c_1", "c_2", "s_1", "s_2", "s_3", "d"]);
        let parent = |id: &str| plan.nodes.iter().find(|n| n.id == id).unwrap().parent.map(|p| plan.nodes[p].id.clone());
        let (c1, c2) = (parent("c_1").unwrap(), parent("c_2").unwrap());
        assert!(c1.starts_with("p_") && c2.starts_with("p_") && c1 != c2, "seed {seed}: {c1} {c2}");
        assert!(parent("d").unwrap().starts_with("p_"), "a lone child still lands on one parent copy");
    }
}

#[test]
fn a_count_of_one_keeps_the_plain_id_and_draws_nothing_extra() {
    let a = plan("a,inv,100,,,,\nb,snp,,a,,,\n", 3);
    assert_eq!(a.nodes.iter().map(|n| n.id.as_str()).collect::<Vec<_>>(), ["a", "b"]);
}

#[test]
fn id_clash_after_expansion_is_an_error() {
    let specs = parse_spec(&format!("{HEAD}a,inv,100,,,2,\na_1,inv,100,,,,\n")).unwrap();
    assert!(resolve(&specs, &refs(), 1, 10).is_err());
}

#[test]
fn mix_invariants_hold_for_many_seeds() {
    for seed in 0..40 {
        let plan = plan("p,inv,300,,,3,\nc,snp,,p,,3,\ns,snp,,,,6,\nd,del,20,,,2,\ne,ins,15,,,,0.9\n", seed);
        let sets = mix(&plan, 7, seed);
        assert_eq!(sets.len(), 7);
        for s in &sets {
            for (i, n) in plan.nodes.iter().enumerate() {
                if let (true, Some(p)) = (s[i], n.parent) {
                    assert!(s[p], "seed {seed}: {} without its parent", n.id);
                }
            }
        }
        for (i, n) in plan.nodes.iter().enumerate() {
            assert!(sets.iter().any(|s| s[i]), "seed {seed}: {} is in no product", n.id);
        }
    }
}

#[test]
fn mix_is_reproducible_and_seed_dependent() {
    let p = plan("s,snp,,,,30,\n", 1);
    assert_eq!(mix(&p, 10, 5), mix(&p, 10, 5));
    assert_ne!(mix(&p, 10, 5), mix(&p, 10, 6));
    // the products do not change the plan: positions are the same whatever the mix settings
    assert_eq!(plan("s,snp,,,,30,\n", 1).nodes.iter().map(|n| n.off).collect::<Vec<_>>(), p.nodes.iter().map(|n| n.off).collect::<Vec<_>>());
}

#[test]
fn freq_sets_how_many_products_carry_a_variant() {
    let p = plan("all,snp,,,,,1\nhalf,snp,,,,,0.5\nrare,snp,,,,,0.01\n", 2);
    let sets = mix(&p, 10, 2);
    let carriers = |i: usize| sets.iter().filter(|s| s[i]).count();
    assert_eq!(carriers(0), 10);
    assert_eq!(carriers(1), 5);
    assert_eq!(carriers(2), 1, "at least one product carries every variant");
}

#[test]
fn mix_adds_the_unmodified_product_unless_dropped() {
    let p = plan("s,snp,,,,5,\n", 4);
    let params = MixParams { products: 6, ..Default::default() };
    let with = build_sets(&p, Mode::Mix, false, &params);
    assert_eq!(with.len(), 7);
    assert!(!with[0].active.iter().any(|&x| x));
    assert_eq!(with[0].name, "product_0000");
}

// ---- command line ----

fn run(spec: &str, extra: &[&str], tag: &str) -> (bool, String, std::path::PathBuf) {
    let dir = std::env::temp_dir().join(format!("mangle_mix_{tag}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    let (sp, fa) = (dir.join("s.csv"), dir.join("in.fa"));
    std::fs::write(&sp, format!("{HEAD}{spec}")).unwrap();
    let seq: String = (0..5000usize).map(|i| b"ACGT"[(i * i / 7 + i) % 4] as char).collect();
    std::fs::write(&fa, format!(">chr1\n{seq}\n")).unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_mangle"))
        .args(extra)
        .args(["-s", sp.to_str().unwrap(), "-o", dir.join("out").to_str().unwrap(), fa.to_str().unwrap()])
        .output()
        .unwrap();
    (out.status.success(), String::from_utf8_lossy(&out.stderr).into_owned(), dir.join("out"))
}

#[test]
fn mix_is_the_default_and_products_sets_the_number() {
    let (ok, err, out) = run("s,snp,,,,20,\n", &["--products", "4"], "n");
    assert!(ok, "{err}");
    let n = std::fs::read_dir(&out).unwrap().filter(|e| e.as_ref().unwrap().file_name().to_string_lossy().ends_with(".fa")).count();
    assert_eq!(n, 5, "4 products plus the unmodified input");
    let (ok, err, out) = run("s,snp,,,,20,\n", &[], "d");
    assert!(ok, "{err}");
    let products = std::fs::read_to_string(out.join("products.tsv")).unwrap();
    assert_eq!(products.lines().count(), 12, "header + 10 default products + the unmodified input");
}

#[test]
fn mix_only_options_are_refused_elsewhere() {
    for (spec, extra) in [("s,snp,,,,,\n", vec!["--mode", "ladder", "--products", "3"]), ("s,snp,,,,,\n", vec!["--mode", "star", "--freq", "0.5"]), ("s,snp,,,,,0.5\n", vec!["--mode", "ladder"])] {
        let (ok, err, _) = run(spec, &extra, "x");
        assert!(!ok && err.contains("mix"), "{extra:?}: {err}");
    }
    let (ok, err, _) = run("s,snp,,,,,\n", &["--products", "0"], "z");
    assert!(!ok && err.contains("--products must be"), "{err}");
}

#[test]
fn realized_freq_matches_the_request_even_when_products_end_up_empty() {
    // one variant at 10% of 10 products: exactly one carrier, the other nine stay unmodified (no filling)
    let p = plan("s,snp,,,,,0.1\n", 1);
    let sets = mix(&p, 10, 1);
    assert_eq!(sets.iter().filter(|s| s[0]).count(), 1);
    // many variants at assorted freqs: every variant is carried by round(freq x products), at least 1
    let p = plan("a,snp,,,,10,0.2\nb,snp,,,,10,0.5\nc,snp,,,,10,0.9\nd,snp,,,,10,0.04\n", 3);
    let sets = mix(&p, 20, 3);
    for (i, n) in p.nodes.iter().enumerate() {
        let want = match n.id.chars().next().unwrap() { 'a' => 4, 'b' => 10, 'c' => 18, _ => 1 };
        assert_eq!(sets.iter().filter(|s| s[i]).count(), want, "{}", n.id);
    }
    // --freq fills blank cells the same way
    let p = plan("s,snp,,,,40,\n", 5);
    let params = MixParams { products: 20, freq: Freq::Fixed(0.25), seed: 5 };
    let sets: Vec<_> = build_sets(&p, Mode::Mix, true, &params).into_iter().map(|s| s.active).collect();
    for i in 0..p.nodes.len() {
        assert_eq!(sets.iter().filter(|s| s[i]).count(), 5);
    }
}

#[test]
fn log_reports_products_without_variants() {
    let (ok, err, out) = run("s,snp,,,,,0.1\n", &["--products", "10"], "emp");
    assert!(ok, "{err}");
    let log = std::fs::read_to_string(out.join("mangle.log")).unwrap();
    assert!(log.contains("products_without_variants: 9 of 10"), "{log}");
    let (_, _, out) = run("s,snp,,,,,1\n", &["--products", "10"], "emp2");
    assert!(std::fs::read_to_string(out.join("mangle.log")).unwrap().contains("products_without_variants: 0 of 10"));
}

#[test]
fn products_without_variants_still_get_their_own_name_and_file() {
    let (ok, err, out) = run("s,snp,,,,,0.1\n", &["--products", "10"], "names");
    assert!(ok, "{err}");
    let tsv = std::fs::read_to_string(out.join("products.tsv")).unwrap();
    let names: Vec<&str> = tsv.lines().skip(1).map(|l| l.split('\t').next().unwrap()).collect();
    let want: Vec<String> = (0..=10).map(|i| format!("product_{i:04}")).collect();
    assert_eq!(names, want, "one unique name per product, in order");
    for n in &want {
        assert!(out.join(format!("{n}.fa")).exists(), "{n}.fa missing");
    }
}
