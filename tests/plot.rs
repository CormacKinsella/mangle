//! Dotplots: block geometry of known variants, strand colours, multi-contig labelling, N handling, determinism.
use mangle::apply::render_contig_vec;
use mangle::io::Reference;
use mangle::plan::resolve;
use mangle::plot::{Contig, Options, Plot, compute};
use mangle::spec::parse_spec;
use rand::{Rng, SeedableRng};
use rand_chacha::ChaCha8Rng;
use std::path::Path;
use std::process::Command;

fn random_seq(n: usize, seed: u64) -> String {
    let mut r = ChaCha8Rng::seed_from_u64(seed);
    (0..n).map(|_| b"ACGT"[r.gen_range(0..4)] as char).collect()
}

fn opts() -> Options {
    Options { k: Some(16), size: 1000, ..Default::default() }
}

/// Plot the 20 kb reference (x) against its product with every variant of `spec` applied (y).
fn variant_plot(spec: &str) -> (Plot, mangle::plan::Plan) {
    let refs = Reference::from_pairs(&[("chr1", &random_seq(20_000, 7))]);
    let plan = resolve(&parse_spec(&format!("id,type,length,parent,copies,count,freq\n{spec}\n")).unwrap(), &refs, 42, 10).unwrap();
    let prod = render_contig_vec(&plan, &refs, &vec![true; plan.nodes.len()], 0);
    let p = compute(&[("chr1", &refs.seqs[0])], &[("chr1", &prod)], &opts()).unwrap();
    (p, plan)
}

fn cells(m: &[u32], w: usize) -> Vec<(i64, i64)> {
    m.iter().enumerate().filter(|&(_, &c)| c > 0).map(|(i, _)| ((i % w) as i64, (i / w) as i64)).collect()
}

#[test]
fn inversion_is_an_anti_diagonal_block_at_its_bed_coordinates() {
    let (p, plan) = variant_plot("a,inv,2000,,,,");
    let n = &plan.nodes[0];
    let (s, e) = (n.ref_pos as f64 / p.scale, (n.ref_pos + n.span()) as f64 / p.scale);
    let rev = cells(&p.rev, p.w);
    assert!(rev.len() as f64 > 0.8 * (e - s), "too few reverse hits: {}", rev.len());
    for (x, y) in &rev {
        let x = *x as f64;
        assert!(x >= s - 2.0 && x <= e + 2.0, "reverse hit at x={x} outside {s}..{e}");
        assert!((x + *y as f64 - (s + e)).abs() <= 3.0, "reverse hit ({x},{y}) is off the anti-diagonal x+y={}", s + e);
    }
    // everything outside the block is on the main diagonal, same strand
    for (x, y) in cells(&p.fwd, p.w) {
        assert!((x - y).abs() <= 2, "forward hit ({x},{y}) off the diagonal");
    }
}

#[test]
fn deletion_shifts_the_diagonal() {
    let (p, plan) = variant_plot("a,del,1000,,,,");
    let n = &plan.nodes[0];
    let shift = (1000.0 / p.scale).round() as i64;
    let at = (n.ref_pos as f64 / p.scale) as i64;
    assert!(cells(&p.rev, p.w).is_empty());
    let (mut before, mut after) = (0, 0);
    for (x, y) in cells(&p.fwd, p.w) {
        if x < at - 2 {
            assert!((x - y).abs() <= 1, "({x},{y}) before the deletion should be on the diagonal");
            before += 1;
        } else if x > at + shift + 2 {
            assert!((x - y - shift).abs() <= 1, "({x},{y}) after the deletion should be shifted by {shift}");
            after += 1;
        }
    }
    assert!(before > 0 && after > 0);
}

#[test]
fn strands_get_different_colours() {
    let (p, _) = variant_plot("a,inv,2000,,,,");
    let img = p.rgb();
    let px = |r: usize, c: usize| img[((p.h - 1 - r) * p.w + c) * 3..][..3].to_vec();
    let f = p.fwd.iter().position(|&c| c > 0).unwrap();
    let r = p.rev.iter().position(|&c| c > 0 && p.fwd[p.rev.iter().position(|&x| x == c).unwrap()] == 0).unwrap_or_else(|| p.rev.iter().position(|&c| c > 0).unwrap());
    let (fc, rc) = (px(f / p.w, f % p.w), px(r / p.w, r % p.w));
    assert!(fc[2] > fc[0], "forward should be blue-ish: {fc:?}");
    assert!(rc[0] > rc[2], "reverse should be red-ish: {rc:?}");
}

#[test]
fn many_copy_cnv_stays_visible() {
    // a 400-copy CNV puts each of its k-mers 400 times in the product; the occurrence cap must not erase it
    let refs = Reference::from_pairs(&[("chr1", &random_seq(20_000, 3))]);
    let plan = resolve(&parse_spec("id,type,length,parent,copies,count,freq\nc,cnv,200,,400,,\n").unwrap(), &refs, 1, 10).unwrap();
    let prod = render_contig_vec(&plan, &refs, &[true], 0);
    // reference on y so the repeated k-mers are looked up, product on x so they are indexed 400 times
    let p = compute(&[("p", &prod)], &[("r", &refs.seqs[0])], &opts()).unwrap();
    let n = &plan.nodes[0];
    let col = ((n.ref_pos + 100) as f64 / p.scale) as usize;
    let rows_hit = (0..p.h).filter(|&r| p.fwd[r * p.w + col] > 0).count();
    assert!(rows_hit >= 1);
    let hits: u64 = p.fwd.iter().map(|&c| c as u64).sum();
    assert!(hits > 400 * 150, "CNV copies missing: {hits} hits");
}

#[test]
fn n_stretches_make_no_hits() {
    let mut s = random_seq(6000, 5).into_bytes();
    s[2000..3000].fill(b'N');
    let p = compute(&[("a", &s)], &[("b", &s)], &opts()).unwrap();
    for (x, y) in cells(&p.fwd, p.w) {
        let g = x as f64 * p.scale;
        assert!(!(2010.0..2990.0).contains(&g) || x != y, "hit inside the N stretch at {x},{y}");
    }
    let inside: u32 = (0..p.h).flat_map(|r| (0..p.w).map(move |c| (r, c))).filter(|&(r, c)| (2020..2980).contains(&((c as f64 * p.scale) as usize)) && (2020..2980).contains(&((r as f64 * p.scale) as usize))).map(|(r, c)| p.fwd[r * p.w + c]).sum();
    assert_eq!(inside, 0);
}

#[test]
fn multi_contig_gets_panels_boundaries_and_short_labels() {
    let (a, b) = (random_seq(5000, 11), random_seq(3000, 12));
    // y = the same contigs in the opposite order: a translocation-like swap, so the hits sit off the main diagonal
    let long = format!("sample#1#{}", "a_very_long_contig_name_".repeat(5));
    let x: Vec<Contig> = vec![("sample#1#chr1", a.as_bytes()), (long.as_str(), b.as_bytes())];
    let y: Vec<Contig> = vec![(long.as_str(), b.as_bytes()), ("sample#1#chr1", a.as_bytes())];
    let p = compute(&x, &y, &Options { k: Some(16), size: 800, ..Default::default() }).unwrap();
    assert_eq!(p.xs.iter().map(|c| c.1).collect::<Vec<_>>(), [0, 5000]);
    // chr1 (x 0..5000) is found in the upper-left panel (y 3000..8000), contig b in the lower-right
    let hit = |x0: usize, y0: usize| p.fwd[((y0 as f64 / p.scale) as usize + 20) * p.w + (x0 as f64 / p.scale) as usize + 20];
    assert!(hit(0, 3000) > 0 || hit(10, 3010) > 0);
    let svg = p.svg("x", "y").unwrap();
    assert!(svg.contains(">sample#1#chr1<"), "a name that fits is printed in full");
    assert!(!svg.contains(&long), "a long name must not be printed where it cannot fit");
    assert!(svg.matches("stroke-dasharray").count() >= 2, "boundaries across both axes");
}

#[test]
fn output_is_deterministic() {
    let (a, _) = variant_plot("a,inv,2000,,,,\nb,del,500,,,,");
    let (b, _) = variant_plot("a,inv,2000,,,,\nb,del,500,,,,");
    assert_eq!(a.svg("x", "y").unwrap(), b.svg("x", "y").unwrap());
}

fn bin(args: &[&str], out: &Path) {
    let _ = std::fs::remove_dir_all(out);
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures");
    let r = Command::new(env!("CARGO_BIN_EXE_mangle")).args(args).arg("-o").arg(out).arg("-s").arg(ex.join("variant_spec.csv")).arg(ex.join("panSN_input_2chr.fasta")).output().unwrap();
    assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
}

#[test]
fn cli_writes_one_svg_per_haplotype_and_is_byte_identical_across_runs() {
    let base = std::env::temp_dir().join(format!("mangle_plot_{}", std::process::id()));
    let (a, b) = (base.join("a"), base.join("b"));
    bin(&["--plot", "--products", "3"], &a);
    bin(&["--plot", "--products", "3"], &b);
    let mut files: Vec<String> = std::fs::read_dir(a.join("plots")).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    files.sort();
    assert!(!files.is_empty() && files.iter().all(|f| f.ends_with(".svg")), "{files:?}");
    // the input is PanSN with 2 haplotypes, so each plotted product has an _h1 and an _h2 plot
    assert!(files.iter().any(|f| f.ends_with("_h1.svg")) && files.iter().any(|f| f.ends_with("_h2.svg")), "{files:?}");
    for f in &files {
        assert_eq!(std::fs::read(a.join("plots").join(f)).unwrap(), std::fs::read(b.join("plots").join(f)).unwrap(), "{f} differs between runs");
    }
    assert!(std::fs::read_to_string(a.join("mangle.log")).unwrap().contains("plot: true"));
    let log = std::fs::read_to_string(a.join("mangle.log")).unwrap();
    let n = |key: &str| -> usize { log.lines().find_map(|l| l.strip_prefix(key)).unwrap().split_whitespace().next().unwrap().parse().unwrap() };
    // product_0000 plus 3 mixed products: plotted + skipped covers all of them, and the unmodified input is always skipped
    assert_eq!(n("plot_products_plotted: ") + n("plot_products_skipped: "), 4);
    assert!(n("plot_products_skipped: ") >= 1);
    let _ = std::fs::remove_dir_all(&base);
}

#[test]
fn truth_overlay_implies_plot_and_shades_only_carried_variants() {
    let base = std::env::temp_dir().join(format!("mangle_overlay_{}", std::process::id()));
    let ex = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests").join("fixtures");
    let run = |extra: &[&str], out: &Path| {
        let _ = std::fs::remove_dir_all(out);
        let r = Command::new(env!("CARGO_BIN_EXE_mangle")).args(["--mode", "ladder"]).args(extra).arg("-o").arg(out).arg("-s").arg(ex.join("variant_spec.csv")).arg(ex.join("input.fasta")).output().unwrap();
        assert!(r.status.success(), "{}", String::from_utf8_lossy(&r.stderr));
    };
    let marks = |dir: &Path, name: &str| std::fs::read_to_string(dir.join("plots").join(name)).unwrap().matches("opacity=\"0.2\"").count();
    let (plain, over) = (base.join("plain"), base.join("over"));
    run(&["--plot"], &plain);
    run(&["--truth_overlay"], &over); // no --plot: the overlay turns plotting on
    let mut names: Vec<String> = std::fs::read_dir(over.join("plots")).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    names.sort();
    assert!(names.len() >= 2, "{names:?}");
    assert!(names.iter().all(|n| marks(&plain, n) == 0), "no shading without --truth_overlay");
    // ladder: each product carries more variants than the last, so it has more shaded spans
    let counts: Vec<usize> = names.iter().map(|n| marks(&over, n)).collect();
    assert!(counts[0] >= 1 && counts.windows(2).all(|w| w[0] <= w[1]) && counts[0] < *counts.last().unwrap(), "{counts:?}");
    let _ = std::fs::remove_dir_all(&base);
}
