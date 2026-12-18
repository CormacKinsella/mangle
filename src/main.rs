use anyhow::{Context, Result, bail};
use clap::Parser;
use mangle::io::{Fai, FastaWriter, Out, read_fasta, write_gzi};
use mangle::limits::{self, OutputShape};
use mangle::sets::{DEFAULT_PRODUCTS, MAX_PRODUCTS, MixParams, Mode, build_sets};
use mangle::{apply, plan, plot, spec, truth};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Highest ploidy accepted (12 is about the most seen in animals).
const MAX_PLOIDY: u32 = 12;

/// Simulate nested variation (SNPs, indels, inversions, dups, CNVs) as a family of related sequences.
///
/// Given a variant catalogue, positions and length ranges are drawn by a seeded RNG, e.g.
///
/// id,type,length,parent,copies,count,freq
/// var1,inv,500-650,,,,0.5     # 500-650 bp inversion, in 50% of the products
/// var2,del,75,var1,,,0.1      # 75 bp deletion nested in var1, found in 10% of var1+ products
/// var3,del,50,var1,,,1.0      # 50 bp deletion nested in var1, found in all var1+ products
/// var4,dup,100,,,2,           # Two independent 100 bp duplications
/// var5,cnv,30,,5,,            # A copy number variant with 30 bp units and five repeats
/// var6,ins,200-220,,,,        # 200-220 bp insertion of random sequence
/// snps,snp,,,,30,             # Thirty independent SNPs
///
/// default output: the unmodified input and 10 products, each carrying a subset of the variants.
#[derive(Parser, Debug)]
#[command(version, about, verbatim_doc_comment, before_help = concat!(env!("CARGO_PKG_NAME"), " ", env!("CARGO_PKG_VERSION")))]
struct Args {
    /// Input FASTA (one or more records), can also read PanSN format (sample#haplotype#contig)
    input: PathBuf,

    /// Variant catalogue (CSV with a header naming every column: id, type, length, parent, copies, count, freq)
    #[arg(short, long)]
    spec: PathBuf,

    /// Output directory
    #[arg(short, long, default_value = "outputs")]
    outdir: PathBuf,

    /// RNG seed (same seed + same inputs => identical output)
    #[arg(long, default_value_t = 42)]
    seed: u64,

    /// How variants are combined into output sequences
    #[arg(long, value_enum, default_value_t = Mode::Mix)]
    mode: Mode,

    /// Number of products (samples) to make, not counting the unmodified input. Only for --mode mix.
    #[arg(long)]
    products: Option<usize>,

    /// Fraction of products carrying each variant whose `freq` CSV cell is blank: a number in (0,1] or a range such as 0.05-0.5 (default: a skewed random draw, many rare variants and few common). Only for --mode mix.
    #[arg(long, value_parser = |s: &str| spec::parse_freq(s).map_err(|e| e.to_string()))]
    freq: Option<spec::Freq>,

    /// Haplotypes per sample (a product is one sample) for plain (non-PanSN) input. Above 1, each haplotype is written
    /// to its own FASTA (e.g.: product_0001_h1.fa, product_0001_h2.fa). PanSN input (sample#hap#contig) reads
    /// ploidy from its headers (if --ploidy is also given it must match). Maximum 12
    #[arg(long, value_parser = clap::value_parser!(u32).range(1..=MAX_PLOIDY as i64))]
    ploidy: Option<u32>,

    /// Allow writing into an output directory that already has files in it
    #[arg(long = "allow_overwrite", alias = "allow-overwrite")]
    allow_overwrite: bool,

    /// Also write one multi-sample truth VCF (variants.vcf; the unmodified input is the reference)
    #[arg(long)]
    vcf: bool,

    /// Write every output into one multi-sample FASTA (pggb.fa) for pggb, instead of per-product FASTAs (unless --cactus is also given)
    #[arg(long)]
    pggb: bool,

    /// Also write a Minigraph-Cactus (v4) seqfile (cactus_seqfile.txt, absolute paths) and print the cactus-pangenome command
    #[arg(long)]
    cactus: bool,

    /// BGZF-compress (.gz) every FASTA written (products and pggb.fa)
    #[arg(long)]
    zip: bool,

    /// Also write a dotplot of every product against the input, one SVG per haplotype of any product that differs from the
    /// input (plots/<product>.svg; multi-contig aware)
    #[arg(long)]
    plot: bool,

    /// Shade the true position of variants on each plot (implies --plot)
    ///
    /// mangle knows the ground truth of where it placed each variant on the input genome. A dotplot is an independent measurement,
    /// computed from the sequences alone. A truth overlay draws the known answer on top of the measured picture, so you can confirm
    /// the plot replicates what was actually simulated. Shown as grey bars on the x (input) axis; variants inside
    /// inserted sequence have no input coordinate and are not shown.
    #[arg(long = "truth_overlay", alias = "truth-overlay")]
    truth_overlay: bool,

    /// Pixels along the longer axis of each plot
    #[arg(long = "plot_size", alias = "plot-size", default_value_t = 1000, value_parser = clap::value_parser!(u32).range(100..=5000))]
    plot_size: u32,

    /// Minimum distance between top-level variants (bp)
    #[arg(long = "min_gap", alias = "min-gap", default_value_t = 10)]
    min_gap: usize,

    /// Refuse to run if the FASTA output would exceed this size (suffixes k/m/g, decimal)
    #[arg(long = "max_output_size", alias = "max-output-size", default_value = "10g", value_parser = parse_max_output)]
    max_output_size: u64,

    /// FASTA line width (60-80)
    #[arg(long = "line_width", alias = "line-width", default_value_t = 70, value_parser = parse_line_width)]
    line_width: usize,
}

fn parse_max_output(s: &str) -> Result<u64, String> {
    match spec::parse_size(s) {
        Ok(0) => Err("must be greater than 0".into()),
        Ok(n) => Ok(n as u64),
        Err(e) => Err(e.to_string()),
    }
}

/// Create a buffered output file; errors name the file.
fn create(path: &Path) -> Result<BufWriter<File>> {
    Ok(BufWriter::new(File::create(path).with_context(|| format!("creating {}", path.display()))?))
}

/// Write one file through `f` and flush it, so a failed write (e.g. disk full) is an error rather than lost on drop.
fn write_file(path: &Path, f: impl FnOnce(&mut BufWriter<File>) -> Result<()>) -> Result<()> {
    let mut w = create(path)?;
    f(&mut w)?;
    w.flush().with_context(|| format!("writing {}", path.display()))
}

fn parse_line_width(s: &str) -> Result<usize, String> {
    match s.parse::<usize>() {
        Ok(n) if (60..=80).contains(&n) => Ok(n),
        Ok(n) => Err(format!("{n} is not accepted; line width must be between 60 and 80")),
        Err(_) => Err(format!("'{s}' is not a number; line width must be between 60 and 80")),
    }
}

fn main() -> Result<()> {
    let mut a = Args::parse();
    a.plot |= a.truth_overlay; // the overlay is part of the plots
    // Refuse early (before anything is read or written) rather than mix new output with old files.
    if !a.allow_overwrite && a.outdir.exists() {
        let has_files = a.outdir.read_dir().with_context(|| format!("reading output directory {}", a.outdir.display()))?.next().is_some();
        if has_files {
            bail!(
                "output directory '{}' already has files in it; choose another --outdir, empty it, or pass --allow_overwrite \
                 (files with the same names are replaced, any others are left in place)",
                a.outdir.display()
            );
        }
    }
    let text = fs::read_to_string(&a.spec).with_context(|| format!("reading {}", a.spec.display()))?;
    let ext_ok = a
        .input
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| matches!(e.to_ascii_lowercase().as_str(), "fasta" | "fna" | "fa"));
    if !ext_ok {
        bail!("input '{}' must be a FASTA file with extension .fasta, .fna or .fa", a.input.display());
    }
    let (specs, warnings) = spec::parse_spec_warn(&text)?;
    for w in &warnings {
        eprintln!("warning: {w}");
    }
    let mut refs = read_fasta(&a.input)?;
    // Each record becomes one haplotype of one contig (see `assign_haplotypes`); output headers are `product#hap#contig`.
    let ploidy = refs.assign_haplotypes(a.ploidy.map(|p| p as usize))?;
    if ploidy > MAX_PLOIDY as usize {
        bail!("the input has {ploidy} haplotypes; mangle supports at most {MAX_PLOIDY}");
    }
    if a.mode != Mode::Mix {
        if a.products.is_some() || a.freq.is_some() {
            bail!("--products and --freq only apply to --mode mix");
        }
        if let Some(s) = specs.iter().find(|s| s.freq != spec::Freq::Unset) {
            bail!("variant '{}' has a freq, which only applies to --mode mix", s.id);
        }
    }
    let products = a.products.unwrap_or(DEFAULT_PRODUCTS);
    if !(1..=MAX_PRODUCTS).contains(&products) {
        bail!("--products must be between 1 and {MAX_PRODUCTS}");
    }
    if a.mode == Mode::Mix {
        limits::check_mix_cells(specs.iter().map(|s| s.count).sum(), products)?;
    }
    let plan = plan::resolve(&specs, &refs, a.seed, a.min_gap)?;
    let mix = MixParams { products, freq: a.freq.unwrap_or(spec::Freq::Unset), seed: a.seed };
    let sets = build_sets(&plan, a.mode, &mix);
    // Size check before anything is written. Haplotypes are records in `refs`, so no extra multiplier.
    // Per-product FASTAs: always, except for pggb alone (it only needs pggb.fa). Cactus needs them.
    let products = !a.pggb || a.cactus;
    let shape = OutputShape { products, pggb: a.pggb, line_width: a.line_width };
    let est_bytes = limits::check_output_size(&plan, &refs, &sets, &shape, a.max_output_size)?;
    if a.plot {
        // refuse before writing: the input and every product that will be plotted must fit the plot limit
        plot::check_len(refs.seqs.iter().map(Vec::len).sum(), "the input")?;
        for s in sets.iter().filter(|s| s.active.iter().any(|&x| x)) {
            plot::check_len((0..refs.seqs.len()).map(|ci| apply::contig_len(&plan, &refs, &s.active, ci)).sum(), &s.name)?;
        }
    }
    fs::create_dir_all(&a.outdir)?;
    // One FASTA per haplotype above ploidy 1 (`product_0001_h1.fa`), so each file is a single haplotype assembly.
    let hap_ids: Vec<usize> = refs.haps.iter().copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    // Padded so the files sort (`_h01`..`_h12`); headers, seqfile samples and truth contigs keep the plain number.
    let hap_width = hap_ids.last().map_or(1, |h| h.to_string().len());
    let hap_file = |name: &str, h: usize| if ploidy > 1 { format!("{name}_h{h:0hap_width$}") } else { name.to_string() };
    let product_ext = if a.zip { "fa.gz" } else { "fa" };
    let pggb_file = if a.zip { "pggb.fa.gz" } else { "pggb.fa" };
    let abs_out = fs::canonicalize(&a.outdir).with_context(|| format!("resolving {}", a.outdir.display()))?;
    // The reference is the unmodified input. Cactus wants a haploid reference sample and rejects any other sample whose
    // name starts with it, and pggb/vg picks reference paths by name prefix too. So above ploidy 1 its first haplotype is
    // written as the sample `product_0000_ref` (PanSN haplotype 0); its other haplotypes stay `product_0000#2`, ... and so
    // still get a genotype column (`.|0`), since `product_0000` is not prefixed by `product_0000_ref`.
    let reference = if ploidy > 1 { format!("{}_ref", sets[0].name) } else { sets[0].name.clone() };
    let is_ref_hap = |name: &str, h: usize| ploidy > 1 && name == sets[0].name && h == hap_ids[0];
    // (sample, haplotype field) as written in FASTA headers and the Cactus seqfile
    let sample_hap = |name: &str, h: usize| if is_ref_hap(name, h) { (reference.clone(), 0) } else { (name.to_string(), h) };
    let cactus_cmd = a.cactus.then(|| {
        format!(
            "# Minigraph-Cactus command outline, valid for cactus v4.0.0\n\
             cactus-pangenome <jobStore> {sf} --outDir <outDir> --outName <outName> --reference {reference} --gbz --gfa --vcf",
            sf = abs_out.join("cactus_seqfile.txt").display(),
        )
    });
    let pggb_cmd = a.pggb.then(|| {
        // wfmash does not index sequences shorter than its segment length (-s, default 5000) and then fails with
        // "reference sketch is empty", so shrink -s for short contigs (a quarter of the shortest, to leave room for deletions).
        let shortest = refs.seqs.iter().map(Vec::len).min().unwrap_or(0);
        let seg = if shortest < 20_000 { format!(" -s {}", (shortest / 4 / 100 * 100).max(100)) } else { String::new() };
        format!(
            "# pggb command outline, valid for pggb v0.7.4_4225c6c (tune -p/-s/-l for your data)\n\
             pggb -i {} -o <outDir> -n {} -V {reference}{seg}",
            abs_out.join(pggb_file).display(),
            sets.len() * ploidy
        )
    });

    // The catalogue with every random choice resolved to concrete coordinates and alleles. Always written.
    write_file(&a.outdir.join("resolved_catalogue.tsv"), |w| truth::write_resolved_catalogue(w, &plan, &refs))?;
    write_file(&a.outdir.join("products.tsv"), |w| truth::write_products(w, &plan, &refs, &sets))?;
    write_file(&a.outdir.join("variants.bed"), |w| truth::write_bed(w, &plan, &refs))?;

    // Run log: exact command line, parameters, and md5 of the variant catalogue for provenance.
    write_file(&a.outdir.join("mangle.log"), |l| {
        let unix = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .map(|d| d.as_secs())
            .unwrap_or(0);
        writeln!(l, "mangle {} (unix time {unix})", env!("CARGO_PKG_VERSION"))?;
        writeln!(l, "command: {}", std::env::args().collect::<Vec<_>>().join(" "))?;
        writeln!(l, "input: {}", a.input.display())?;
        writeln!(l, "input_md5: {}", refs.input_md5)?;
        writeln!(l, "spec: {}", a.spec.display())?;
        writeln!(l, "spec_md5: {:x}", md5::compute(text.as_bytes()))?;
        writeln!(l, "ploidy: {ploidy}")?;
        writeln!(l, "seed: {}", a.seed)?;
        writeln!(l, "mode: {:?}", a.mode)?;
        if a.mode == Mode::Mix {
            writeln!(l, "n_products: {}", mix.products)?;
            writeln!(l, "freq: {}", a.freq.map_or("skewed random".to_string(), |f| format!("{f:?}")))?;
            // the unmodified input (first set) is not one of the mixed products
            let empty = sets.iter().skip(1).filter(|s| !s.active.iter().any(|&x| x)).count();
            writeln!(l, "products_without_variants: {empty} of {}", mix.products)?;
        }
        writeln!(l, "min_gap: {}", a.min_gap)?;
        writeln!(l, "vcf: {}", a.vcf)?;
        writeln!(l, "pggb: {}", a.pggb)?;
        writeln!(l, "cactus: {}", a.cactus)?;
        writeln!(l, "zip: {}", a.zip)?;
        writeln!(l, "plot: {}", a.plot)?;
        if a.plot {
            writeln!(l, "truth_overlay: {}", a.truth_overlay)?;
            writeln!(l, "plot_size: {}", a.plot_size)?;
            // a product with no active variant is identical to the input, so it is not plotted (this includes product_0000)
            let differing = sets.iter().filter(|s| s.active.iter().any(|&x| x)).count();
            writeln!(l, "plot_products_plotted: {differing} (differs from the input; one SVG per haplotype)")?;
            writeln!(l, "plot_products_skipped: {} (identical to the input)", sets.len() - differing)?;
        }
        writeln!(l, "line_width: {}", a.line_width)?;
        writeln!(l, "outdir: {}", a.outdir.display())?;
        writeln!(l, "max_output_size: {}", a.max_output_size)?;
        writeln!(l, "estimated_output_bytes: {est_bytes}")?;
        writeln!(l, "variants: {}", plan.nodes.len())?;
        writeln!(l, "products: {}", sets.iter().map(|s| s.name.as_str()).collect::<Vec<_>>().join(" "))?;
        for w in &warnings {
            writeln!(l, "warning: {w}")?;
        }
        for c in [&cactus_cmd, &pggb_cmd].into_iter().flatten() {
            writeln!(l, "{c}")?;
        }
        Ok(())
    })?;
    if a.cactus {
        // One line per haplotype FASTA: sample name, tab, FASTA. Above ploidy 1 the sample is `product_NNNN#HAP`
        // (the reference haplotype is `product_0000_ref`).
        write_file(&abs_out.join("cactus_seqfile.txt"), |w| {
            for s in &sets {
                for &h in &hap_ids {
                    let sample = if is_ref_hap(&s.name, h) { reference.clone() } else if ploidy > 1 { format!("{}#{h}", s.name) } else { s.name.clone() };
                    writeln!(w, "{sample}\t{}", abs_out.join(format!("{}.{product_ext}", hap_file(&s.name, h))).display())?;
                }
            }
            Ok(())
        })?;
    }

    let mut fai = Fai::default();
    let mut pggb_out = if a.pggb { Some(Out::create(&a.outdir.join(pggb_file), a.zip)?) } else { None };

    eprintln!(
        "seed {} | {} variants | {} products x {} haplotype(s) | ~{}",
        a.seed,
        plan.nodes.len(),
        sets.len(),
        ploidy,
        limits::human(est_bytes)
    );
    for s in &sets {
        for &h in &hap_ids {
            let mut product_out = if products {
                Some(Out::create(&a.outdir.join(format!("{}.{product_ext}", hap_file(&s.name, h))), a.zip)?)
            } else {
                None
            };
            let mut outs: Vec<Box<dyn Write + '_>> = Vec::new();
            if let Some(p) = product_out.as_mut() {
                outs.push(Box::new(p));
            }
            if let Some(c) = pggb_out.as_mut() {
                outs.push(Box::new(c));
            }
            let mut w = FastaWriter::new(outs, a.line_width, a.pggb.then_some(&mut fai));
            for ci in (0..refs.names.len()).filter(|&ci| refs.haps[ci] == h) {
                // PanSN naming: sample#haplotype#contig
                let (sample, hap) = sample_hap(&s.name, h);
                w.begin(&format!("{sample}#{hap}#{}", refs.contigs[ci]))?;
                apply::render_contig(&plan, &refs, &s.active, ci, &mut |b| w.seq(b))?;
                w.end()?;
            }
            w.flush()?;
            drop(w);
            if let Some(p) = product_out {
                p.finish()?;
            }
        }
        eprintln!("  {}", s.name);
    }
    if a.vcf {
        write_file(&a.outdir.join("variants.vcf"), |w| truth::write_vcf(w, &plan, &refs, &sets))?;
    }
    if let Some(c) = pggb_out {
        c.finish()?;
        // faidx index (what pggb requires next to its input), same bytes as `samtools faidx`
        let path = a.outdir.join(pggb_file);
        let with_ext = |e: &str| a.outdir.join(format!("{pggb_file}.{e}"));
        write_file(&with_ext("fai"), |w| fai.write(w))?;
        if a.zip {
            write_gzi(&path, &with_ext("gzi"))?;
        }
    }
    if a.plot {
        write_plots(&a.outdir.join("plots"), &plan, &refs, &sets, a.plot_size as usize, a.truth_overlay, &hap_file)?;
    }
    for c in [&cactus_cmd, &pggb_cmd].into_iter().flatten() {
        eprintln!("\n{c}");
    }
    Ok(())
}

/// One dotplot per product haplotype that differs from the input: that haplotype of the input (all its contigs) on x,
/// the same haplotype of the product on y, with `overlay`, the variants the product carries shaded on x. Named like the haplotype's FASTA.
fn write_plots(dir: &Path, plan: &plan::Plan, refs: &mangle::io::Reference, sets: &[mangle::sets::OutSet], size: usize, overlay: bool, file: &dyn Fn(&str, usize) -> String) -> Result<()> {
    fs::create_dir_all(dir)?;
    let haps: std::collections::BTreeSet<usize> = refs.haps.iter().copied().collect();
    for s in sets.iter().filter(|s| s.active.iter().any(|&v| v)) {
        for &h in &haps {
            let cs: Vec<usize> = (0..refs.seqs.len()).filter(|&ci| refs.haps[ci] == h).collect();
            let x: Vec<plot::Contig> = cs.iter().map(|&ci| (refs.names[ci].as_str(), refs.seqs[ci].as_slice())).collect();
            // original-frame spans of the variants on this haplotype (the rows of variants.bed), on the concatenated x axis
            let starts: Vec<usize> = cs.iter().scan(0, |at, &ci| Some(std::mem::replace(at, *at + refs.seqs[ci].len()))).collect();
            // only variants this product carries, and only with `--truth_overlay`
            let x_marks = plan
                .nodes
                .iter()
                .zip(&s.active)
                .filter(|&(n, &on)| overlay && on && n.gen_off.is_none())
                .filter_map(|(n, _)| cs.iter().position(|&ci| ci == n.contig).map(|k| (starts[k] + n.ref_pos, starts[k] + n.ref_pos + n.span(), k)))
                .collect();
            let seqs: Vec<Vec<u8>> = cs.iter().map(|&ci| apply::render_contig_vec(plan, refs, &s.active, ci)).collect();
            let y: Vec<plot::Contig> = cs.iter().zip(&seqs).map(|(&ci, q)| (refs.names[ci].as_str(), q.as_slice())).collect();
            let p = plot::compute(&x, &y, &plot::Options { size, x_marks, ..Default::default() })?;
            let name = file(&s.name, h);
            fs::write(dir.join(format!("{name}.svg")), p.svg("input", &name)?)?;
        }
    }
    Ok(())
}
