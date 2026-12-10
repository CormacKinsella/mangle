use anyhow::{Context, Result, bail};
use clap::Parser;
use mangle::io::{FastaWriter, Out, contig_label, read_fasta};
use mangle::limits::{self, OutputShape};
use mangle::sets::{Mode, build_sets};
use mangle::{apply, plan, spec, truth};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};

/// Simulate nested variation (SNPs, indels, inversions, dups, CNVs) as a family of related sequences.
///
/// Given a variant catalogue, positions are drawn by a seeded RNG; as are lengths when provided as a range (e.g. 200-400), e.g.:
///
///   id    type       length  parent
///   var1  inv        1000    .
///   var2  snp        1       var1
///
/// gives three sequences by default: the unmodified input, var1, var1+var2.
#[derive(Parser, Debug)]
#[command(version, about, verbatim_doc_comment, before_help = concat!(env!("CARGO_PKG_NAME"), " ", env!("CARGO_PKG_VERSION")))]
struct Args {
    /// Input FASTA (one or more records)
    input: PathBuf,

    /// Variant catalogue (TSV: id type length parent [copies])
    #[arg(short, long)]
    spec: PathBuf,

    /// Output directory
    #[arg(short, long, default_value = "outputs")]
    outdir: PathBuf,

    /// RNG seed (same seed + same inputs => identical output)
    #[arg(long, default_value_t = 42)]
    seed: u64,

    /// How variants are combined into output sequences
    #[arg(long, value_enum, default_value_t = Mode::Cumulative)]
    mode: Mode,

    /// Allow writing into an output directory that already has files in it
    #[arg(long = "allow_overwrite", alias = "allow-overwrite")]
    allow_overwrite: bool,

    /// Do not emit the input sequence, only the products
    #[arg(long = "drop_input", aliases = ["drop-input", "drop_original", "drop-original"])]
    drop_input: bool,

    /// Also write a truth VCF for each product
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
    let a = Args::parse();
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
    let refs = read_fasta(&a.input)?;
    // Output records are PanSN `sample#hap#contig`. If the input is already PanSN, keep only its contig field.
    let labels: Vec<&str> = refs.names.iter().map(|n| contig_label(n)).collect();
    {
        let mut seen = std::collections::HashSet::new();
        for (l, n) in labels.iter().zip(&refs.names) {
            if !seen.insert(l) {
                bail!("input contig names collide once PanSN prefixes are stripped ('{n}' -> '{l}'); rename the input contigs");
            }
        }
    }
    let plan = plan::resolve(&specs, &refs, a.seed, a.min_gap)?;
    let sets = build_sets(&plan, a.mode, a.drop_input);
    // Size check before anything is written. One haplotype per product until ploidy/haplotype count exist.
    // Per-product FASTAs: always, except for pggb alone (it only needs pggb.fa). Cactus needs them.
    let products = !a.pggb || a.cactus;
    let shape = OutputShape { haplotypes_per_product: 1, products, pggb: a.pggb, line_width: a.line_width };
    let est_bytes = limits::check_output_size(&plan, &refs, &sets, &shape, a.max_output_size)?;
    fs::create_dir_all(&a.outdir)?;
    let product_ext = if a.zip { "fa.gz" } else { "fa" };
    let pggb_file = if a.zip { "pggb.fa.gz" } else { "pggb.fa" };
    let abs_out = fs::canonicalize(&a.outdir).with_context(|| format!("resolving {}", a.outdir.display()))?;
    let cactus_cmd = a.cactus.then(|| {
        // The reference is the unmodified input when it is written, else the first product.
        let reference = sets[0].name.as_str();
        format!(
            "# Minigraph-Cactus command, valid for cactus version 4 (PanSN seqfile: SAMPLE<TAB>FASTA; not run by mangle)\n\
             cactus-pangenome <jobStore> {sf} --outDir <outDir> --outName <outName> --reference {reference}",
            sf = abs_out.join("cactus_seqfile.txt").display(),
        )
    });
    let pggb_cmd = a.pggb.then(|| {
        format!(
            "# pggb command (not run by mangle; tune -p/-s/-t for your data)\n\
             pggb -i {} -o <outDir> -n {}",
            abs_out.join(pggb_file).display(),
            sets.len()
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
        writeln!(l, "seed: {}", a.seed)?;
        writeln!(l, "mode: {:?}", a.mode)?;
        writeln!(l, "drop_input: {}", a.drop_input)?;
        writeln!(l, "min_gap: {}", a.min_gap)?;
        writeln!(l, "vcf: {}", a.vcf)?;
        writeln!(l, "pggb: {}", a.pggb)?;
        writeln!(l, "cactus: {}", a.cactus)?;
        writeln!(l, "zip: {}", a.zip)?;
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
        // Haploid products only for now, so one line per product: PanSN sample name (bare name = haplotype 0), tab, FASTA.
        write_file(&abs_out.join("cactus_seqfile.txt"), |w| {
            for s in &sets {
                writeln!(w, "{}\t{}", s.name, abs_out.join(format!("{}.{product_ext}", s.name)).display())?;
            }
            Ok(())
        })?;
    }

    let mut pggb_out = if a.pggb { Some(Out::create(&a.outdir.join(pggb_file), a.zip)?) } else { None };

    eprintln!(
        "seed {} | {} variants | {} output sequences | ~{}",
        a.seed,
        plan.nodes.len(),
        sets.len(),
        limits::human(est_bytes)
    );
    for s in &sets {
        let mut product_out =
            if products { Some(Out::create(&a.outdir.join(format!("{}.{product_ext}", s.name)), a.zip)?) } else { None };
        let mut outs: Vec<Box<dyn Write + '_>> = Vec::new();
        if let Some(p) = product_out.as_mut() {
            outs.push(Box::new(p));
        }
        if let Some(c) = pggb_out.as_mut() {
            outs.push(Box::new(c));
        }
        let mut w = FastaWriter::new(outs, a.line_width);
        for (ci, cname) in labels.iter().enumerate() {
            // PanSN naming: sample#haplotype#contig
            w.begin(&format!("{}#0#{}", s.name, cname))?;
            apply::render_contig(&plan, &refs, &s.active, ci, &mut |b| w.seq(b))?;
            w.end()?;
        }
        w.flush()?;
        drop(w);
        if let Some(p) = product_out {
            p.finish()?;
        }
        // No VCF for the unmodified input: it has no variants relative to itself.
        if a.vcf && s.active.iter().any(|&x| x) {
            write_file(&a.outdir.join(format!("{}.vcf", s.name)), |w| truth::write_vcf(w, &plan, &refs, &s.active, &s.name))?;
        }
        eprintln!("  {}", s.name);
    }
    if let Some(c) = pggb_out {
        c.finish()?;
    }
    for c in [&cactus_cmd, &pggb_cmd].into_iter().flatten() {
        eprintln!("\n{c}");
    }
    Ok(())
}
