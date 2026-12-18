//! Safety limits. Everything here runs before any file is written, so a refused run leaves no partial output.
//!
//! The output budget is computed from the plan and the list of products, not from the command line, so
//! new ways of choosing products are covered automatically: they only change the list of products.

use crate::apply::contig_len;
use crate::io::Reference;
use crate::plan::Plan;
use crate::sets::OutSet;
use crate::spec::Kind;
use anyhow::{Result, bail};

/// Most copies a `cnv` may have. Fixed value.
pub const MAX_CNV_COPIES: usize = 500;
/// Most bases a single variant may add to the sequence (decimal GB). Fixed value, each variant is built
/// in memory; revisit if copies are ever streamed instead.
pub const MAX_VARIANT_GROWTH: u64 = 1_000_000_000;

/// Most variants in one run, counting each row's `count` (a row with no count is 1). Fixed value, keeps placement fast.
pub const MAX_VARIANTS: usize = 10_000;

/// Most variants x products in `mix` mode (the table of who carries what). Fixed value; checked before any placement.
pub const MAX_MIX_CELLS: usize = 250_000;

/// Deepest nesting allowed (a top-level variant is level 1). Fixed value, because realise recurses once per level.
pub const MAX_NEST_DEPTH: usize = 10;

/// Refuse a `mix` run whose variants x products is too large.
pub fn check_mix_cells(variants: usize, products: usize) -> Result<()> {
    if variants.saturating_mul(products) > MAX_MIX_CELLS {
        bail!("{variants} variants x {products} products is over the limit of {MAX_MIX_CELLS}; reduce the variants or --products");
    }
    Ok(())
}

/// Bases a variant adds to the sequence: `ins` and `dup` add their length, `cnv` adds `len x (copies-1)`.
pub fn variant_growth(kind: Kind, len: usize, copies: usize) -> u64 {
    match kind {
        Kind::Ins | Kind::Dup => len as u64,
        Kind::Cnv => (len as u64).saturating_mul(copies.saturating_sub(1) as u64),
        _ => 0,
    }
}

/// Reject a variant that is too big. `max_len` is the largest length it can take (the top of a range), so the
/// result never depends on the seed. `copies` is as given in the catalogue (`None` = default).
pub fn check_variant(kind: Kind, max_len: usize, copies: Option<usize>) -> Result<()> {
    let copies = kind.copies(copies);
    if kind == Kind::Cnv && copies > MAX_CNV_COPIES {
        bail!("cnv copies must be <= {MAX_CNV_COPIES} (got {copies})");
    }
    let growth = variant_growth(kind, max_len, copies);
    if growth > MAX_VARIANT_GROWTH {
        bail!(
            "{} would add up to {} to the sequence, over the per-variant limit of {}",
            kind.name(),
            human(growth),
            human(MAX_VARIANT_GROWTH)
        );
    }
    Ok(())
}

/// How the products will be written. Add fields here when output gets new dimensions.
#[derive(Clone, Copy, Debug)]
pub struct OutputShape {
    /// The per-product FASTA files are written (not with `--pggb` alone).
    pub products: bool,
    /// `--pggb` writes every record into pggb.fa. (`--zip` is not counted: compressed is never larger in practice.)
    pub pggb: bool,
    pub line_width: usize,
}

/// Exact size in bytes of the FASTA output (headers and line breaks included) for `sets`.
/// Truth files (BED, VCF, catalogue) are small by comparison and not counted.
pub fn estimate_output_bytes(plan: &Plan, refs: &Reference, sets: &[OutSet], shape: &OutputShape) -> u64 {
    let width = shape.line_width.max(1) as u64;
    let mut total: u64 = 0;
    // above ploidy 1 the reference's first haplotype is written as the sample `product_0000_ref` (haplotype field 0, same width)
    let first_hap = refs.haps.iter().copied().min().unwrap_or(0);
    for (i, s) in sets.iter().enumerate() {
        let mut per_product: u64 = 0;
        for (c, contig) in refs.contigs.iter().enumerate() {
            let len = contig_len(plan, refs, &s.active, c) as u64;
            let ref_suffix = if i == 0 && first_hap > 0 && refs.haps[c] == first_hap { "_ref".len() } else { 0 };
            let header = (s.name.len() + ref_suffix + contig.len() + refs.haps[c].to_string().len() + 4) as u64; // '>' name '#' hap '#' contig '\n'
            per_product = per_product.saturating_add(header).saturating_add(len).saturating_add(len.div_ceil(width));
        }
        total = total.saturating_add(per_product);
    }
    total.saturating_mul(shape.products as u64 + shape.pggb as u64)
}

/// Refuse to continue if the output would exceed `max_bytes`. Returns the estimate.
pub fn check_output_size(plan: &Plan, refs: &Reference, sets: &[OutSet], shape: &OutputShape, max_bytes: u64) -> Result<u64> {
    let est = estimate_output_bytes(plan, refs, sets, shape);
    if est > max_bytes {
        bail!(
            "output would be about {} ({} products x {} record(s) each{}), over the limit of {}; \
             reduce the variants/products or raise --max_output_size",
            human(est),
            sets.len(),
            refs.names.len(),
            if shape.products && shape.pggb { ", written twice (products and pggb.fa)" } else { "" },
            human(max_bytes)
        );
    }
    Ok(est)
}

pub fn human(b: u64) -> String {
    const U: [(&str, f64); 3] = [("GB", 1e9), ("MB", 1e6), ("kB", 1e3)];
    for (n, d) in U {
        if b as f64 >= d {
            return format!("{:.1} {n}", b as f64 / d);
        }
    }
    format!("{b} B")
}

/// Cheap up-front check that the top-level variants can theoretically fit on the reference, so an overcrowded run fails
/// at once instead of after `MAX_TRIES` failed placements. Necessary, but not capable of stopping all "crowding" failures
pub fn check_footprint(need: u64, refs: &Reference, min_gap: usize, n_top: usize) -> Result<()> {
    let usable: u64 = refs.seqs.iter().flatten().filter(|b| !matches!(b, b'N' | b'n')).count() as u64;
    let need = need.saturating_add((n_top as u64).saturating_mul(min_gap as u64));
    if need > usable {
        bail!(
            "top-level variants need {} bp (including --min_gap) but the reference has only {} usable (non-N) bp",
            need,
            usable
        );
    }
    Ok(())
}
