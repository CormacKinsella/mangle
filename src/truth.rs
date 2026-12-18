//! Truth files: the resolved catalogue table, a BED of variant locations, and an optional multi-sample VCF.
//!
//! All coordinates are in the ORIGINAL reference. For a variant nested inside another, POS is its position
//! in the parent's unmodified frame (so a SNP inside an inversion is reported where it sits on the
//! reference, not where it ends up after the reverse-complement). Variants inside inserted sequence have no
//! reference coordinate: the VCF shows them only as alleles of the parent (see resolved_catalogue.tsv, column ins_offset).

use crate::apply::{self, contig_len};
use crate::io::Reference;
use crate::plan::Plan;
use crate::sets::OutSet;
use crate::spec::Kind;
use anyhow::Result;
use std::io::Write;

pub fn write_resolved_catalogue(w: &mut impl Write, plan: &Plan, refs: &Reference) -> Result<()> {
    writeln!(w, "id\ttype\tcontig\tref_pos_1based\tlen\tparent\tcopies\tref\talt\tins_offset")?;
    for n in &plan.nodes {
        let parent = n.parent.map(|p| plan.nodes[p].id.as_str()).unwrap_or(".");
        let (r, a) = if n.kind == Kind::Snp {
            ((n.refb as char).to_string(), (n.alt as char).to_string())
        } else {
            (".".into(), ".".into())
        };
        let go = n.gen_off.map(|g| g.to_string()).unwrap_or_else(|| ".".into());
        writeln!(
            w,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            n.id,
            n.kind.name(),
            refs.names[n.contig],
            n.ref_pos + 1,
            n.len,
            parent,
            n.copies,
            r,
            a,
            go
        )?;
    }
    Ok(())
}

/// One multi-sample VCF: the reference is `sets[0]` (the unmodified input; its first haplotype when there are several)
/// and every other product is a sample with one phased genotype value per haplotype.
/// Alleles are real sequence (ins/del anchored on the preceding base, or the following one at the first base of a contig). A top-level variant is one row whose ALTs
/// are the distinct sequences the products carry there (so a parent with children is multiallelic, as in pggb/vg).
/// A child with a reference coordinate also gets its own row (`LV`, `PS`) in its parent's unmodified frame; a child
/// inside inserted sequence has no coordinate and only appears inside its parent's alleles. Sites no product carries are skipped.
/// Ins, del and (away from the contig start) dup/cnv are written against the base before them; a nested ins/del at the
/// contig start has none, so it uses the base after.
fn anchored(n: &crate::plan::Node) -> bool {
    matches!(n.kind, Kind::Ins | Kind::Del) || (matches!(n.kind, Kind::Dup | Kind::Cnv) && n.ref_pos > 0)
}

pub fn write_vcf(w: &mut impl Write, plan: &Plan, refs: &Reference, sets: &[OutSet]) -> Result<()> {
    let samples = &sets[1..];
    let ref_name = &sets[0].name;
    // The reference is one haplotype: the only one when haploid, else the first. Every variant is written on that
    // haplotype's copy of its contig, and a sample's haplotypes are phased genotype fields (`0|1`).
    let haps: Vec<usize> = refs.haps.iter().copied().collect::<std::collections::BTreeSet<_>>().into_iter().collect();
    let ref_hap = haps[0];
    let ref_idx = |c: usize| refs.haps.iter().zip(&refs.contigs).position(|(&h, n)| h == ref_hap && *n == refs.contigs[c]);
    for (c, name) in refs.contigs.iter().enumerate() {
        if ref_idx(c).is_none() {
            anyhow::bail!("the VCF is written against haplotype {ref_hap}, which has no contig '{name}'");
        }
    }
    // above ploidy 1 the reference haplotype is the haploid sample `product_0000_ref`, as in the pggb/cactus inputs
    let chrom = |c: usize| if haps.len() > 1 { format!("{ref_name}_ref#0#{}", refs.contigs[c]) } else { format!("{ref_name}#{ref_hap}#{}", refs.contigs[c]) };
    writeln!(w, "##fileformat=VCFv4.2")?;
    for (c, s) in refs.seqs.iter().enumerate().filter(|(c, _)| refs.haps[*c] == ref_hap) {
        writeln!(w, "##contig=<ID={},length={}>", chrom(c), s.len())?;
    }
    for (id, num, ty, d) in [
        ("AC", "A", "Integer", "Alternate allele count in called genotypes"),
        ("AF", "A", "Float", "Alternate allele frequency"),
        ("AN", "1", "Integer", "Total alleles in called genotypes"),
        ("NS", "1", "Integer", "Samples with data"),
        ("LV", "1", "Integer", "Nesting level (0=top level)"),
        ("PS", "1", "String", "ID of the parent variant"),
        ("SVTYPE", "1", "String", "mangle variant type"),
        ("SVLEN", "1", "Integer", "Variant length (negative for deletions)"),
        ("END", "1", "Integer", "End in the reference"),
        ("CN", "1", "Integer", "Total copy number of the region"),
    ] {
        writeln!(w, "##INFO=<ID={id},Number={num},Type={ty},Description=\"{d}\">")?;
    }
    writeln!(w, "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">")?;
    write!(w, "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT")?;
    for s in samples {
        write!(w, "\t{}", s.name)?;
    }
    writeln!(w)?;

    let up = |v: Vec<u8>| String::from_utf8_lossy(&v).to_ascii_uppercase();
    let mut rows: Vec<(usize, usize, usize)> = (0..plan.nodes.len())
        .filter(|&i| plan.nodes[i].gen_off.is_none())
        .map(|i| {
            let n = &plan.nodes[i];
            (ref_idx(n.contig).unwrap(), if anchored(n) { n.ref_pos.max(1) } else { n.ref_pos + 1 }, i)
        })
        .collect();
    rows.sort();
    for (_, pos, i) in rows {
        let n = &plan.nodes[i];
        let contig = n.contig;
        let seq = &refs.seqs[contig];
        // an ins/del at the first base of a contig (only possible for a nested one) has no base before it: anchor on the base after
        let post = anchored(n) && n.ref_pos == 0;
        let anchor: Vec<u8> = match (anchored(n), post) {
            (false, _) => Vec::new(),
            (true, false) => vec![seq[n.ref_pos - 1]],
            (true, true) => match seq.get(n.span()) {
                Some(&b) => vec![b],
                None => continue, // deletes the whole contig: nothing to anchor on
            },
        };
        let with_anchor = |body: &[u8]| up(if post { [body, anchor.as_slice()].concat() } else { [anchor.as_slice(), body].concat() });
        let span = &seq[n.ref_pos..n.ref_pos + n.span()];
        let mut ref_allele = with_anchor(span);
        let mut alts: Vec<String> = Vec::new();
        let mut gts: Vec<usize> = samples
            .iter()
            .map(|s| {
                if !s.active[i] {
                    return 0;
                }
                let a = with_anchor(&apply::realise(plan, refs, &s.active, i));
                if a == ref_allele {
                    return 0;
                }
                1 + alts.iter().position(|x| *x == a).unwrap_or_else(|| {
                    alts.push(a);
                    alts.len() - 1
                })
            })
            .collect();
        // dup/cnv: the region is repeated in place, so right-trim what REF and every ALT share (never the anchor);
        // an untouched repeat then reads as an insertion of the extra copies after the anchor, as pggb/vg report it.
        if matches!(n.kind, Kind::Dup | Kind::Cnv) && !alts.is_empty() {
            let r = ref_allele.as_bytes();
            let k = alts
                .iter()
                .map(|a| r.iter().rev().zip(a.bytes().rev()).take_while(|(x, y)| *x == y).count().min(r.len() - 1).min(a.len() - 1))
                .min()
                .unwrap_or(0);
            ref_allele.truncate(ref_allele.len() - k);
            alts.iter_mut().for_each(|a| a.truncate(a.len() - k));
            // trimming can make two alleles identical
            let mut uniq: Vec<String> = Vec::new();
            let map: Vec<usize> = alts.iter().map(|a| 1 + uniq.iter().position(|x| x == a).unwrap_or_else(|| { uniq.push(a.clone()); uniq.len() - 1 })).collect();
            gts.iter_mut().for_each(|g| if *g > 0 { *g = map[*g - 1] });
            alts = uniq;
        }
        if alts.is_empty() {
            continue;
        }
        // phased: a variant sits on one haplotype, every other haplotype of the sample carries the reference allele
        let an = gts.len() * haps.len();
        let ac: Vec<usize> = (1..=alts.len()).map(|k| gts.iter().filter(|&&g| g == k).count()).collect();
        let af: Vec<String> = ac
            .iter()
            .map(|&c| format!("{:.6}", c as f64 / an as f64).trim_end_matches('0').trim_end_matches('.').to_string())
            .collect();
        let j = |v: Vec<String>| v.join(",");
        let mut info = vec![
            format!("AC={}", j(ac.iter().map(|c| c.to_string()).collect())),
            format!("AF={}", j(af)),
            format!("AN={an}"),
            format!("NS={}", gts.len()),
            format!("LV={}", plan.with_ancestors(i).len() - 1),
        ];
        if let Some(p) = n.parent {
            info.push(format!("PS={}", plan.nodes[p].id));
        }
        info.push(format!("SVTYPE={}", n.kind.name().to_ascii_uppercase()));
        if n.kind != Kind::Snp {
            let svlen = match n.kind {
                Kind::Del => -(n.len as i64),
                Kind::Dup | Kind::Cnv => (n.len * (n.copies - 1)) as i64, // bases added
                _ => n.len as i64,
            };
            info.push(format!("SVLEN={svlen}"));
            info.push(format!("END={}", match n.kind { Kind::Ins => pos, Kind::Del => pos + n.len, _ if anchored(n) => pos + n.len, _ => pos + n.len - 1 }));
        }
        if matches!(n.kind, Kind::Dup | Kind::Cnv) {
            info.push(format!("CN={}", n.copies));
        }
        write!(w, "{}\t{}\t{}\t{}\t{}\t.\t.\t{}\tGT", chrom(contig), pos, n.id, ref_allele, alts.join(","), info.join(";"))?;
        for g in gts {
            let field: Vec<String> = haps.iter().map(|&h| if h == refs.haps[contig] { g } else { 0 }.to_string()).collect();
            write!(w, "\t{}", field.join("|"))?;
        }
        writeln!(w)?;
    }
    Ok(())
}

/// BED6 (+ type, parent) of every planned variant in ORIGINAL reference coordinates, 0-based half-open.
/// Insertions are zero-length (start == end). Variants inside inserted sequence have no reference
/// coordinate and are omitted. A nested variant is reported in its parent's unmodified frame.
pub fn write_bed(w: &mut impl Write, plan: &Plan, refs: &Reference) -> Result<()> {
    let mut rows: Vec<(usize, usize, usize)> = (0..plan.nodes.len())
        .filter(|&i| plan.nodes[i].gen_off.is_none())
        .map(|i| (plan.nodes[i].contig, plan.nodes[i].ref_pos, i))
        .collect();
    rows.sort();
    for (c, start, i) in rows {
        let n = &plan.nodes[i];
        let end = start + n.span();
        let parent = n.parent.map(|p| plan.nodes[p].id.as_str()).unwrap_or(".");
        writeln!(w, "{}\t{}\t{}\t{}\t0\t.\t{}\t{}", refs.names[c], start, end, n.id, n.kind.name(), parent)?;
    }
    Ok(())
}

/// Most variants per product for which `products.tsv` lists ids; if any product has more, every row uses ranges.
const MAX_LISTED_IDS: usize = 20;

/// 1-based catalogue positions as ranges: `[1,2,3,7,9,10]` -> `1-3,7,9-10`.
fn ranges(pos: &[usize]) -> String {
    let mut out: Vec<String> = Vec::new();
    let mut i = 0;
    while i < pos.len() {
        let mut j = i;
        while j + 1 < pos.len() && pos[j + 1] == pos[j] + 1 {
            j += 1;
        }
        out.push(if j == i { pos[i].to_string() } else { format!("{}-{}", pos[i], pos[j]) });
        i = j + 1;
    }
    out.join(",")
}

/// Which variants each product contains. Ids when every product has at most `MAX_LISTED_IDS` variants,
/// otherwise 1-based row numbers of `resolved_catalogue.tsv` as ranges (a ladder stays one range per row).
pub fn write_products(w: &mut impl Write, plan: &Plan, refs: &Reference, sets: &[OutSet]) -> Result<()> {
    let by_id = sets.iter().all(|s| s.active.iter().filter(|&&a| a).count() <= MAX_LISTED_IDS);
    writeln!(w, "product\tn_variants\tlength\t{}", if by_id { "variants" } else { "variant_rows" })?;
    for s in sets {
        let rows: Vec<usize> = s.active.iter().enumerate().filter(|(_, a)| **a).map(|(i, _)| i + 1).collect();
        let list = match (rows.is_empty(), by_id) {
            (true, _) => ".".to_string(),
            (false, true) => rows.iter().map(|&r| plan.nodes[r - 1].id.as_str()).collect::<Vec<_>>().join(","),
            (false, false) => ranges(&rows),
        };
        let len: usize = (0..refs.names.len()).map(|c| contig_len(plan, refs, &s.active, c)).sum();
        writeln!(w, "{}\t{}\t{}\t{}", s.name, rows.len(), len, list)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::ranges;

    #[test]
    fn ranges_compress_runs() {
        assert_eq!(ranges(&[1, 2, 3, 7, 9, 10]), "1-3,7,9-10");
        assert_eq!(ranges(&[5]), "5");
    }
}
