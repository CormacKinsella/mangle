//! Realising a subset of the plan as sequence.
//!
//! A node is realised recursively: take its input region, replace each active child's span with that
//! child's realised output, then apply the node's own operation to the result. So a SNP inside an
//! inversion is applied first and then reverse-complemented with the rest of the inversion.
//!
//! Nested-semantics choices (documented in the README):
//! * child of `inv`: realised before the inversion, so it appears reverse-complemented;
//! * child of `dup`/`cnv`: lands in ONE extra copy (the last); the other copies stay pristine;
//! * child of `ins`: placed inside the generated inserted sequence;
//! * children of `snp`/`del` are rejected at parse time.

use crate::io::Reference;
use crate::plan::{Plan, Src};
use crate::spec::Kind;
use anyhow::Result;
use std::borrow::Cow;

pub fn complement(b: u8) -> u8 {
    let c = match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        other => other, // N, S, W and anything unknown are self-complementary / left as-is
    };
    if b.is_ascii_lowercase() { c.to_ascii_lowercase() } else { c }
}

pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

fn frame<'a>(plan: &'a Plan, refs: &'a Reference, n: usize) -> &'a [u8] {
    let node = &plan.nodes[n];
    match node.src {
        Src::Ref { contig, start } => &refs.seqs[contig][start..start + node.len],
        Src::Gen { node: g, off } => &plan.nodes[g].gen_seq[off..off + node.len],
    }
}

pub fn realise(plan: &Plan, refs: &Reference, active: &[bool], n: usize) -> Vec<u8> {
    let node = &plan.nodes[n];
    let f = frame(plan, refs, n);

    // Snp and Del never have children and ignore their region, so skip building it
    match node.kind {
        Kind::Snp => return vec![node.alt],
        Kind::Del => return Vec::new(),
        _ => {}
    }
    let mut kids: Vec<usize> = node.children.iter().copied().filter(|&c| active[c]).collect();
    kids.sort_by_key(|&c| (plan.nodes[c].off, plan.nodes[c].span()));
    let inner: Cow<[u8]> = if kids.is_empty() {
        Cow::Borrowed(f)
    } else {
        let mut v = Vec::with_capacity(f.len());
        let mut cur = 0;
        for &c in &kids {
            let ch = &plan.nodes[c];
            v.extend_from_slice(&f[cur..ch.off]);
            v.extend_from_slice(&realise(plan, refs, active, c));
            cur = ch.off + ch.span();
        }
        v.extend_from_slice(&f[cur..]);
        Cow::Owned(v)
    };

    match node.kind {
        Kind::Snp | Kind::Del => unreachable!("returned above"),
        Kind::Ins => inner.into_owned(),
        Kind::Inv => revcomp(&inner),
        Kind::Dup | Kind::Cnv => {
            let mut out = Vec::with_capacity(f.len() * node.copies);
            for _ in 0..node.copies - 1 {
                out.extend_from_slice(f);
            }
            out.extend_from_slice(&inner);
            out
        }
    }
}

/// Length of what [`realise`] would produce for node `n`, computed without building the sequence.
/// Saturates instead of overflowing, so absurd inputs give a huge number rather than a panic.
pub fn realised_len(plan: &Plan, active: &[bool], n: usize) -> usize {
    let node = &plan.nodes[n];
    let mut inner = node.len;
    for &c in node.children.iter().filter(|&&c| active[c]) {
        // a child replaces `span` bases of the parent's region with its own output
        inner = inner.saturating_sub(plan.nodes[c].span()).saturating_add(realised_len(plan, active, c));
    }
    match node.kind {
        Kind::Snp => 1,
        Kind::Del => 0,
        Kind::Ins | Kind::Inv => inner,
        Kind::Dup | Kind::Cnv => node.len.saturating_mul(node.copies - 1).saturating_add(inner),
    }
}

/// Length of one contig of the output defined by `active` (see [`render_contig`]).
pub fn contig_len(plan: &Plan, refs: &Reference, active: &[bool], contig: usize) -> usize {
    let mut len = refs.seqs[contig].len();
    for i in (0..plan.nodes.len()).filter(|&i| active[i] && plan.nodes[i].parent.is_none() && plan.nodes[i].contig == contig) {
        len = len.saturating_sub(plan.nodes[i].span()).saturating_add(realised_len(plan, active, i));
    }
    len
}

/// Stream one contig of the output defined by `active`, without materialising the whole contig.
pub fn render_contig(plan: &Plan, refs: &Reference, active: &[bool], contig: usize, emit: &mut dyn FnMut(&[u8]) -> Result<()>) -> Result<()> {
    let seq = &refs.seqs[contig];
    let mut top: Vec<usize> = (0..plan.nodes.len())
        .filter(|&i| active[i] && plan.nodes[i].parent.is_none() && plan.nodes[i].contig == contig)
        .collect();
    top.sort_by_key(|&i| plan.nodes[i].off);
    let mut cur = 0;
    for i in top {
        let n = &plan.nodes[i];
        emit(&seq[cur..n.off])?;
        emit(&realise(plan, refs, active, i))?;
        cur = n.off + n.span();
    }
    emit(&seq[cur..])
}

pub fn render_contig_vec(plan: &Plan, refs: &Reference, active: &[bool], contig: usize) -> Vec<u8> {
    let mut v = Vec::new();
    render_contig(plan, refs, active, contig, &mut |b| {
        v.extend_from_slice(b);
        Ok(())
    })
    .expect("writing to a Vec cannot fail");
    v
}
