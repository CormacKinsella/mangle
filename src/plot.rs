//! Dotplots: one sequence set on x, another on y, each a list of contigs laid end to end.
//!
//! All-vs-all panelling falls out of this: every contig of x against every contig of y is one panel of a single
//! matrix, with the contig boundaries marked on the axes. Origin is bottom-left on both axes, so same-strand
//! matches run bottom-left to top-right and reverse-complement matches run top-left to bottom-right.
//!
//! Matching: every k-mer of x goes into a sorted index keyed by its canonical form (the smaller of the k-mer and its
//! reverse complement, 2 bits per base). Each k-mer of y is looked up; equal strands give a forward hit, opposite
//! strands a reverse-complement hit. K-mers with a non-ACGT base are skipped, and k-mers seen more than `max_occ`
//! times in x are ignored (low-complexity repeats). Hits are counted into two flat `u32` matrices (forward, reverse)
//! at a common bp-per-pixel scale, then drawn as density. Everything is deterministic.

use anyhow::{Context, Result, bail};
use std::fmt::Write as _;

/// A named sequence.
pub type Contig<'a> = (&'a str, &'a [u8]);

/// Longest sequence set (bp) that can be plotted; the k-mer index costs 16 bytes per base.
pub const MAX_PLOT_BP: usize = 100_000_000;

const FWD: [u8; 3] = [0x00, 0x72, 0xB2]; // blue (colour-blind safe pair)
const REV: [u8; 3] = [0xD5, 0x5E, 0x00]; // vermillion

#[derive(Clone, Debug)]
pub struct Options {
    /// K-mer length (1..=31). `None` picks one from the sequence lengths.
    pub k: Option<usize>,
    /// Pixels along the longer axis (never more than one pixel per bp).
    pub size: usize,
    /// K-mers occurring more often than this in x are skipped. Above the 500-copy CNV limit, so CNVs stay visible.
    pub max_occ: usize,
    /// Optional spans shaded on the x axis, e.g. the variants of `variants.bed`: (global start, global end, index of the
    /// contig they are on). Each bar covers only the y rows of the same-index contig of y, i.e. the panel row of that contig.
    pub x_marks: Vec<(usize, usize, usize)>,
}

impl Default for Options {
    fn default() -> Self {
        Options { k: None, size: 1000, max_occ: 1000, x_marks: Vec::new() }
    }
}

/// Counts of k-mer hits per pixel, with the layout needed to draw them.
#[derive(Debug)]
pub struct Plot {
    pub w: usize,
    pub h: usize,
    /// bp per pixel (both axes).
    pub scale: f64,
    pub k: usize,
    /// Row-major, `h` rows, row 0 = bottom (y origin). Same-strand hits.
    pub fwd: Vec<u32>,
    /// Same layout; reverse-complement hits.
    pub rev: Vec<u32>,
    /// (name, start, length) of each contig along x and y.
    pub xs: Vec<(String, usize, usize)>,
    pub ys: Vec<(String, usize, usize)>,
    x_marks: Vec<(usize, usize, usize)>,
}

fn code(b: u8) -> Option<u64> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' | b'U' | b'u' => Some(3),
        _ => None,
    }
}

/// Calls `f(start, canonical, reverse_strand)` for every k-mer of `seq` free of non-ACGT bases.
fn kmers(seq: &[u8], k: usize, mut f: impl FnMut(usize, u64, bool)) {
    let mask = (1u64 << (2 * k)) - 1;
    let (mut fw, mut rc, mut valid) = (0u64, 0u64, 0usize);
    for (i, &b) in seq.iter().enumerate() {
        let Some(c) = code(b) else {
            valid = 0;
            continue;
        };
        fw = ((fw << 2) | c) & mask;
        rc = (rc >> 2) | ((3 - c) << (2 * (k - 1)));
        valid += 1;
        if valid >= k {
            // a palindromic k-mer (fw == rc) counts as forward
            f(i + 1 - k, fw.min(rc), rc < fw);
        }
    }
}

fn layout(set: &[Contig]) -> Vec<(String, usize, usize)> {
    let mut at = 0;
    set.iter()
        .map(|(n, s)| {
            let r = (n.to_string(), at, s.len());
            at += s.len();
            r
        })
        .collect()
}

/// Total length of a set, or an error if it is too long to plot.
pub fn check_len(total: usize, what: &str) -> Result<()> {
    if total > MAX_PLOT_BP {
        bail!("{what} is {total} bp; plotting is limited to {MAX_PLOT_BP} bp per axis (whole large genomes are not supported)");
    }
    Ok(())
}

/// K-mer length when none is given: long enough that chance matches are well under 1% of the signal.
fn auto_k(longest: usize) -> usize {
    let log4 = (longest.max(2) as f64).log2() / 2.0;
    (log4.ceil() as usize + 4).clamp(10, 24)
}

/// Compare `x` (horizontal) with `y` (vertical).
pub fn compute(x: &[Contig], y: &[Contig], opts: &Options) -> Result<Plot> {
    let (xs, ys) = (layout(x), layout(y));
    let total = |l: &[(String, usize, usize)]| l.last().map_or(0, |c| c.1 + c.2);
    let (lx, ly) = (total(&xs), total(&ys));
    if lx == 0 || ly == 0 {
        bail!("nothing to plot: a sequence set is empty");
    }
    check_len(lx, "the x sequences")?;
    check_len(ly, "the y sequences")?;
    let k = opts.k.unwrap_or_else(|| auto_k(lx.max(ly)));
    if !(1..=31).contains(&k) {
        bail!("plot k-mer length must be between 1 and 31");
    }
    if opts.size == 0 {
        bail!("plot size must be at least 1 pixel");
    }
    // index of x: (canonical k-mer, position with the strand in the top bit), sorted so lookups are binary searches
    const STRAND: u32 = 1 << 31;
    let mut index: Vec<(u64, u32)> = Vec::with_capacity(lx);
    for ((_, s), (_, start, _)) in x.iter().zip(&xs) {
        kmers(s, k, |p, c, rev| index.push((c, (start + p) as u32 | if rev { STRAND } else { 0 })));
    }
    index.sort_unstable();

    let scale = (lx.max(ly) as f64 / opts.size as f64).max(1.0);
    let (w, h) = ((lx as f64 / scale).ceil() as usize, (ly as f64 / scale).ceil() as usize);
    let (mut fwd, mut rev) = (vec![0u32; w * h], vec![0u32; w * h]);
    let half = k / 2; // hits are placed at the k-mer midpoint, which is the same point on both strands
    let bin = |v: usize, n: usize| (((v + half) as f64 / scale) as usize).min(n - 1);
    for ((_, s), (_, start, _)) in y.iter().zip(&ys) {
        kmers(s, k, |p, c, rev_y| {
            let lo = index.partition_point(|e| e.0 < c);
            let n = index[lo..].partition_point(|e| e.0 == c);
            if n == 0 || n > opts.max_occ {
                return;
            }
            let row = bin(start + p, h) * w;
            for &(_, v) in &index[lo..lo + n] {
                let m = if (v & STRAND != 0) == rev_y { &mut fwd } else { &mut rev };
                m[row + bin((v & !STRAND) as usize, w)] += 1;
            }
        });
    }
    Ok(Plot { w, h, scale, k, fwd, rev, xs, ys, x_marks: opts.x_marks.clone() })
}

impl Plot {
    /// The pixel column/row (from the bottom) holding global coordinate `v`.
    fn px(&self, v: usize) -> f64 {
        v as f64 / self.scale
    }

    /// RGB raster, top row first (so the y origin is at the bottom), white background. Forward and
    /// reverse-complement density use different colours; where both hit one pixel the stronger wins (ties: forward).
    pub fn rgb(&self) -> Vec<u8> {
        let max = self.fwd.iter().chain(&self.rev).copied().max().unwrap_or(0).max(1);
        let norm = (1.0 + max as f64).ln();
        let mut img = vec![255u8; self.w * self.h * 3];
        let mut hits = Vec::new();
        for r in 0..self.h {
            let top = self.h - 1 - r;
            for c in 0..self.w {
                let (f, v) = (self.fwd[r * self.w + c], self.rev[r * self.w + c]);
                if f == 0 && v == 0 {
                    continue;
                }
                let (n, col) = if f >= v { (f, FWD) } else { (v, REV) };
                let t = 0.35 + 0.65 * (1.0 + n as f64).ln() / norm;
                let shade = col.map(|ch| (255.0 - t * (255.0 - ch as f64)).round() as u8);
                img[(top * self.w + c) * 3..][..3].copy_from_slice(&shade);
                hits.push((top, c, shade));
            }
        }
        // thicken: a hit also paints all 8 neighbours if still blank, so thin diagonals stay visible
        for (r, c, shade) in hits {
            for (dr, dc) in [(-1i64, -1i64), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)] {
                let (rr, cc) = (r as i64 + dr, c as i64 + dc);
                if (0..self.h as i64).contains(&rr) && (0..self.w as i64).contains(&cc) {
                    let at = (rr as usize * self.w + cc as usize) * 3;
                    if img[at..at + 3] == [255, 255, 255] {
                        img[at..at + 3].copy_from_slice(&shade);
                    }
                }
            }
        }
        img
    }

    /// PNG of the density image, for embedding in the SVG.
    fn png(&self) -> Result<Vec<u8>> {
        let mut out = Vec::new();
        let mut enc = png::Encoder::new(&mut out, self.w as u32, self.h as u32);
        enc.set_color(png::ColorType::Rgb);
        enc.set_depth(png::BitDepth::Eight);
        enc.write_header().and_then(|mut w| w.write_image_data(&self.rgb())).context("encoding PNG")?;
        Ok(out)
    }

    /// SVG with axes, contig boundaries and labels, and the density raster embedded as a PNG.
    pub fn svg(&self, xname: &str, yname: &str) -> Result<String> {
        const PAD: f64 = 16.0;
        const BAND: f64 = 34.0; // contig label band beside each axis
        let z = (800 / self.w.max(self.h)).max(1) as f64; // integer upscaling of small rasters
        let (pw, ph) = (self.w as f64 * z, self.h as f64 * z);
        let (left, top) = (PAD + 30.0 + 84.0 + BAND, 64.0);
        let (width, height) = (left + pw + PAD, top + ph + BAND + 60.0 + PAD);
        let (bottom, right) = (top + ph, left + pw);
        let xpos = |v: usize| left + self.px(v) * z;
        let ypos = |v: usize| bottom - self.px(v) * z;
        let mut s = String::new();
        let _ = write!(
            s,
            "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{width}\" height=\"{height}\" viewBox=\"0 0 {width} {height}\" \
             font-family=\"sans-serif\" font-size=\"22\" fill=\"#111\">\n<rect width=\"100%\" height=\"100%\" fill=\"#fff\"/>\n"
        );
        let b64 = base64(&self.png()?);
        let _ = writeln!(
            s,
            "<image x=\"{left}\" y=\"{top}\" width=\"{pw}\" height=\"{ph}\" preserveAspectRatio=\"none\" style=\"image-rendering:pixelated\" href=\"data:image/png;base64,{b64}\"/>"
        );
        for &(a, b, ci) in &self.x_marks {
            let Some(&(_, ys, yl)) = self.ys.get(ci) else { continue };
            let (x0, x1) = (xpos(a), xpos(b).max(xpos(a) + 1.0));
            let (y1, y0) = (ypos(ys), ypos(ys + yl)); // lower and upper edge (SVG y) of that contig's rows
            let _ = writeln!(s, "<rect x=\"{x0:.2}\" y=\"{y0:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"#888\" opacity=\"0.2\"/>", x1 - x0, y1 - y0);
        }
        let _ = writeln!(s, "<rect x=\"{left}\" y=\"{top}\" width=\"{pw}\" height=\"{ph}\" fill=\"none\" stroke=\"#222\" stroke-width=\"3.5\"/>");
        // contig boundaries: dashed across the panels, solid through the label bands
        for &(_, st, _) in self.xs.iter().skip(1) {
            let x = xpos(st);
            let _ = writeln!(s, "<line x1=\"{x:.2}\" y1=\"{top}\" x2=\"{x:.2}\" y2=\"{bottom}\" stroke=\"#777\" stroke-width=\"2.5\" stroke-dasharray=\"6 4\"/>");
        }
        for &(_, st, _) in self.ys.iter().skip(1) {
            let y = ypos(st);
            let _ = writeln!(s, "<line x1=\"{left}\" y1=\"{y:.2}\" x2=\"{right}\" y2=\"{y:.2}\" stroke=\"#777\" stroke-width=\"2.5\" stroke-dasharray=\"6 4\"/>");
        }
        for (i, (name, st, len)) in self.xs.iter().enumerate() {
            let (x0, x1) = (xpos(*st), xpos(st + len));
            let _ = writeln!(s, "<line x1=\"{x0:.2}\" y1=\"{bottom}\" x2=\"{x0:.2}\" y2=\"{:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", bottom + BAND);
            if i + 1 == self.xs.len() {
                let _ = writeln!(s, "<line x1=\"{x1:.2}\" y1=\"{bottom}\" x2=\"{x1:.2}\" y2=\"{:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", bottom + BAND);
            }
            if let Some(t) = short_label(name, i, x1 - x0) {
                let _ = writeln!(s, "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\">{}</text>", (x0 + x1) / 2.0, bottom + BAND - 11.0, esc(&t));
            }
        }
        for (i, (name, st, len)) in self.ys.iter().enumerate() {
            let (y0, y1) = (ypos(*st), ypos(st + len)); // y0 is the lower edge
            let _ = writeln!(s, "<line x1=\"{left}\" y1=\"{y0:.2}\" x2=\"{:.2}\" y2=\"{y0:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", left - BAND);
            if i + 1 == self.ys.len() {
                let _ = writeln!(s, "<line x1=\"{left}\" y1=\"{y1:.2}\" x2=\"{:.2}\" y2=\"{y1:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", left - BAND);
            }
            if let Some(t) = short_label(name, i, y0 - y1) {
                let (cx, cy) = (left - 10.0, (y0 + y1) / 2.0);
                let _ = writeln!(s, "<text transform=\"translate({cx:.2} {cy:.2}) rotate(-90)\" text-anchor=\"middle\">{}</text>", esc(&t));
            }
        }
        // ticks (inside the panel) and labels, in bp along the concatenated contigs
        let total = |l: &[(String, usize, usize)]| l.last().map_or(0, |c| c.1 + c.2);
        let (tx, ty) = (nice_step(total(&self.xs), pw), nice_step(total(&self.ys), ph));
        for v in (0..=total(&self.xs)).step_by(tx) {
            let x = xpos(v);
            let _ = writeln!(s, "<line x1=\"{x:.2}\" y1=\"{bottom}\" x2=\"{x:.2}\" y2=\"{:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", bottom - 7.0);
            let _ = writeln!(s, "<text x=\"{x:.2}\" y=\"{:.2}\" text-anchor=\"middle\">{}</text>", bottom + BAND + 23.0, fmt_bp(v, tx));
        }
        for v in (0..=total(&self.ys)).step_by(ty) {
            let y = ypos(v);
            let _ = writeln!(s, "<line x1=\"{left}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"#222\" stroke-width=\"3\"/>", left + 7.0);
            let _ = writeln!(s, "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"end\">{}</text>", left - BAND - 8.0, y + 8.0, fmt_bp(v, ty));
        }
        let _ = writeln!(s, "<text x=\"{:.2}\" y=\"{:.2}\" text-anchor=\"middle\" font-size=\"26\">{}</text>", left + pw / 2.0, height - PAD, esc(xname));
        let _ = writeln!(s, "<text transform=\"translate({:.2} {:.2}) rotate(-90)\" text-anchor=\"middle\" font-size=\"26\">{}</text>", PAD + 12.0, top + ph / 2.0, esc(yname));
        // legend
        let _ = writeln!(s, "<rect x=\"{left}\" y=\"21\" width=\"18\" height=\"18\" fill=\"#{}\"/><text x=\"{}\" y=\"36\">same strand</text>", hex(FWD), left + 26.0);
        let _ = writeln!(s, "<rect x=\"{}\" y=\"21\" width=\"18\" height=\"18\" fill=\"#{}\"/><text x=\"{}\" y=\"36\">reverse complement</text>", left + 190.0, hex(REV), left + 216.0);
        let _ = writeln!(s, "<text x=\"{right}\" y=\"36\" text-anchor=\"end\" fill=\"#555\" font-size=\"18\">k={} · 1 px = {:.3} bp</text>", self.k, self.scale);
        s.push_str("</svg>\n");
        Ok(s)
    }
}

fn hex(c: [u8; 3]) -> String {
    format!("{:02X}{:02X}{:02X}", c[0], c[1], c[2])
}

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

/// Contig label that fits in `px` pixels, or `None`. Tries the full name, then its last `#` field (the PanSN contig),
/// then that without a leading `chr`, then a truncation ending in `…` (4+ characters), then the 1-based contig number.
fn short_label(name: &str, idx: usize, px: f64) -> Option<String> {
    let max = ((px - 6.0) / 9.5).floor().max(0.0) as usize;
    let last = name.rsplit('#').next().unwrap_or(name);
    let bare = ["chr", "Chr", "CHR"].iter().find_map(|p| last.strip_prefix(p)).filter(|b| !b.is_empty()).unwrap_or(last);
    for cand in [name, last, bare] {
        if cand.chars().count() <= max {
            return Some(cand.to_string());
        }
    }
    if max >= 4 {
        return Some(bare.chars().take(max - 1).collect::<String>() + "…");
    }
    let n = (idx + 1).to_string();
    (n.len() <= max).then_some(n)
}

/// 1/2/5 x 10^n step giving about six ticks over `total` bp (and not denser than one per 60 px).
fn nice_step(total: usize, px: f64) -> usize {
    let want = (total as f64 / (px / 60.0).clamp(1.0, 8.0)).max(1.0);
    let mag = 10f64.powf(want.log10().floor());
    let m = want / mag;
    let f = if m <= 1.0 { 1.0 } else if m <= 2.0 { 2.0 } else if m <= 5.0 { 5.0 } else { 10.0 };
    ((f * mag) as usize).max(1)
}

fn fmt_bp(v: usize, step: usize) -> String {
    if v == 0 {
        return "0".into();
    }
    let (d, unit) = if step >= 1_000_000 { (1e6, "M") } else if step >= 1000 { (1e3, "k") } else { (1.0, "") };
    let s = format!("{:.3}", v as f64 / d);
    let s = if unit.is_empty() { s.split('.').next().unwrap().to_string() } else { s.trim_end_matches('0').trim_end_matches('.').to_string() };
    format!("{s}{unit}")
}

fn base64(data: &[u8]) -> String {
    const T: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(data.len().div_ceil(3) * 4);
    for c in data.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            out.push(if i <= c.len() { T[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    out
}
