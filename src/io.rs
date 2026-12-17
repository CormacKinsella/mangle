//! FASTA reading and (multi-target, line-wrapped) writing.

use anyhow::{Context, Result, bail};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Whole reference held in memory (case preserved). Outputs are streamed, so peak memory is
/// roughly one copy of the input plus the largest single variant region.
#[derive(Clone, Debug, Default)]
pub struct Reference {
    /// Record names used in truth files (BED, catalogue, VCF); see [`Reference::assign_haplotypes`].
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    /// Haplotype number written in each output header (`product#HAP#contig`). All 0 for ploidy 1.
    pub haps: Vec<usize>,
    /// Contig field written in each output header.
    pub contigs: Vec<String>,
    /// md5 of the input file's exact bytes, hashed while reading (empty if built with `from_pairs`).
    pub input_md5: String,
}

impl Reference {
    pub fn from_pairs(pairs: &[(&str, &str)]) -> Reference {
        Reference {
            names: pairs.iter().map(|p| p.0.to_string()).collect(),
            seqs: pairs.iter().map(|p| p.1.as_bytes().to_vec()).collect(),
            haps: vec![0; pairs.len()],
            contigs: pairs.iter().map(|p| p.0.to_string()).collect(),
            input_md5: String::new(),
        }
    }

    /// Settles ploidy and gives every record a haplotype number and contig name. Returns the ploidy.
    ///
    /// * Plain names (`chr1`): the input is cloned `ploidy` times (default 1), so a variant can land on any haplotype.
    /// * PanSN names (`sample#hap#contig`): ploidy is the number of distinct haplotypes in the headers; `--ploidy`
    ///   must agree if given. Haplotypes are renumbered 1..P (the Cactus convention); a single one is written as 0.
    ///
    /// Each record is one haplotype of one contig, and a variant is placed on one record, so it is on one haplotype (het).
    pub fn assign_haplotypes(&mut self, ploidy: Option<usize>) -> Result<usize> {
        let mut parsed: Vec<Option<(String, u64, String)>> = Vec::new();
        for n in &self.names {
            parsed.push(if n.contains('#') {
                let f: Vec<&str> = n.split('#').collect();
                if f.len() != 3 || f.iter().any(|x| x.is_empty()) {
                    bail!("'{n}' is not a valid PanSN name; expected sample#haplotype#contig");
                }
                let h = f[1].parse::<u64>().map_err(|_| anyhow::anyhow!("'{n}': the haplotype field '{}' must be a whole number", f[1]))?;
                Some((f[0].to_string(), h, f[2].to_string()))
            } else {
                None
            });
        }
        let n_pan = parsed.iter().flatten().count();
        if n_pan != 0 && n_pan != parsed.len() {
            bail!("the input mixes PanSN names (sample#haplotype#contig) with plain names; use one style");
        }
        if n_pan == 0 {
            let mut seen = std::collections::HashSet::new();
            if let Some(d) = self.names.iter().find(|n| !seen.insert(*n)) {
                bail!("input contig name '{d}' appears more than once; rename the input contigs");
            }
            let p = ploidy.unwrap_or(1);
            if p == 1 {
                self.haps = vec![0; self.names.len()];
                self.contigs = self.names.clone();
                return Ok(1);
            }
            let (names, seqs) = (std::mem::take(&mut self.names), std::mem::take(&mut self.seqs));
            (self.haps, self.contigs) = (Vec::new(), Vec::new());
            for h in 1..=p {
                for (n, s) in names.iter().zip(&seqs) {
                    self.names.push(format!("{n}_hap{h}"));
                    self.seqs.push(s.clone());
                    self.haps.push(h);
                    self.contigs.push(n.clone());
                }
            }
            return Ok(p);
        }
        let recs: Vec<&(String, u64, String)> = parsed.iter().flatten().collect();
        let samples: std::collections::BTreeSet<&str> = recs.iter().map(|r| r.0.as_str()).collect();
        if samples.len() > 1 {
            bail!(
                "the input has more than one sample ({}); mangle makes one sample per product, so give it the haplotypes of a single sample",
                samples.into_iter().collect::<Vec<_>>().join(", ")
            );
        }
        let mut seen = std::collections::HashSet::new();
        if let Some(r) = recs.iter().find(|r| !seen.insert((r.1, r.2.as_str()))) {
            bail!("haplotype {} of contig '{}' appears more than once in the input", r.1, r.2);
        }
        let haps: std::collections::BTreeSet<u64> = recs.iter().map(|r| r.1).collect();
        let inferred = haps.len();
        if let Some(p) = ploidy.filter(|&p| p != inferred) {
            bail!(
                "--ploidy {p} disagrees with the input: its PanSN headers have {inferred} haplotype(s) ({}); drop --ploidy or make them match",
                haps.iter().map(u64::to_string).collect::<Vec<_>>().join(", ")
            );
        }
        let rank: std::collections::HashMap<u64, usize> = haps.iter().enumerate().map(|(i, &h)| (h, i + 1)).collect();
        let out: Vec<(usize, String)> = recs.iter().map(|r| (if inferred == 1 { 0 } else { rank[&r.1] }, r.2.clone())).collect();
        self.names = out.iter().map(|(h, c)| if inferred == 1 { c.clone() } else { format!("{c}_hap{h}") }).collect();
        (self.haps, self.contigs) = out.into_iter().unzip();
        Ok(inferred)
    }
}

/// Longest single line accepted (decimal 20 MB). Unwrapped chromosomes are legitimate, but a file with no
/// line breaks at all (e.g. a binary file renamed .fa) must not be read into memory as one line.
pub const MAX_LINE_BYTES: usize = 20_000_000;

/// Most records (contigs) accepted. Each record costs memory beyond its bytes, so a file of millions of tiny
/// records would otherwise use many times its own size.
pub const MAX_RECORDS: usize = 1_000;

/// Passes bytes through while hashing them, so the input's md5 costs no extra pass over the file.
struct HashingReader<R> {
    inner: R,
    md5: md5::Context,
}

impl<R: Read> Read for HashingReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = self.inner.read(buf)?;
        self.md5.consume(&buf[..n]);
        Ok(n)
    }
}

/// Alphabet sanity check: the first `SAMPLE_BASES` bases of each of the first `SAMPLE_RECORDS` records are looked at, and
/// the file is refused if more than 10% of any record's sample are not nucleotide codes (a protein or other non-DNA
/// record).
const SAMPLE_RECORDS: usize = 5;
const SAMPLE_BASES: usize = 100;

fn check_alphabet(path: &Path, refs: &Reference) -> Result<()> {
    for (name, s) in refs.names.iter().zip(&refs.seqs).take(SAMPLE_RECORDS) {
        let head = &s[..s.len().min(SAMPLE_BASES)];
        let odd = head.iter().filter(|b| !b"ACGTUNRYKMSWBDHV".contains(&b.to_ascii_uppercase())).count();
        if odd * 10 > head.len() {
            bail!(
                "{}: record '{name}': {odd} of its first {} bases are not nucleotide codes (ACGTUN + IUPAC); is this a DNA FASTA?",
                path.display(),
                head.len()
            );
        }
    }
    Ok(())
}

pub fn read_fasta(path: &Path) -> Result<Reference> {
    read_fasta_with_limits(path, MAX_LINE_BYTES, MAX_RECORDS)
}

pub fn read_fasta_with_limits(path: &Path, max_line: usize, max_records: usize) -> Result<Reference> {
    let f = File::open(path).with_context(|| format!("opening {}", path.display()))?;
    let mut r = BufReader::with_capacity(1 << 20, HashingReader { inner: f, md5: md5::Context::new() });
    let mut refs = Reference::default();
    let mut line = Vec::new();
    let mut line_no = 0usize;
    loop {
        line.clear();
        line_no += 1;
        if r.by_ref().take(max_line as u64 + 1).read_until(b'\n', &mut line)? == 0 {
            break;
        }
        if line.len() > max_line {
            bail!("{}: a line is longer than {} bytes; is this a FASTA file?", path.display(), max_line);
        }
        while matches!(line.last(), Some(b'\n' | b'\r')) {
            line.pop();
        }
        if line.first() == Some(&b'>') {
            let name = String::from_utf8_lossy(&line[1..]);
            let name = name.split_whitespace().next().unwrap_or("").to_string();
            if name.is_empty() {
                bail!("FASTA record with empty name");
            }
            // fail at the first empty record instead of after reading the whole file
            if refs.seqs.last().is_some_and(|q| q.is_empty()) {
                bail!("{}: sequence '{}' is empty (a header with no sequence before the next header)", path.display(), refs.names.last().unwrap());
            }
            if refs.names.len() == SAMPLE_RECORDS {
                check_alphabet(path, &refs)?; // fail before reading the rest of a wrong-type file
            }
            if refs.names.len() >= max_records {
                bail!("{}: more than {max_records} sequences; is this a FASTA file?", path.display());
            }
            refs.names.push(name);
            refs.seqs.push(Vec::new());
        } else if !line.is_empty() {
            match refs.seqs.last_mut() {
                Some(s) if line.iter().any(u8::is_ascii_whitespace) => s.extend(line.iter().filter(|b| !b.is_ascii_whitespace())),
                Some(s) => s.extend_from_slice(&line),
                None => bail!(
                    "{}: line {line_no} is not a valid FASTA header: the file must start with '>' followed by a name, but sequence data came first. Is this a FASTA file?",
                    path.display()
                ),
            }
        }
    }
    refs.input_md5 = format!("{:x}", r.into_inner().md5.finalize());
    if refs.seqs.is_empty() {
        bail!("no sequences in {}", path.display());
    }
    if let Some(i) = refs.seqs.iter().position(|s| s.is_empty()) {
        bail!("sequence '{}' is empty", refs.names[i]);
    }
    if refs.seqs.len() <= SAMPLE_RECORDS {
        check_alphabet(path, &refs)?;
    }
    refs.haps = vec![0; refs.names.len()];
    refs.contigs = refs.names.clone();
    Ok(refs)
}

/// An output file that is either plain or BGZF-compressed (`--zip`). BGZF is gzip-compatible, so
/// Cactus reads it as gzip while pggb/samtools can index it. Call `finish` to write the BGZF end marker.
pub enum Out {
    Plain(BufWriter<File>),
    Bgzf(noodles_bgzf::io::Writer<BufWriter<File>>),
}

impl Out {
    pub fn create(path: &Path, zip: bool) -> Result<Out> {
        let f = BufWriter::new(File::create(path).with_context(|| format!("creating {}", path.display()))?);
        Ok(if zip { Out::Bgzf(noodles_bgzf::io::Writer::new(f)) } else { Out::Plain(f) })
    }

    pub fn finish(self) -> Result<()> {
        match self {
            Out::Plain(mut w) => w.flush()?,
            Out::Bgzf(w) => w.finish()?.flush()?,
        }
        Ok(())
    }
}

impl Write for Out {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        match self {
            Out::Plain(w) => w.write(b),
            Out::Bgzf(w) => w.write(b),
        }
    }
    fn flush(&mut self) -> std::io::Result<()> {
        match self {
            Out::Plain(w) => w.flush(),
            Out::Bgzf(w) => w.flush(),
        }
    }
}

/// Builds a samtools-style `.fai` for one FASTA as it is written (offsets are in uncompressed
/// bytes, so the same index serves a BGZF copy). Share one `Fai` across every `FastaWriter` that
/// feeds the same file, in write order.
#[derive(Default)]
pub struct Fai {
    /// (name, bases, byte offset of first base, bases per line)
    recs: Vec<(String, u64, u64, u64)>,
    pos: u64,
}

impl Fai {
    fn begin(&mut self, name: &str, width: usize) {
        self.pos += name.len() as u64 + 2; // ">name\n"
        self.recs.push((name.to_string(), 0, self.pos, width as u64));
    }

    fn end(&mut self) {
        let (_, len, _, width) = self.recs.last().expect("end without begin");
        self.pos += len + len.div_ceil(*width);
    }

    /// One line per record: name, length, offset, bases per line, bytes per line.
    pub fn write(&self, w: &mut impl Write) -> Result<()> {
        for (name, len, off, width) in &self.recs {
            let lb = if *len == 0 { 0 } else { (*width).min(*len) };
            let lw = if *len == 0 { 0 } else { lb + 1 };
            writeln!(w, "{name}\t{len}\t{off}\t{lb}\t{lw}")?;
        }
        Ok(())
    }
}

/// Block index (`.gzi`, as `samtools faidx` writes it) of a BGZF file: one (compressed offset,
/// uncompressed offset) pair per data block after the first, little-endian, preceded by their count.
pub fn write_gzi(bgzf: &Path, out: &Path) -> Result<()> {
    let mut r = BufReader::new(File::open(bgzf).with_context(|| format!("reading {}", bgzf.display()))?);
    let (mut comp, mut uncomp, mut first) = (0u64, 0u64, true);
    let mut pairs: Vec<(u64, u64)> = Vec::new();
    let mut head = [0u8; 18];
    loop {
        match r.read_exact(&mut head) {
            Ok(()) => {}
            Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => break,
            Err(e) => return Err(e.into()),
        }
        let bsize = u16::from_le_bytes([head[16], head[17]]) as u64 + 1;
        let mut rest = vec![0u8; bsize as usize - 18];
        r.read_exact(&mut rest)?;
        let isize = u32::from_le_bytes(rest[rest.len() - 4..].try_into().unwrap()) as u64;
        if isize == 0 {
            comp += bsize; // EOF marker or empty block: not indexed
            continue;
        }
        if !first {
            pairs.push((comp, uncomp));
        }
        first = false;
        comp += bsize;
        uncomp += isize;
    }
    let mut w = BufWriter::new(File::create(out).with_context(|| format!("creating {}", out.display()))?);
    w.write_all(&(pairs.len() as u64).to_le_bytes())?;
    for (c, u) in pairs {
        w.write_all(&c.to_le_bytes())?;
        w.write_all(&u.to_le_bytes())?;
    }
    w.flush()?;
    Ok(())
}

/// Writes wrapped FASTA to several sinks at once (per-sample file + optional combined file).
pub struct FastaWriter<'a> {
    outs: Vec<Box<dyn Write + 'a>>,
    col: usize,
    width: usize,
    fai: Option<&'a mut Fai>,
}

impl<'a> FastaWriter<'a> {
    pub fn new(outs: Vec<Box<dyn Write + 'a>>, width: usize, fai: Option<&'a mut Fai>) -> Self {
        FastaWriter { outs, col: 0, width: width.max(1), fai }
    }

    pub fn begin(&mut self, name: &str) -> Result<()> {
        for o in &mut self.outs {
            writeln!(o, ">{name}")?;
        }
        if let Some(f) = self.fai.as_deref_mut() {
            f.begin(name, self.width);
        }
        self.col = 0;
        Ok(())
    }

    pub fn seq(&mut self, mut s: &[u8]) -> Result<()> {
        if let Some(f) = self.fai.as_deref_mut() {
            f.recs.last_mut().expect("seq without begin").1 += s.len() as u64;
        }
        while !s.is_empty() {
            let n = (self.width - self.col).min(s.len());
            for o in &mut self.outs {
                o.write_all(&s[..n])?;
                if self.col + n == self.width {
                    o.write_all(b"\n")?;
                }
            }
            self.col = (self.col + n) % self.width;
            s = &s[n..];
        }
        Ok(())
    }

    pub fn end(&mut self) -> Result<()> {
        if self.col > 0 {
            for o in &mut self.outs {
                o.write_all(b"\n")?;
            }
        }
        if let Some(f) = self.fai.as_deref_mut() {
            f.end();
        }
        self.col = 0;
        Ok(())
    }

    pub fn flush(&mut self) -> Result<()> {
        for o in &mut self.outs {
            o.flush()?;
        }
        Ok(())
    }
}
