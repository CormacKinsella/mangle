//! FASTA reading and (multi-target, line-wrapped) writing.

use anyhow::{Context, Result, bail};
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Whole reference held in memory (case preserved). Outputs are streamed, so peak memory is
/// roughly one copy of the input plus the largest single variant region.
#[derive(Clone, Debug, Default)]
pub struct Reference {
    pub names: Vec<String>,
    pub seqs: Vec<Vec<u8>>,
    /// md5 of the input file's exact bytes, hashed while reading (empty if built with `from_pairs`).
    pub input_md5: String,
}

impl Reference {
    pub fn from_pairs(pairs: &[(&str, &str)]) -> Reference {
        Reference {
            names: pairs.iter().map(|p| p.0.to_string()).collect(),
            seqs: pairs.iter().map(|p| p.1.as_bytes().to_vec()).collect(),
            input_md5: String::new(),
        }
    }
}

/// Contig name as written in output headers: PanSN input (`sample#hap#contig`) keeps only its last field.
pub fn contig_label(name: &str) -> &str {
    name.rsplit('#').next().unwrap_or(name)
}

/// Longest single line accepted (decimal 2 GB). Unwrapped chromosomes are legitimate, but a file with no
/// line breaks at all (e.g. a binary file renamed .fa) must not be read into memory as one line.
pub const MAX_LINE_BYTES: usize = 2_000_000_000;

/// Most records (contigs) accepted. Each record costs memory beyond its bytes, so a file of millions of tiny
/// records would otherwise use many times its own size.
pub const MAX_RECORDS: usize = 1_000_000;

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

/// Writes wrapped FASTA to several sinks at once (per-sample file + optional combined file).
pub struct FastaWriter<'a> {
    outs: Vec<Box<dyn Write + 'a>>,
    col: usize,
    width: usize,
}

impl<'a> FastaWriter<'a> {
    pub fn new(outs: Vec<Box<dyn Write + 'a>>, width: usize) -> Self {
        FastaWriter { outs, col: 0, width: width.max(1) }
    }

    pub fn begin(&mut self, name: &str) -> Result<()> {
        for o in &mut self.outs {
            writeln!(o, ">{name}")?;
        }
        self.col = 0;
        Ok(())
    }

    pub fn seq(&mut self, mut s: &[u8]) -> Result<()> {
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
