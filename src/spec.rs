//! Variant-catalogue parsing.
//!
//! Format: CSV, one variant per line, `#` comments (whole line or
//! after the data; blank lines, rows of only commas and a leading byte-order mark, as Excel writes, are ignored). The first line must be a header naming every column (any order); an empty cell is a blank value.
//!
//! ```text
//! id,type,length,parent,copies,count,freq
//! var1,inversion,1000,,,,
//! var2,snp,,var1,,,
//! var3,cnv,200-400,,5,10,0.1-0.5
//! ```
//!
//! Parents must be declared before their children.

use anyhow::{Context, Result, bail};
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kind {
    Snp,
    Ins,
    Del,
    Inv,
    Dup,
    Cnv,
}

impl Kind {
    pub fn parse(s: &str) -> Option<Kind> {
        Some(match s.to_ascii_lowercase().as_str() {
            "snp" | "snv" => Kind::Snp,
            "ins" | "insertion" => Kind::Ins,
            "del" | "deletion" => Kind::Del,
            "inv" | "inversion" => Kind::Inv,
            "dup" | "duplication" => Kind::Dup,
            "cnv" => Kind::Cnv,
            _ => return None,
        })
    }

    /// Total copy number: dup is always 2, cnv uses `copies` (default 3), everything else is 1.
    pub fn copies(self, copies: Option<usize>) -> usize {
        match self {
            Kind::Dup => 2,
            Kind::Cnv => copies.unwrap_or(3),
            _ => 1,
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Kind::Snp => "snp",
            Kind::Ins => "ins",
            Kind::Del => "del",
            Kind::Inv => "inv",
            Kind::Dup => "dup",
            Kind::Cnv => "cnv",
        }
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Len {
    Fixed(usize),
    /// Inclusive range, drawn uniformly by the RNG.
    Range(usize, usize),
    Unspecified,
}

/// Fraction of products that carry a variant (`mix` mode only).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Freq {
    /// Blank: the run-wide `--freq`, or a skewed random draw (many rare variants, few common) if that is not given either.
    Unset,
    Fixed(f64),
    /// Inclusive range, drawn uniformly per variant.
    Range(f64, f64),
}

impl Freq {
    /// A value in (0, 1] drawn for one variant. `Unset` is the skewed default, `u^2` for uniform `u`.
    pub fn draw(self, rng: &mut impl rand::Rng) -> f64 {
        match self {
            Freq::Fixed(f) => f,
            Freq::Range(a, b) => rng.gen_range(a..=b),
            Freq::Unset => (1.0 - rng.gen_range(0.0..1.0f64)).powi(2),
        }
    }
}

/// Parse a frequency: empty (unset), `0.2`, or a range `0.05-0.5` / `0.05..0.5`. Must lie in (0, 1].
pub fn parse_freq(s: &str) -> Result<Freq> {
    if s.is_empty() {
        return Ok(Freq::Unset);
    }
    let one = |t: &str| -> Result<f64> {
        let f: f64 = t.trim().parse().with_context(|| format!("bad frequency '{s}'"))?;
        if !(f > 0.0 && f <= 1.0) {
            bail!("frequency '{s}' must be above 0 and at most 1");
        }
        Ok(f)
    };
    match s.split_once("..").or_else(|| s.split_once('-')) {
        Some((a, b)) if !a.is_empty() && !b.is_empty() => {
            let (a, b) = (one(a)?, one(b)?);
            if a > b {
                bail!("frequency range '{s}' has min > max");
            }
            Ok(Freq::Range(a, b))
        }
        _ => Ok(Freq::Fixed(one(s)?)),
    }
}

#[derive(Clone, Debug)]
pub struct VarSpec {
    pub id: String,
    pub kind: Kind,
    pub len: Len,
    pub parent: Option<String>,
    /// Total copy number of the region for `cnv` (default 3). `dup` is always 2.
    pub copies: Option<usize>,
    /// How many variants this row stands for (default 1). Expanded into `id_1`, `id_2`, ... when the plan is drawn.
    pub count: usize,
    pub freq: Freq,
}

/// Parse a size such as `500`, `20k`, `1_000` or `10g` (decimal suffixes k/m/g). Errors on overflow.
pub fn parse_size(s: &str) -> Result<usize> {
    let s = s.replace('_', "");
    let (num, mult) = match s.chars().last() {
        Some('k') | Some('K') => (&s[..s.len() - 1], 1_000usize),
        Some('m') | Some('M') => (&s[..s.len() - 1], 1_000_000),
        Some('g') | Some('G') => (&s[..s.len() - 1], 1_000_000_000),
        _ => (&s[..], 1),
    };
    let n: usize = num.parse().with_context(|| format!("bad size '{s}'"))?;
    n.checked_mul(mult).with_context(|| format!("size '{s}' is too large"))
}

fn parse_len(s: &str) -> Result<Len> {
    if s.is_empty() {
        return Ok(Len::Unspecified);
    }
    let range = s.split_once("..").or_else(|| s.split_once('-'));
    match range {
        Some((a, b)) if !a.is_empty() && !b.is_empty() => {
            let (a, b) = (parse_size(a)?, parse_size(b)?);
            if a > b {
                bail!("length range '{s}' has min > max");
            }
            Ok(Len::Range(a, b))
        }
        _ => Ok(Len::Fixed(parse_size(s)?)),
    }
}

/// Required header columns. All must be present, in any order and any case; unknown names are an error.
const COLUMNS: [&str; 7] = ["id", "type", "length", "parent", "copies", "count", "freq"];

/// Values that can never be variant ids (a parent cell of `.` or nothing means top-level).
const NOT_IDS: [&str; 4] = [".", "-", "0", "none"];

/// Parse, discarding warnings (see [`parse_spec_warn`]).
pub fn parse_spec(text: &str) -> Result<Vec<VarSpec>> {
    Ok(parse_spec_warn(text)?.0)
}

/// Position of each of [`COLUMNS`] in the header line.
fn parse_header(line: &str, ln: usize) -> Result<[usize; 7]> {
    if !line.contains(',') {
        bail!("spec line {ln}: the first line must be the comma-separated header `{}`", COLUMNS.join(","));
    }
    let mut at: [Option<usize>; 7] = [None; 7];
    for (i, name) in line.split(',').enumerate() {
        let name = name.trim().to_ascii_lowercase();
        let Some(c) = COLUMNS.iter().position(|c| *c == name) else {
            bail!("spec line {ln}: unknown column '{name}' (columns are: {})", COLUMNS.join(", "));
        };
        if at[c].replace(i).is_some() {
            bail!("spec line {ln}: column '{name}' appears twice");
        }
    }
    let missing: Vec<&str> = COLUMNS.iter().zip(&at).filter(|(_, a)| a.is_none()).map(|(c, _)| *c).collect();
    if !missing.is_empty() {
        bail!("spec line {ln}: header is missing column(s): {} (all of {} are required)", missing.join(", "), COLUMNS.join(", "));
    }
    Ok(at.map(|a| a.unwrap()))
}

/// Parse, also returning non-fatal warnings (e.g. a SNP given length 20 is used as 1 bp).
///
/// Comma-separated; an empty cell is a blank value.
pub fn parse_spec_warn(text: &str) -> Result<(Vec<VarSpec>, Vec<String>)> {
    let mut warnings: Vec<String> = Vec::new();
    let mut out: Vec<VarSpec> = Vec::new();
    let mut header: Option<[usize; 7]> = None;
    let mut ids: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut total = 0usize; // variants after counts are expanded
    // Excel's "CSV UTF-8" starts the file with a byte-order mark, which would corrupt the first column name
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    for (ln, line) in text.lines().enumerate() {
        // everything from a `#` onwards is a comment (ids and numbers never contain one)
        let line = line.split('#').next().unwrap_or("").trim();
        // blank lines, and rows of only commas (what Excel writes for empty rows)
        if line.chars().all(|c| c == ',' || c.is_whitespace()) {
            continue;
        }
        let Some(col) = header else {
            header = Some(parse_header(line, ln + 1)?);
            continue;
        };
        let at = || format!("spec line {}", ln + 1);
        let cells: Vec<&str> = line.split(',').map(str::trim).collect();
        if cells.len() != COLUMNS.len() {
            bail!("{}: expected {} columns ({}), found {}", at(), COLUMNS.len(), COLUMNS.join(", "), cells.len());
        }
        let cell = |name: &str| cells[col[COLUMNS.iter().position(|c| *c == name).unwrap()]];
        let (id, type_, length, parent_c, copies_c) = (cell("id").to_string(), cell("type"), cell("length"), cell("parent"), cell("copies"));
        let count = match cell("count") {
            "" => 1,
            c => c.parse::<usize>().ok().filter(|&n| n >= 1).with_context(|| format!("{}: bad count '{c}' (a whole number, 1 or more)", at()))?,
        };
        let freq = parse_freq(cell("freq")).with_context(at)?;
        if id.is_empty() {
            bail!("{}: empty id", at());
        }
        if NOT_IDS.iter().any(|n| n.eq_ignore_ascii_case(&id)) {
            bail!("{}: '{id}' cannot be an id (reserved: {})", at(), NOT_IDS.join(" "));
        }
        if !id
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '-' | '.'))
        {
            bail!("{}: id '{id}' may only contain [A-Za-z0-9_.-]", at());
        }
        if id.eq_ignore_ascii_case("original") || id.eq_ignore_ascii_case("combined") {
            bail!("{}: '{id}' is a reserved name (not allowed as a variant id)", at());
        }
        total = total.saturating_add(count);
        if total > crate::limits::MAX_VARIANTS {
            bail!("{}: more than {} variants in the spec (counting each row's count)", at(), crate::limits::MAX_VARIANTS);
        }
        if !ids.insert(id.to_ascii_lowercase()) {
            bail!("{}: duplicate id '{id}' (ids differing only by case count as duplicates)", at());
        }
        let kind = Kind::parse(type_).with_context(|| format!("{}: unknown type '{type_}'", at()))?;
        let mut len = parse_len(length).with_context(at)?;
        let parent = (!matches!(parent_c, "" | ".")).then(|| parent_c.to_string());
        let mut copies = match copies_c {
            "" => None,
            c => Some(c.parse::<usize>().with_context(|| format!("{}: bad copies '{c}'", at()))?),
        };

        match kind {
            Kind::Snp => {
                if !matches!(len, Len::Unspecified | Len::Fixed(1)) {
                    warnings.push(format!("{}: snp '{id}' is always 1 bp; ignoring length '{length}'", at()));
                }
                len = Len::Unspecified;
            }
            _ => {
                if len == Len::Unspecified {
                    bail!("{}: type {} needs a length", at(), kind.name());
                }
                if matches!(len, Len::Fixed(0) | Len::Range(0, _)) {
                    bail!("{}: length must be >= 1", at());
                }
            }
        }
        match (kind, copies) {
            (Kind::Cnv, Some(c)) if c < 2 => bail!("{}: cnv copies must be >= 2", at()),
            (Kind::Dup, Some(c)) if c != 2 => {
                warnings.push(format!("{}: dup '{id}' always has 2 copies; ignoring copies={c} (use cnv)", at()));
                copies = None;
            }
            (Kind::Cnv | Kind::Dup, _) => {}
            (k, Some(c)) => {
                warnings.push(format!("{}: copies={c} only applies to cnv; ignoring for {} '{id}'", at(), k.name()));
                copies = None;
            }
            _ => {}
        }
        let max_len = match len {
            Len::Fixed(n) | Len::Range(_, n) => n,
            Len::Unspecified => 1,
        };
        crate::limits::check_variant(kind, max_len, copies).with_context(|| format!("{}: variant '{id}'", at()))?;
        out.push(VarSpec { id, kind, len, parent, copies, count, freq });
    }

    // ids are case-insensitive (see the duplicate check), so parents are looked up the same way
    let pos: HashMap<String, usize> = out.iter().enumerate().map(|(i, v)| (v.id.to_ascii_lowercase(), i)).collect();
    let mut depth: Vec<usize> = vec![1; out.len()]; // top-level = 1; parents precede children, so this is final
    for (i, v) in out.iter().enumerate() {
        if let Some(p) = &v.parent {
            let pi = *pos
                .get(&p.to_ascii_lowercase())
                .with_context(|| format!("variant '{}': unknown parent '{p}'", v.id))?;
            if pi >= i {
                bail!("variant '{}': parent '{p}' must be declared before it", v.id);
            }
            depth[i] = depth[pi] + 1;
            if depth[i] > crate::limits::MAX_NEST_DEPTH {
                bail!("variant '{}': nested {} levels deep, over the limit of {}", v.id, depth[i], crate::limits::MAX_NEST_DEPTH);
            }
            if v.count > out[pi].count {
                bail!(
                    "variant '{}': count {} is more than its parent '{p}' has ({}); each child copy goes on a different parent copy",
                    v.id,
                    v.count,
                    out[pi].count
                );
            }
            let pk = out[pi].kind;
            if matches!(pk, Kind::Snp | Kind::Del) {
                bail!("variant '{}': cannot nest inside {} '{p}'", v.id, pk.name());
            }
        }
    }
    if out.is_empty() {
        bail!("spec contains no variants");
    }
    Ok((out, warnings))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Prepend the header to rows of the first five columns (`count` and `freq` left blank).
    fn csv(rows: &str) -> String {
        let rows: String = rows.lines().map(|l| format!("{l},,\n")).collect();
        format!("id,type,length,parent,copies,count,freq\n{rows}")
    }

    #[test]
    fn parses_user_example() {
        let s = parse_spec(&csv("var1,inversion,10,,\nvar2,snp,,var1,\n")).unwrap();
        assert_eq!(s.len(), 2);
        assert_eq!(s[1].parent.as_deref(), Some("var1"));
        assert_eq!(s[1].len, Len::Unspecified);
        assert_eq!(s[0].parent, None);
    }

    #[test]
    fn empty_cells_are_blank_and_columns_can_be_in_any_order() {
        let s = parse_spec("id,type,length,parent,copies,count,freq\na,cnv,10,,5,,\nb,snp,,a,,,\n").unwrap();
        assert_eq!((s[0].copies, s[0].parent.clone()), (Some(5), None));
        assert_eq!((s[1].len.clone(), s[1].parent.as_deref()), (Len::Unspecified, Some("a")));
        let s = parse_spec("Parent,ID,copies,Type,length,freq,COUNT\n,a,,inv,10,,\n").unwrap();
        assert_eq!((s[0].id.as_str(), s[0].kind, s[0].len.clone()), ("a", Kind::Inv, Len::Fixed(10)));
        // tabs and spaces are not separators
        let e = format!("{:#}", parse_spec("id\ttype\tlength\tparent\tcopies\tcount\tfreq\na\tinv\t10\t\t\t\t\n").unwrap_err());
        assert!(e.contains("comma-separated"), "{e}");
        // `.` is only a blank in the parent column: elsewhere it is a bad value
        for row in ["a,inv,.,,,,", "a,inv,10,,.,,", "a,inv,10,,,.,", "a,inv,10,,,,."] {
            assert!(parse_spec(&format!("id,type,length,parent,copies,count,freq\n{row}\n")).is_err(), "{row}");
        }
    }

    #[test]
    fn header_is_required_and_complete() {
        let err = |t: &str| format!("{:#}", parse_spec(t).unwrap_err());
        // no header: the first line is read as one and rejected
        assert!(err("a,inv,10,,\n").contains("unknown column 'a'"));
        assert!(err("a inv 10 .\n").contains("comma-separated header"));
        // missing, unknown and repeated columns
        assert!(err("id,type,length,parent,copies,count\na,inv,10,,,\n").contains("missing column(s): freq"));
        assert!(err("id,type,length,parent,copies,count,freq,mass\na,inv,10,,,,,\n").contains("unknown column 'mass'"));
        assert!(err("id,type,length,parent,copies,count,freq,id\na,inv,10,,,,,\n").contains("appears twice"));
        // the error names the real line when comments come first
        assert!(err("# note\nid,type,length\n").contains("line 2"));
    }

    #[test]
    fn rows_must_have_every_column() {
        let e = format!("{:#}", parse_spec(&csv("a,inv,10,\n")).unwrap_err());
        assert!(e.contains("line 2") && e.contains("expected 7 columns"), "{e}");
        assert!(parse_spec(&csv("a,inv,10,,,,,\n")).is_err());
        // a header repeated mid-file is an error that names its line
        let e = format!("{:#}", parse_spec("id,type,length,parent,copies,count,freq\na,inv,10,,,,\nid,type,length,parent,copies,count,freq\n").unwrap_err());
        assert!(e.contains("line 3"), "{e}");
    }

    #[test]
    fn comments_run_from_hash_to_end_of_line() {
        let s = parse_spec("# whole line\nid,type,length,parent,copies,count,freq # header\na,inv,100,,,, # note\n  b,snp,,a,,,#tight\n#a\n").unwrap();
        assert_eq!(s.len(), 2);
        assert_eq!(s[1].parent.as_deref(), Some("a"));
        // line numbers still count comment lines
        let e = format!("{:#}", parse_spec("id,type,length,parent,copies,count,freq\n# c\na,bad,10,,,, # x\n").unwrap_err());
        assert!(e.contains("line 3"), "{e}");
    }

    #[test]
    fn empty_and_reserved_ids_are_rejected() {
        let e = format!("{:#}", parse_spec(&csv(",inv,10,,\n")).unwrap_err());
        assert!(e.contains("empty id") && e.contains("line 2"), "{e}");
        for id in [".", "-", "0", "none", "None", "NONE"] {
            let e = format!("{:#}", parse_spec(&csv(&format!("{id},inv,10,,\n"))).unwrap_err());
            assert!(e.contains("cannot be an id") && e.contains("line 2"), "{e}");
        }
    }

    #[test]
    fn parent_dot_or_empty_means_top_level() {
        let s = parse_spec(&csv("a,inv,10,,\nb,inv,10,.,\nc,snp,,a,\n")).unwrap();
        assert_eq!((s[0].parent.clone(), s[1].parent.clone()), (None, None));
        assert_eq!(s[2].parent.as_deref(), Some("a"));
        // "none" is not a top-level marker, so it is just an unknown parent
        assert!(parse_spec(&csv("a,inv,10,none,\n")).is_err());
    }

    #[test]
    fn ranges_and_suffixes() {
        assert_eq!(parse_len("20-50").unwrap(), Len::Range(20, 50));
        assert_eq!(parse_len("1k..2k").unwrap(), Len::Range(1000, 2000));
        assert_eq!(parse_len("5").unwrap(), Len::Fixed(5));
        assert_eq!(parse_len("").unwrap(), Len::Unspecified);
    }

    #[test]
    fn fixed_length_types_warn_and_continue() {
        let (v, w) = parse_spec_warn(&csv("a,snp,20,,\nb,dup,10,,5\nc,inv,10,,3\n")).unwrap();
        assert_eq!(v[0].len, Len::Unspecified);
        assert_eq!((v[1].copies, v[2].copies), (None, None));
        assert_eq!(w.len(), 3);
    }

    #[test]
    fn rejects_bad_nesting() {
        assert!(parse_spec(&csv("a,snp,,,\nb,inv,5,a,\n")).is_err());
        // parent ids match case-insensitively, like duplicate ids
        assert_eq!(parse_spec(&csv("A,inv,100,,\nb,snp,,a,\n")).unwrap().len(), 2);
        assert!(parse_spec(&csv("A,snp,,,\nb,inv,5,a,\n")).is_err());
        assert!(parse_spec(&csv("a,del,10,,\nb,snp,,a,\n")).is_err());
        assert!(parse_spec(&csv("b,inv,5,a,\na,inv,10,,\n")).is_err());
    }

    #[test]
    fn nesting_depth_is_capped() {
        let chain = |n: usize| {
            let mut t = String::from("v0,inv,1k,,\n");
            for i in 1..n {
                t += &format!("v{i},inv,1k,v{},\n", i - 1);
            }
            csv(&t)
        };
        assert!(parse_spec(&chain(10)).is_ok());
        assert!(parse_spec(&chain(11)).is_err());
    }

    #[test]
    fn count_and_freq_columns() {
        let s = parse_spec("id,type,length,parent,copies,count,freq\na,snp,,,,500,0.05-0.5\nb,inv,10,,,,0.2\nc,del,5,,,3,\n").unwrap();
        assert_eq!((s[0].count, s[0].freq), (500, Freq::Range(0.05, 0.5)));
        assert_eq!((s[1].count, s[1].freq), (1, Freq::Fixed(0.2)));
        assert_eq!((s[2].count, s[2].freq), (3, Freq::Unset));
        for bad in ["0", "-1", "x", "1.5"] {
            assert!(parse_spec(&format!("id,type,length,parent,copies,count,freq\na,inv,10,,,{bad},\n")).is_err(), "count {bad}");
        }
        for bad in ["0", "1.2", "x", "0.5-0.1", "0-0.5"] {
            assert!(parse_spec(&format!("id,type,length,parent,copies,count,freq\na,inv,10,,,,{bad}\n")).is_err(), "freq {bad}");
        }
    }

    #[test]
    fn child_count_cannot_exceed_parent_count() {
        let t = |p: &str, c: &str| parse_spec(&format!("id,type,length,parent,copies,count,freq\np,inv,1k,,,{p},\nc,snp,,p,,{c},\n"));
        assert!(t("5", "5").is_ok() && t("5", "2").is_ok() && t("5", "").is_ok());
        let e = format!("{:#}", t("2", "3").unwrap_err());
        assert!(e.contains("more than its parent"), "{e}");
        // one parent can't hold two copies of a child
        assert!(t("", "2").is_err());
    }

    #[test]
    fn excel_exports_parse() {
        // byte-order mark, CRLF line ends and trailing rows of bare commas
        let s = parse_spec("\u{feff}id,type,length,parent,copies,count,freq\r\na,inv,10,,,,\r\n,,,,,,\r\n,,,,,,\r\n").unwrap();
        assert_eq!(s.len(), 1);
    }

    #[test]
    fn counts_add_up_towards_the_variant_limit() {
        let n = crate::limits::MAX_VARIANTS;
        assert!(parse_spec(&format!("id,type,length,parent,copies,count,freq\na,snp,,,,{n},\n")).is_ok());
        assert!(parse_spec(&format!("id,type,length,parent,copies,count,freq\na,snp,,,,{n},\nb,snp,,,,,\n")).is_err());
    }
}
