[![Pixi Badge](https://img.shields.io/endpoint?url=https://raw.githubusercontent.com/prefix-dev/pixi/main/assets/badge/v0.json)](https://pixi.sh)
[![Rust 1.100](https://img.shields.io/badge/rust-1.100-orange?logo=rust)](https://www.rust-lang.org)

<!-- logo -->
<img src="assets/logo.svg" alt="mangle dotplot logo" width="480">

## At a glance

`mangle` is a support tool for pangenome applications that simulates structural variation in DNA sequences.

It simulates `SNPs`, `indels`, `inversions`, `tandem duplications`, and `CNVs` as either `top-level` or `nested` variants (i.e., a variant within a variant (within a variant (within a variant))).

Unlike many simulators that produce a single mutated sequence, `mangle` outputs a **family of related sequences** that are ready for graph construction.

It can be run in several modes and output targets, e.g. `--pggb` or `--cactus`, which produce input files for `pggb` and `minigraph-cactus` respectively.

## Quick start

The Rust toolchain lives in the repo software environment, so [pixi](https://pixi.prefix.dev/latest/) is the only prerequisite. 

Paths are relative to where you run it, so use the repo root or absolute paths:

```
pixi run mangle --help
pixi run mangle input.fa --spec spec.csv
```

`pixi run mangle` depends on the `build` task (i.e. `cargo build --release`).

`-s` or `--spec` is used to provide a variant catalogue. The [file](#variant-catalogue) is a `CSV` with a header naming every column:

```
id,type,length,parent,copies,count,freq
seq1,inversion,1000,,,,
seq2,snp,1,seq1,,,
seq3,cnv,15,,5,,
seq4,snp,,,,500,0.05-0.5

# Note: an empty parent cell means a top-level variant (no nesting). seq4 is 500 SNPs.
```

### Full installation

```
pixi run cargo install --path . --root ~/.local
export PATH="$HOME/.local/bin:$PATH"
mangle --version
```

Re-run the `cargo install` line after changing the source to update the installed copy. The built binary does not need pixi, so it can be copied to a cluster as a single file (same Linux architecture and a compatible glibc).

### Prebuilt binary and container
Each release tag has a Linux x86-64 binary on the GitHub Releases page (needs glibc 2.35 or newer; otherwise build from source) and a container for pipelines such as Nextflow:
```
docker pull ghcr.io/cormackinsella/mangle:0.2.1
```
Pin an exact version rather than `latest` so runs are reproducible.

## Quick visualisation of outputs

Add `--plot` to a normal run and every product that differs from the input gets a dotplot SVG in `<outdir>/plots/` (axes, contig labels, legend, embedded density image), one per haplotype, named like its FASTA (`product_0001.svg`, or `product_0001_h1.svg`, `product_0001_h2.svg` above ploidy 1). Haplotype H of the input (all its contigs) is on x and the same haplotype of the product on y; the origin is bottom-left on both axes, so unchanged sequence is a diagonal running bottom-left to top-right.

- **Colours:** blue = same strand, vermillion = reverse complement, so an inversion is a vermillion anti-diagonal block. Darker = more k-mer hits in that pixel.
- **Multi-contig input:** all contigs of x are compared with all contigs of y (one panel per pair). Boundaries are dashed lines across the plot and ticks in a label band beside each axis, which makes inserts beyond contig 1 and cross-contig moves easy to spot. Tick positions are bp along the contigs laid end to end. Contigs are labelled by their truth names (`chr1_hap2` above ploidy 1).
- **Labels:** a contig name is printed in full if it fits its span; otherwise its last `#` field, then without a leading `chr`, then truncated with `…`, then its 1-based number, and if even that does not fit, nothing.
- **Matching:** exact shared k-mers on either strand (k is chosen from the sequence length, 10-24), skipping k-mers with an N. Short or diverged matches (below k) are not shown, and k-mers seen over 1,000 times in the input are ignored. The footer of the SVG gives k and bp per pixel.
- `--plot_size` sets the pixels along the longer axis (default 1000, range 100-5000); one pixel is never less than 1 bp. Each plotted sequence set is limited to 100 Mbp, checked before anything is written.
- Only products that differ from the input are plotted (a product with no variants, including `product_0000`, is identical to it). `mangle.log` records `plot_products_plotted` and `plot_products_skipped`.
- **Truth overlay (`--truth_overlay`, implies `--plot`):** mangle knows exactly where it put every variant, and `variants.bed` lists each one with its coordinates on the input genome. That is the ground truth. A dotplot is an independent measurement computed from the sequences alone. The overlay draws the known answer on top, as grey bars on the x (input) axis at the spans of the variants *that product carries* (overlaps, such as a nested variant, look darker), so you can check the plot shows what was simulated. Variants inside inserted sequence have no input coordinate and are not shown; a child of a `dup`/`cnv` is shown at its parent's original copy, as in `variants.bed`. Each bar covers only the rows of its own contig, so on multi-contig plots it stays within that contig's panel row. Nothing is drawn on the y (product) axis.
- Output is deterministic.

## Variant catalogue

A `CSV` file describing the variants to simulate, one variant per line. An empty cell is a blank value (`.` is only accepted in the `parent` column, as a way to write "top-level"). A `#` starts a comment that runs to the end of the line (whole-line or after a variant), and is ignored.

The first line must be a header naming every column: `id type length parent copies count freq`. They can come in any order and any case. A missing, repeated or unknown column is an error, and so is a row with a different number of cells than the header. Leave a cell empty when it does not apply (`copies` is only used by `cnv`; `parent`, `length`, `count` and `freq` are often blank).

| column | meaning |
|---|---|
| `id` | Unique variant identifier (`[A-Za-z0-9_.-]`, cannot be `original`, `combined`, `.`, `-`, `0` or `none` (any case), or empty; `var1` and `Var1` are duplicates) |
| `type` | Variant type (`snp` `ins` `del` `inv` `dup` `cnv`, long names like `inversion` work, and `snv` for `snp`) |
| `length` | Variant length, empty for `snp` (exact or a range: `500`, `200-400`/`200..400`, suffixes `k/m/g`) |
| `parent` | id of an enclosing variant (case ignored). Leave empty or `.` for top-level. Parents must be declared first; `snp` and `del` cannot be parents |
| `copies` | total copy number of the region, applies to `cnv` only (default 3, minimum 2, maximum 500), `dup` is always 2 |
| `count` | how many variants this row stands for (default 1). They are named `id_1`, `id_2`, ... and each draws its own length from a range and its own position. A child row (one with a `parent`) names the parent row, and its copies go on different copies of that parent: a child with no count goes on one parent copy picked at random, a child with `count 2` on two different ones. A child's count cannot exceed its parent's |
| `freq` | `mix` mode only: the fraction of products that carry the variant (for a nested variant, the fraction of the products that carry its parent), `0.2` or a range `0.05-0.5` drawn per variant (above 0, at most 1). Blank: `--freq` if given, otherwise a skewed random draw (many rare variants, few common ones). Rounded to a whole number of products, but never below one, so every variant is carried by some product. A nested variant is only offered to products that carry its parent. Setting it in another mode is an error |

What each type does: `snp` substitutes one base; `ins` inserts a random `ACGT` sequence of the given length; `del` removes
the region; `inv` reverse-complements it; `dup` makes one extra tandem copy (2 copies in total); `cnv` makes `copies` tandem
copies in total.

Top-level variants avoid runs of `N`, and case (soft-masking) is preserved.

## Run mode options

`--mode` controls how variants in a resolved specification are combined on products. A given variant will sit at the same place in every sequence that contains it, whichever mode you pick.

### `mix` (default)

A population sharing variants in varied combinations (e.g. recombining organisms). `--products N` output samples are made (default 10, plus the unmodified input), and each variant goes to a subset of them defined by `freq`. A nested variant only travels with its parent.

Unlike other modes, the number of products does not depend on the number of variants. Linkage disequilibrium is not currently modelled.

### `ladder`

One lineage gaining changes over time (serial passage, tumour progression). Cumulative addition of variants, in catalogue order. It outputs the unmodified input first, then a product with the first catalogue line (`var1`), then `var1,var2`, then `var1,var2,var3`, etc.

For a catalogue of `n` variants you get `n` products (plus the unmodified input, `product_0000`).

### `star`

Each variant on its own, in catalogue order, so every top-level product differs from the input by a single event. Since a nested variant needs its parent, its product also contains all ancestors. This is a star-shaped set of lineages, with the input as the common ancestor.

For a catalogue of `n` variants you get `n` products (plus the unmodified input, `product_0000`).

#### Example

```
id,type,length,parent,copies
var1,inversion,1000,,
var2,snp,,var1,
var3,del,200,,
```

| `--mode` | sequences written |
|---|---|
| `mix` | `product_0000` (unmodified), then `--products` products, each with a random subset of `var1`, `var3` (`var2` only with `var1`), e.g. `var3`; `var1,var2`; `var1,var3`; ... |
| `ladder` | `product_0000` (unmodified), then products holding `var1`; `var1,var2`; `var1,var2,var3` |
| `star` | `product_0000` (unmodified), then products holding `var1`; `var1,var2` (`var2` nested in `var1`); `var3` |

## Size and safety limits

Each product is based on the full input, so output can be large, however `mangle` estimates the upper bound of the total output size before writing anything and refuses to run above `--max_output_size` (default `10g`).

Individual variants are limited in how much they can add to the sequence, because each one is built in memory: `ins` and `dup` add their length, `cnv` adds length × (copies − 1), and the limit is 1 GB each (for a length range the top of the range is checked). These two limits (500 copies, 1 GB) are fixed. A spec may also have at most 10,000 variants (counting each row's `count`), `--products` is at most 100 and, in `mix` mode, variants × products is at most 250,000 (checked before anything is placed), nested at most 10 levels deep, the input FASTA at most 1,000 records and 20 MB per line, a variant gets 1,000 placement attempts (a run fails with a message saying how many variants were placed if the reference is too crowded; list large variants first in the spec if you need dense catalogues), and before placing anything mangle checks that the top-level variants (plus `--min_gap`) could fit in the non-N bases of the reference at all.

## Outputs

| file | when | contents |
|---|---|---|
| `PRODUCT.fa` | default or with `--cactus`, not with `--pggb` alone | one per product (`product_0001.fa`, ...); the unmodified input is `product_0000.fa`. Above ploidy 1: one per haplotype instead: `product_0001_h1.fa`, `product_0001_h2.fa`, ... (numbers zero-padded from ploidy 10: `_h01`...`_h12`) |
| `products.tsv` | always | which variants each product contains: `product`, `n_variants`, `length` (bp, all contigs) and the variant list. The list is ids (`variants` column) when every product has 20 or fewer variants, otherwise row numbers of `resolved_catalogue.tsv` as ranges such as `1-57,60` (`variant_rows` column). `pixi run product_variants [outdir] [product]` expands either form to one variant per line |
| `resolved_catalogue.tsv` | always | your variant catalogue after the RNG has acted: one row per variant with its contig, position, length, parent, and for SNPs the ref/alt bases. This is the only file listing variants inside inserted sequence (`ins_offset`) |
| `mangle.log` | always | exact command line, all parameters (including defaults such as `line_width` and the output directory), warnings, md5 of the input FASTA and of the variant catalogue |
| `variants.bed` | always | every variant that has an original-reference coordinate, 0-based; insertions are zero-length (see "Column reference") |
| `pggb.fa` | only with `--pggb` | every output sequence in one multi-sample FASTA, ready for [pggb](https://github.com/pangenome/pggb). The `pggb` command is printed and saved in `mangle.log`; for contigs under 20 kb it adds `-s`. Relevant faidx index files are generated per pggb requirements |
| `cactus_seqfile.txt` | only with `--cactus` | Minigraph-Cactus (v4) seqfile: one `product_NNNN<TAB>/absolute/path/product_NNNN.fa` line per product (per haplotype above ploidy 1: `product_NNNN#1<TAB>.../product_NNNN_h1.fa`, ...; the reference's first haplotype is the sample `product_0000_ref`, see [Reference sample above ploidy 1](#reference-sample-above-ploidy-1)). The `cactus-pangenome` command (with `--gbz --vcf`, and `--reference` set to `product_0000`, the unmodified input, or `product_0000_ref` above ploidy 1) is printed and saved in `mangle.log` |
| `variants.vcf` | only with `--vcf` | one multi-sample truth VCF (see "Truth VCF") |
| `plots/PRODUCT.svg` | only with `--plot` | dotplot of each product against the input (see "Quick visualisation of outputs") |

`--zip` BGZF-compresses every FASTA written. BGZF is compatible with gzip, pggb, and minigraph-cactus (if using --cactus, the seqfile will point at the `.gz` files).

## Ploidy

Each product is one **sample** ("sample" is the PanSN and Cactus term for it, so it is used here and in [Sequence names](#sequence-names)), and a sample can have several haplotypes. Above ploidy 1 a product is written as one FASTA per haplotype. There are two ways to set how many haplotypes:

**1. `--ploidy N` with an ordinary FASTA.** Mangle copies every input contig N times, one copy per haplotype. Each variant is placed on one haplotype only, picked at random (so every variant is heterozygous), and nested variants stay on their parent's haplotype. A haplotype that gets no variants is simply identical to the input. The number of variants is free to be above or below N.

```
pixi run mangle -s spec.csv --ploidy 2 input.fasta
```

**2. A PanSN-named FASTA, no flag.** Name the records `sample#haplotype#contig` and mangle reads the ploidy from the headers. The haplotypes can differ, as real ones do. Variants are again placed on one haplotype each.

```
>HG002#1#chr1
>HG002#2#chr1
```

`examples/panSN_input.fasta` is a small ploidy-2 example (`pixi run example_pansn`). If `--ploidy` is also given it must match the headers (`--ploidy 3` with the file above is an error), so a mismatch is caught rather than guessed at. These inputs are refused: records from more than one sample, a mix of PanSN and plain names, a repeated sample/haplotype/contig, a non-numeric haplotype, and names with other than three `#`-separated fields.

Without `--ploidy` and with plain names, nothing changes: one haplotype, written as `0`.

In the truth files (`variants.bed`, `resolved_catalogue.tsv`) a variant's contig is `CONTIG_hapN` when ploidy is above 1, so you can tell which haplotype carries it, and its position is in that haplotype's own coordinates. `products.tsv` lengths add up all haplotypes. Output size grows with ploidy, and `--max_output_size` counts it.

With ploidy above 1 each haplotype is written to its own file (`product_0001_h1.fa`, `product_0001_h2.fa`), holding that haplotype of every contig, so each file is a single assembly for Cactus. `pggb.fa` still holds everything.

Ploidy is limited to 12 (about the most seen in animals); more is refused, from `--ploidy` or from PanSN headers.

Not supported yet: homozygous variants (a variant on every haplotype).

### Reference sample above ploidy 1

Cactus needs a haploid reference sample and refuses any other sample whose name starts with the reference's; pggb (`vg deconstruct`) also picks reference paths by name prefix, and with `-V product_0000#1` the reference's other haplotype gets no genotype column. So above ploidy 1, haplotype 1 of `product_0000` is written as its own sample, `product_0000_ref` (header `product_0000_ref#0#chr1`, in the per-product FASTA, `pggb.fa` and the Cactus seqfile), and `--reference` / `-V` use that name. The other haplotypes keep the product name (`product_0000#2#chr1`) and appear as a `product_0000` column in the pggb/Cactus VCF (`.|0`: haplotype 1 is the reference and has no call). `product_0000` is not prefixed by `product_0000_ref`, which is what Cactus's prefix check looks at. Files keep their names (`product_0000_h1.fa`). With ploidy 1 nothing changes: the reference is `product_0000`.

Plain-FASTA `--ploidy N` makes the haplotypes of `product_0000` identical, so the extra columns there carry no information; with PanSN input they can differ.

## Sequence names

Every FASTA record is named `PRODUCT#HAP#CONTIG` ([PanSN](https://github.com/pangenome/PanSN-spec)) for compatibility with graph building tools.

* **PRODUCT** is `product_0000` for the unmodified input, then `product_0001`, `product_0002`, ... in output order. Numbers are zero-padded to at least 4 digits.
* **HAP** is the haplotype: `0` when there is one haplotype (the Minigraph-Cactus convention for haploid samples), otherwise `1` to N (see [Ploidy](#ploidy)). PanSN input haplotypes are renumbered `1` to N in order.
* **CONTIG** is the input name up to the first space (for PanSN input, its last field).

With ploidy 1, these headers are kept under `--cactus` too. Cactus takes the sample name from the seqfile and strips everything up to the last `#` in a contig header, so its graph paths are still `product_0001#0#contig`, and the same files work for pggb.

| input header | ploidy | product | output header(s) |
|---|---|---|---|
| `>chr1 Homo sapiens chromosome 1` | 1 | the input | `>product_0000#0#chr1` |
| `>chr1 Homo sapiens chromosome 1` | 1 | first product | `>product_0001#0#chr1` |
| `>scaffold_2` | 1 | second product | `>product_0002#0#scaffold_2` |
| `>chr1` | `--ploidy 2` | first product | `>product_0001#1#chr1`, `>product_0001#2#chr1` |
| `>HG002#1#chr1` only | 1 (from header) | first product | `>product_0001#0#chr1` |
| `>HG002#1#chr1`, `>HG002#2#chr1` | 2 (from headers) | first product | `>product_0001#1#chr1`, `>product_0001#2#chr1` |
| `>HG002#1#chr1`, `>HG002#2#chr1` | 2 (from headers) | the input | `>product_0000_ref#0#chr1`, `>product_0000#2#chr1` ([why](#reference-sample-above-ploidy-1)) |

Plain input contig names that appear twice are an error, since the output names would not be unique.

## Column reference

**`variants.bed`** has no header line (standard BED, so bedtools/IGV read it directly). Tab-separated,
BED6 plus two extra columns, 0-based half-open, in the coordinates of the **original input**:

| # | column | meaning |
|---|---|---|
| 1 | chrom | input contig name (up to the first space) |
| 2 | start | 0-based start |
| 3 | end | end, exclusive. Insertions are zero-length (`start == end`) |
| 4 | name | variant `id` from the catalogue |
| 5 | score | always `0` (placeholder required by BED6) |
| 6 | strand | always `.` |
| 7 | type | `snp` `ins` `del` `inv` `dup` `cnv` |
| 8 | parent | `id` of the enclosing variant, or `.` if top-level |

A nested variant is placed in its parent's unmodified frame, so it falls inside the parent's interval. One
row per variant, whether or not it appears in a given product, except variants inside inserted sequence: they have no
original coordinate and are not listed here (see `resolved_catalogue.tsv`).

**`resolved_catalogue.tsv`** has a header line:

| column | meaning |
|---|---|
| `id`, `type`, `parent` | as in the variant catalogue (`parent` is `.` if top-level) |
| `contig` | input contig name |
| `ref_pos_1based` | 1-based start in the original input. For a variant inside inserted sequence, the insertion point |
| `len` | drawn length (1 for `snp`; inserted length for `ins`; unit length for `dup`/`cnv`) |
| `copies` | total copy number (`dup` 2, `cnv` n, otherwise 1) |
| `ref`, `alt` | `snp` only: reference and substituted base (`.` otherwise) |
| `ins_offset` | for a variant inside inserted sequence, its 0-based offset within that sequence, else `.` |

For `ins`/`del`, `ref_pos_1based` is one more than the VCF POS, because the VCF uses the anchor-base
convention.

## Nesting semantics

* A child is placed inside its parent's input region; siblings never overlap. Positions are
  independent of which variants end up active.
* Child of `inv`: applied before the inversion, so it appears reverse-complemented
  (SNP at the mirrored position, complemented allele).
* Child of `dup`/`cnv`: lands in one extra copy (the last); the other copies stay pristine.
* Child of `ins`: placed inside the generated inserted sequence.

## Truth VCF

`--vcf` writes a multi-sample `variants.vcf` with respect to the unmodified input (i.e. `product_0000`, or its first haplotype when ploidy >1).

- `#CHROM` is the reference's PanSN name (`product_0000#0#chr1`; `product_0000_ref#0#chr1` above ploidy 1).
- Each product is listed as a sample column with a genotype (`0` = reference, `1`, `2`... = ALT number; phased genotypes for ploidy above one, e.g. `0|1`).
- Alleles are real sequence, not symbolic
- SNPs are bare, ins/del are anchored on the preceding base (on the following base when the variant is at the first base of a contig), inv replaces its region, and dup/cnv are written as the extra copies inserted after the anchor base (as pggb reports a repeat; `SVLEN` is the bases added, `CN` the total copy number). Types are also in INFO (`SVTYPE`, `SVLEN`, `END`, `CN`), plus `AC`, `AF`, `AN`, `NS` and the nesting level `LV` (and `PS`, the parent id).

## Options reference

```
Options:
  -s, --spec <SPEC>
          Variant catalogue (CSV with a header naming every column: id, type, length, parent, copies, count, freq)

  -o, --outdir <OUTDIR>
          Output directory
          
          [default: outputs]

      --seed <SEED>
          RNG seed (same seed + same inputs => identical output)
          
          [default: 42]

      --mode <MODE>
          How variants are combined into output sequences

          Possible values:
          - mix:    A population with freely mixing variants, e.g. recombining organisms. Makes `--products` outputs, with each variant carried by a fraction of them (its `freq`). A nested variant must travel with its parent. Linkage disequilibrium is not (yet) accounted for
          - ladder: One lineage gaining changes over time, e.g. serial passage or tumour progression: unmodified input, v1, v1+v2, v1+v2+v3, ... (spec order; parents always precede children)
          - star:   Each variant on its own (plus its ancestors, since a nested variant needs its parent)
          
          [default: mix]

      --products <PRODUCTS>
          Number of products (samples) to make, not counting the unmodified input. Only for --mode mix

      --freq <FREQ>
          Fraction of products carrying each variant whose `freq` CSV cell is blank: a number in (0,1] or a range such as 0.05-0.5 (default: a skewed random draw, many rare variants and few common). Only for --mode mix

      --ploidy <PLOIDY>
          Haplotypes per sample (a product is one sample) for plain (non-PanSN) input. Above 1, each haplotype is written to its own FASTA (e.g.: product_0001_h1.fa, product_0001_h2.fa). PanSN input (sample#hap#contig) reads ploidy from its headers (if --ploidy is also given it must match). Maximum 12

      --allow_overwrite
          Allow writing into an output directory that already has files in it

      --vcf
          Also write one multi-sample truth VCF (variants.vcf; the unmodified input is the reference)

      --pggb
          Write every output into one multi-sample FASTA (pggb.fa) for pggb, instead of per-product FASTAs (unless --cactus is also given)

      --cactus
          Also write a Minigraph-Cactus (v4) seqfile (cactus_seqfile.txt, absolute paths) and print the cactus-pangenome command

      --zip
          BGZF-compress (.gz) every FASTA written (products and pggb.fa)

      --plot
          Also write a dotplot of every product against the input, one SVG per haplotype of any product that differs from the input (plots/<product>.svg; multi-contig aware)

      --truth_overlay
          Shade the true position of variants on each plot (implies --plot)
          
          mangle knows the ground truth of where it placed each variant on the input genome. A dotplot is an independent measurement, computed from the sequences alone. A truth overlay draws the known answer on top of the measured picture, so you can confirm the plot replicates what was actually simulated. Shown as grey bars on the x (input) axis; variants inside inserted sequence have no input coordinate and are not shown.

      --plot_size <PLOT_SIZE>
          Pixels along the longer axis of each plot
          
          [default: 1000]

      --min_gap <MIN_GAP>
          Minimum distance between top-level variants (bp)
          
          [default: 10]

      --max_output_size <MAX_OUTPUT_SIZE>
          Refuse to run if the FASTA output would exceed this size (suffixes k/m/g, decimal)
          
          [default: 10g]

      --line_width <LINE_WIDTH>
          FASTA line width (60-80)
          
          [default: 70]

  -h, --help
          Print help (see a summary with '-h')

  -V, --version
          Print version
```

## AI disclosure

`mangle` was written using Claude Code with iterative feedback. 
