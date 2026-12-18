# Changelog

## [0.2.1] - 20261218

### Changed
- Above ploidy 1, haplotype 1 of the unmodified input (i.e. "product_0000#1") is now designated as a standalone haploid sample, `product_0000_ref`. The fasta file name is unchanged, but the FASTA header becomes, e.g.: `product_0000_ref#0#chr1`. It also changes the Cactus seqfile sample name, the cactus `--reference` suggestion, pggb `-V` suggestion, and the VCF reference `#CHROM` column.
- Haplotypes other than number 1, e.g.: `product_0000#2` remain unchanged. They will now appear as a `product_0000` column when run through graph builders + vg deconstruct, with the first haplotype always represented as missing (`.|0`). That missing genotype (`.`) by definition is the reference allele (`0`).
- Reasoning: cactus needs a haploid reference and refuses additional seqfile rows sharing that prefix. If a diploid sample is in the seqfile (product_0000#1 & #2), one haplotype cannot be selected as the reference.
- `pggb` on the flipside did accept such references, however the other haplotype got no genotype.
- File names are unchanged. Ploidy 1 is unchanged.
- Known rough edge: product_0000 does not appear as a genotype column in mangle's vcf. If starting from a haploid input, or a panSN input with identical haplotypes, this is not an issue. The edge case is when a user provides a panSN input in which the haplotypes *already* differ. Since mangle didn't introduce those variants, it doesn't know about them. Graph builders on the other hand *will* detect these differences between haplotypes and they'll be found in the product_0000 genotype column, and other products that inherit them. User caution is therefore required when introducing multiple variant sources, as this could complicate interpretation.

### Removed
- `--drop_input` (and its aliases). `product_0000`, the unmodified input, is now always written and is always the reference.

## [0.2.0] - 20261217

### Changed
- With several haplotypes, `variants.vcf` is now written against one reference haplotype only (the first, `product_0000#1#chr1`; the same one the `pggb`/`cactus` commands use) instead of against every haplotype of `product_0000`. Genotypes are phased, one value per haplotype (`0|1`), and `AN` counts every haplotype. Haploid output is unchanged.
- `--vcf` now writes one multi-sample `variants.vcf` (reference = the unmodified input; products are the samples; sequence alleles with `SVTYPE`/`SVLEN`/`END`/`CN`, `AC`/`AF`/`AN`/`NS`, `LV`/`PS` for nesting) instead of one sites-only VCF per product. It is refused with `--drop_input`. See the README "Truth VCF".
- The two existing modes are renamed after the family tree they imply: `cumulative` is now `ladder` (one lineage gaining changes over a time series) and `single` is now `star` (independent lineages from one ancestor). The old names are not kept. `--help` gives a short biological example for each.
- The variant catalogue is now a CSV that must start with a header naming every column (`id,type,length,parent,copies,count,freq`), in any order and any case. An empty cell is a blank value; in the `parent` column an empty cell or `.` means top-level (`.`, `-`, `0` and `none` can't be variant ids). A missing, repeated or unknown column, or a row with a different number of cells than the header, is an error with its line number. Tab- or whitespace-separated and header-less catalogues are no longer accepted; the `examples/` specs are now `.csv`.

- A new `mix` mode is the default. It makes `--products N` genomes (default 10, plus the unmodified input), each carrying a random subset of the variants, so variants are shared in different combinations (e.g. a recombining population; linkage disequilibrium is not accounted for). The number of products no longer depends on the number of variants. See the README "Run mode options". Use `--mode ladder` or `--mode star` for the old behaviour. Products are never filled in: a product may carry no variants if the requested frequencies leave it none, and `mangle.log` records `products_without_variants: N of M`. The log's `n_products` line replaces a `products:` line that wrongly printed `true` in `mix` mode.
- Wording only: the README and `--ploidy` help now say a product is one "sample" (the PanSN/Cactus term) and that each haplotype is written to its own FASTA. No flags or output names changed.

### Added
- Tagged releases are built by GitHub Actions (`.github/workflows/release.yml`): an x86-64 Linux binary (glibc 2.35 or newer) (`mangle-<tag>-x86_64-linux.tar.gz` + `.sha256`) is attached to the GitHub release, and an Ubuntu 24.04 container with the same binary is pushed to `ghcr.io/cormackinsella/mangle:<tag>` (and `latest`). The release build is now stripped and LTO-optimised.
- The `pggb` command printed by `--pggb` adds `-s` (a quarter of the shortest contig) when contigs are under 20 kb. pggb's default segment length is 5000, and its mapper fails with "reference sketch is empty" on sequences shorter than that.
- `--pggb` now also writes the faidx index pggb requires: `pggb.fa.fai` (and `pggb.fa.gz.fai` + `.gzi` with `--zip`), byte-identical to `samtools faidx`. Built while writing, no extra pass or samtools needed. Per-product FASTAs are not indexed.
- The `cactus-pangenome` command printed by `--cactus` now includes `--gbz --vcf`, so Cactus also writes a GBZ graph, a snarls file and VCFs (`.raw.vcf.gz` keeps nested sites, `.vcf.gz` has top-level sites only).
- `--plot` (and `--plot_size`): a dotplot of every product against the input, written to `plots/` as `.svg` (axes, labels, embedded density image), one per haplotype, named like the haplotype's FASTA, with that haplotype of the input on x. It replaces the external `dnadotplot`, which is gone from `pixi.toml` along with the `plots` and `plotspecific` tasks and `scripts/dotplot_all.sh`. Multi-contig inputs are plotted all-vs-all with contig boundaries and (shortened if needed) names on the axes; origin is bottom-left; same-strand and reverse-complement matches are different colours; variants are shaded on the x axis. `--truth_overlay` (implies `--plot`) shades on the x axis the variants each product carries, from the same coordinates as `variants.bed`. `mangle.log` records how many products were plotted and how many were skipped as identical to the input. See the README "Quick visualisation of outputs". New dependency `png`.
- `pixi run deny` checks dependency licences (`cargo deny`, allow-list in `deny.toml`).
- Placing a variant is now tried 1,000 times (was 20,000) before giving up. The "could not place" error now says how many top-level variants were already placed, the reference size, and what to try (fewer or shorter variants, smaller `--min_gap`, largest variants first).
- `count` column: one row can stand for many variants (`500 snp`, or `15 inv` of `10-60` bp). They are named `id_1`, `id_2`, ... and each draws its own length and position. A child's copies go on different copies of its parent; a child's count cannot exceed its parent's.
- `freq` column (and `--freq` for blank cells): the fraction of products carrying a variant in `mix` mode, as a number or a range. For a nested variant it is the fraction of its parent's carriers (`freq 0.5` on a child of a variant in 20 products gives 10), so `1.0` means every product with the parent. Blank means a skewed random draw (many rare variants, few common). `freq`, `--freq` and `--products` are refused in other modes.
- Ploidy. `--ploidy N` makes every product a sample with N haplotypes (N copies of each input contig, written `product_0001#1#chr1`, `#2#`, ...). Each variant is placed on one haplotype (heterozygous), nested variants stay with their parent. See the README "Ploidy" section.
- PanSN-named input (`sample#haplotype#contig`, e.g. `examples/panSN_input.fasta`) now sets the ploidy from its headers instead of having the sample and haplotype thrown away. If `--ploidy` is also given and disagrees, the run stops before writing anything. Input with several samples, mixed PanSN/plain names, repeated haplotype+contig, or a non-numeric haplotype is refused. This replaces the old "names collide" error for `HG002#1#chr1` / `HG002#2#chr1`.
- With more than one haplotype, truth files name the contig `CONTIG_hapN`. `mangle.log` records `ploidy`.
- Ploidy is capped at 12 (about the most seen in animals), whether from `--ploidy` or PanSN headers.
- Above ploidy 1 each haplotype gets its own FASTA, `product_0001_h1.fa`, `product_0001_h2.fa`, ... (zero-padded from ploidy 10, `_h01`; one haplotype per file, so dotplots and Cactus work). Ploidy 1 still writes `product_0001.fa`. `--cactus` now works with ploidy: one seqfile line per haplotype file, sample `product_0001#1`, `product_0001#2`, ... (the Cactus v4 form) `pggb.fa` still holds everything.
- New example task `pixi run example_pansn` and tests for ploidy (`tests/ploidy.rs`).
- `--cactus` writes `cactus_seqfile.txt` (Minigraph-Cactus v4 seqfile, absolute paths to the product FASTAs). It also prints and logs in the matching `cactus-pangenome` command.
- `--combined` is renamed `--pggb` and its file is now `pggb.fa` (was `all.fa`, then `combined.fa`). `combined` stays a reserved variant id.
- `--pggb` also prints and logs a `pggb` command for `pggb.fa`. On its own it writes only `pggb.fa`, not the per-product FASTAs (they are still written when `--cactus` is also given), so the output is no longer doubled.
- `--zip` compresses every FASTA written (BGZF, gzip-compatible).
- run now stops before reading or writing anything if the output directory already exists AND has files in it. Results from different runs can't get mixed without explicit override (`--allow_overwrite`). This switched off the check: files with the same names are then replaced and others are left in place.
- A quick alphabet check on the input FASTA: the first 100 bases of each of the first 5 records are looked at, and the run stops if a given record has more than 10% non-nucleotide content.
- `mangle.log` now also records the md5 of the input FASTA, plus `line_width`, `combined` and `outdir`, so a run can be replayed and the input checked for changes. The input md5 is computed as the file is read.
- `--max_output_size` (default `10g`, suffixes `k/m/g`): mangle works out how large the total FASTA output will be before writing anything, and stops with a clear message if it is over the limit. It counts every sequence written, including the unchanged input (unless `--drop_input`) and the extra `combined.fa` copy from `--combined`. The estimate is printed at run time and recorded in `mangle.log`.
- Per-variant size limits: a `cnv` may have at most 500 copies, and no single variant (`ins`, `dup`, `cnv`) may add more than 1 GB to the sequence.
- A spec may have at most 10,000 variants, `--products` at most 100, and in `mix` mode variants × products at most 250,000 (refused before anything is placed or built). Duplicate-id checking is now fast for large specs.
- Products are now named `product_0001`, `product_0002`, ... instead of by their variant ids, so names are always unique and short.
    - The unmodified input is `product_0000` (was `original`).
    - `original` and `combined` stay reserved as variant ids, and ids differing only by case (`Var1`, `var1`) are rejected as duplicates.
    - The new `products.tsv` records what each product contains, plus its length
        - `products.tsv` has a `variants` column when every product has 20 or fewer variants (variants listed by name)
        - If any product has 21+ variants, it instead has `variant_rows`, listing the specification rows as ranges
        - `pixi run product_variants [outdir] [product]` can be used to expand either form into a full list of variants
- Variant nesting is limited to 10 levels to avoid overflow issues (a top-level variant is level 1), checked when the spec is read
- Quick up-front check that the top-level variants can theoretically fit on the reference (counting `--min_gap` and ignoring N), so a crowded run fails immediately instead of after thousands of failed placement tries.
- Input FASTA lines longer than 20 MB are refused with a clear error instead of being read into memory (protects against non-FASTA files with no line breaks).
- Input FASTA files with more than 1,000 sequences are refused, and an empty record (a header with no sequence) is reported as soon as it is reached instead of after the whole file has been read.
- A test that pins the exact output for a fixed seed, so a dependency upgrade that changes what a seed produces is caught.
- A test that runs mangle on the `examples/` files in both modes (with `--vcf --combined`) and checks every output file byte-for-byte (by md5), so any unintended change to the output is caught. The example inputs are checked too.
- Tests for the size estimate (it matches the bytes actually written) and for the limit itself.

### Fixed
- `variants.vcf`: a nested insertion or deletion at the very first base of a contig wrote a wrong REF allele (the first base was repeated). It is now anchored on the base after it, as the VCF spec prescribes for position 1.
- Variant catalogues saved from Excel now load: a leading byte-order mark (which made the first column name unreadable) is ignored, and rows of bare commas (`,,,,,,`) are skipped like blank lines.
- Comments in the catalogue can now follow a variant on the same line (`a inv 100 .  # note`). Before, only whole-line comments worked and an inline one gave a confusing "bad copies" error.
- `.`, `-`, `0` and `none` (any case) can no longer be used as variant ids, since in the parent column they mean "no parent" and the variant could never be nested under.
- `--line_width` now accepts only 60 to 80 and says so otherwise (`0` used to be silently treated as `1`, giving one base per line). The default is now 70, matching NCBI style.
- A parent id now matches case-insensitively, like duplicate ids do (`A inv 100 .` then `b snp . a` used to fail with "unknown parent 'a'").
- A write error (e.g. disk full) on `products.tsv`, `variants.bed`, `resolved_catalogue.tsv`, `mangle.log` or a VCF is now reported and stops the run (it was silently ignored), and file errors now name the file.
- After a write error, mangle now stops straight away instead of finishing the contig first.
- Slightly faster FASTA reading and lower memory use when building large variants.
- A variant with an absurdly large length (e.g. a deletion of 18446744073709551615 bp) now gives an error instead of crashing.
- A FASTA file that does not start with a `>` header now says so, with the line number, instead of a vague message.
- A very large `--min_gap` now gives the normal "could not place variant" error instead of overflowing.
- Very large sizes in the catalogue (for example `20000000000g`) now give an error instead of silently wrapping around.

## [0.1.0] - 2026-11-27

**Full Changelog**: https://github.com/CormacKinsella/mangle/commits/0.1.0

# mangle v0.1.0

First release. `mangle` simulates structural variation and writes a family of related haplotypes for pangenome construction and testing.

## What's in it
- Variant types: `snp`, `ins`, `del`, `inv`, `dup`, `cnv`, as top-level or nested variants.
- Inputs: a FASTA (`.fa`/`.fasta`/`.fna`) and a variant catalogue TSV (`id type length parent [copies]`). Lengths can be fixed or a range.
- Modes: `cumulative` (default, `var1`, `var1+var2`, ...) and `single` (each variant with its ancestors).
- Outputs: one FASTA per product (PanSN names `product#0#contig`), `variants.bed`, `resolved_catalogue.tsv`, `mangle.log`, and optional `--vcf` and `--combined`.
- Reproducible: the same seed and inputs give identical output. N stretches are never touched. Software environment provided via lock files

## How it works (input to output)
1. **Parse** (`spec.rs`): the TSV becomes a validated catalogue. Parents must be declared first, and `snp` and `del` cannot be parents.
2. **Plan** (`plan.rs`): the seeded RNG draws every position, length, allele and inserted sequence once. A top-level variant lives in reference coordinates. A nested variant lives at an offset inside its parent's input region. Top-levels may touch but never overlap. N regions are avoided.
3. **Select** (`sets.rs`): the mode picks which subsets of the plan become products. Every product is a subset of the same plan, so a variant sits at the same place in every product that contains it.
4. **Apply** (`apply.rs`): each product is built recursively. A node (variant) takes its input region, swaps in each active child's realised output, then applies its own operation. A SNP inside an inversion is therefore reverse-complemented with it.
5. **Write** (`io.rs`, `truth.rs`): the reference is held in memory and outputs are streamed to FASTA. The BED, resolved catalogue, log and optional VCFs are written alongside. Truth coordinates are in the original reference frame.

Memory is about 1x the input. Disk is N+1 genome copies for N variants in current default modes.
