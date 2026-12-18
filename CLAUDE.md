mangle is a rust tool for simulating types of structural variation.

It is intended for producing haplotypes for downstream pangenome construction, as a support tool in prototyping/troubleshooting pangenome related tasks/applications.

Call: `mangle [--args] -s <spec.csv> <input.fasta>`. Details, flags and semantics live in README.md and `mangle --help`;
don't duplicate them here. Build/test with `pixi run build` / `pixi run test` (Rust comes via pixi).
Outstanding work lives in `agenda.md` *untracked*; release notes in `CHANGELOG.md`.

## Code layout (library crate + thin `main.rs`)
`spec.rs` parse/validate the CSV -> `plan.rs` draw every random choice once -> `sets.rs` pick which subsets become
products -> `limits.rs` size/safety checks (run before anything is written) -> `apply.rs` build each product and
stream it -> `io.rs` FASTA read/write -> `truth.rs` resolved catalogue, products.tsv, BED, VCF; `plot.rs` dotplots for `--plot` (k-mer index, density matrices, SVG/PNG, multi-contig). Tests are in `tests/`
(`golden.rs` pins exact output for a fixed seed, `limits.rs`, `nesting.rs`). `scripts/` holds the product_variants helper used by a pixi task.

## Coding assistant rules
- when making a change to code, document it succintly and with minimal jargon under the relevant release tag in CHANGELOG (tag is the active git branch)
- Update relevant readme sections
- Minimise bloat and code redundancy. If you find older areas of code matching this description, ask for feedback with details on whether to refactor or not
- never stage, commit, or PR

## Settled rules
- Input must be .fasta/.fna/.fa. N stretches are left alone (variants are never placed over N).
- Input genome is always output as `product_0000` (the reference). Same seed + inputs = identical output.
- All random choices are drawn once into a plan; every product is a subset of it (variant positions are stable
  across products). Don't draw randomness per product.
- Fixed-size types warn and carry on rather than fail (snp is always 1 bp, `copies` only applies to cnv, dup is always 2).
- `single` mode includes a variant's ancestors, since a nested variant needs its parent.
- Safety limits are checked up front so a refused run writes nothing: `--max_output_size` (default 10g), 500 cnv copies,
  1 GB growth per variant, 10,000 variants in the spec (each row counts its `count`), 100 products, 250,000 variants x products in mix, 1,000 placement attempts per variant, nesting depth 10, input FASTA line/record caps, and a quick check that
  the top-level variants fit on the reference. `original` and `combined` are reserved ids; ids are case-insensitively unique.
- Product naming is `product_0000` (unmodified input), `product_0001`, ... in output order; FASTA records are PanSN
  `product_NNNN#0#contig` (contig = input name up to first space, only the last `#` field kept if already PanSN;
  collisions are an error). Haplotype field is always 0 for now. `|` in names breaks PGGB/PanSN, so avoid it.
- Every run writes mangle.log (command line, params, md5 of the CSV), products.tsv (variants per product, as ids
  or `variant_rows` ranges when any product has >20), and resolved_catalogue.tsv (catalogue with all random choices
  resolved).
- variants.bed (original-reference coordinates) is always written
- a VCF per product is opt-in via the plain flag `--vcf` and never written for the unmodified `product_0000`
- `--cactus` adds a Cactus v4 seqfile. Per the current (v4) Cactus docs (doc/pangenome.md, "Sample Names"), a haploid sample/reference is just the name; diploid/polyploid samples are `SAMPLE#HAPLOTYPE` (`product_0001#1`, `product_0001#2`), one seqfile line and one FASTA per haplotype. The old `SAMPLE.HAPLOTYPE` form is only a deprecated backward-compat reading, so don't use it.
- Above ploidy 1 the reference's haplotype 1 is the haploid sample `product_0000_ref` (header `product_0000_ref#0#contig`, seqfile name, `--reference`, pggb `-V`, VCF `#CHROM`); its other haplotypes stay `product_0000#2`... (Cactus: reference is haploid and no other sample may be prefixed by its name). Ploidy 1 unchanged.
- Ploidy above 1 writes one FASTA per haplotype, `product_NNNN_hH.fa` (ploidy 1 stays `product_NNNN.fa`); pggb.fa holds everything
- `--plot` (opt-in, plain flag) writes `plots/<product>[_hH].svg`, one per haplotype (input haplotype on x, product haplotype on y), origin bottom-left; `--truth_overlay` implies it and shades only the variants that product carries; plot length limit is checked up front.
- `--zip` BGZF-compresses every FASTA written
- `--pggb` writes pggb.fa instead of the per-product FASTAs (both if `--cactus` is also given)
- Boolean options are plain flags, not `--x true/false`.
- `--min_gap 0`: top-levels may touch but never overlap. Nesting should only occur when asked for in the spec.
