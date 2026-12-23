# Changelog

## v2.6.2
- **Fixed:** the default `--window` mode now stops with an error if the `.bim` is not sorted by position within each chromosome (as `--window-kb` already did). Previously, linked SNPs could be kept and still be reported as "LD-independent, verified". Files without positions (0) are still accepted.
- **Fixed:** `--make-bed` refuses to run if any output `.bed/.bim/.fam` is a symlink or hard link to an input file. Previously, a linked `.bim` or `.fam` could be emptied.
- **Fixed:** a failed final write (e.g. a full disk) of the `.snplist` or `--ld-scan` files is now reported as an error.
- **Fixed:** the HTML report no longer counts `--exclude-bed` SNPs as non-autosomal; they have their own step.
- The commands suggested by `--ld-scan` now repeat the scan's `--maf`, `--geno`, `--excess-het` and `--autosome-num`.
- `--step` prints a warning that it is ignored.
- `--exclude-bed` accepts more header styles and skips Z, W, EBV, mitochondrial, HLA and decoy contigs.
- Tests run on every push and before release builds.
- Output on position-sorted input is identical to v2.6.1.

## v2.6.1
- Simplified `--ld-scan` output to a single BED file (`<out>.ldscan.regions.bed`, strong regions only; header-only with an explanatory comment when withheld on slow >1 Mb LD decay), removing `.ldscan.moderate.bed` to avoid user confusion about which BED file to pass to `--exclude-bed`.

## v2.6.0
- Added `--ld-scan`: fast (~1.5–3 s), thread-deterministic diagnostic mode (requires `>= 2` polymorphic autosomes; `--scan-max-kb` in `3500–50000`) estimating empirical inter-chromosomal background LD (`lambda`, `p0(t)` from 1M trans pairs), 3–5 Mb cis baseline, cumulative-tail physical window recommendation (`d*` at `<= 0.01` significant excess edges/SNP, Poisson `p < 0.01`; reports explicit non-convergence with remaining tail if not reached within 2 Mb; tagged `[UNRELIABLE]` when `lambda > 1.5`), background-calibrated chance-edge warnings, and tiered long-range LD regions scanned from a fixed 1 Mb start (`.ldscan.regions.bed` for strong regions, `.ldscan.moderate.bed` with `tier` column always written for review; `--exclude-bed` included in the recommended command when strong regions are written; regions tagged `[PROVISIONAL]` when `lambda > 1.5`, and withheld from `.ldscan.regions.bed` into `.ldscan.moderate.bed` when slow >1 Mb cis decay is detected).
- Added `--annotate-build hg19|hg38` (opt-in) to label known human long-range LD loci (`MHC`, `8p23.1_inv`, `17q21.31_inv`, `LCT`) and pericentromeric regions (`chrN_pericentromeric`).
- Added `--exclude-bed <path>`: excludes 0-based half-open BED intervals before QC and LD pruning using `O(M log R)` merged-interval binary search (skips non-autosomal, unplaced/alt contigs, header lines, and zero-length intervals with a warning; logs per-region counts).
- Added `--residual-ld` (opt-in): reports observed residual pairs with `r^2 >= threshold` within 1 Mb (`<= 300 kb` and `300 kb–1 Mb`) after pruning alongside reference trans `lambda`.
- Existing pruning output is byte-for-byte identical to v2.5.1.

## v2.5.1
- Native Rust coverage-aware LD pruning with `--window`, `--window-kb`, `--maf`, `--geno`, `--excess-het`, `--weighting`, `--transv`, `--autosome-num`, `--make-bed`, and self-contained HTML `--report`.
