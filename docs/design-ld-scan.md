# Design: `--ld-scan` and `--exclude-bed`

Status: implemented in v2.6.0.
Revision 4: requires `>= 2` polymorphic autosomes and `--scan-max-kb` in `3500–50000`; cumulative-tail `d*` (`<= 0.01` significant excess edges/SNP above the 3–5 Mb cis baseline, Poisson `p < 0.01`; explicit non-convergence output with remaining tail if not reached within 2 Mb; `[UNRELIABLE]` if `lambda > 1.5`); fixed 1 Mb long-range scan start; `--exclude-bed` included in the recommended command when strong regions are written; tiered Strong (`.ldscan.regions.bed`) vs Moderate (`.ldscan.moderate.bed` with `tier`, always written; `[PROVISIONAL]` if `lambda > 1.5`; withheld into `.ldscan.moderate.bed` on slow >1 Mb decay); `O(M log R)` merged-interval BED exclusion skipping non-autosomal/unplaced/header/zero-length lines; `--residual-ld` reports observed `<= 1 Mb` counts and trans `lambda` (no inflated post-pruning expected count).

## Motivation

The widely used `--indep-pairwise 200 25 0.4` setting (Behar et al., 2010; Lazaridis et al., 2014) was developed on ~600k-SNP arrays, where a 200-SNP window spans roughly 0.8–1 Mb. Because the window is counted in variants, its physical span shrinks on denser panels:

| Panel | Autosomal SNPs | Median span of 200 SNPs | IQR | 5–95% |
|---|---|---|---|---|
| Human Origins (v54.1) | 593,124 | 804 kb | 635–1,047 kb | 469–1,550 kb |
| 1240k (Southern Arc) | 1,150,639 | 419 kb | 333–541 kb | 243–799 kb |
| 2.14M (v66.2) | 1,878,396 | 252 kb | 191–338 kb | 127–526 kb |

(Pre-QC spans; QC widens them somewhat.)

On the 2.14M panel, standard PLINK pruning leaves 520–10,086 pairs with r² > 0.4 within 1 Mb, while a 1 Mb physical-window control leaves 0–6 at no cost in panel size (`paper_benchmarks/summary_data/residual_ld.tsv`). Separately, long-range LD regions (e.g. the MHC in East Asian references) can still dominate a PC after any pruning setting, and only explicit region exclusion removes them.

`--ld-scan` describes LD in the user's LD reference, recommends a physical window, warns when the r² threshold is too close to the reference's background correlation, and writes a BED file of long-range LD regions. `--exclude-bed` lets a pruning run drop those regions.

## Why the null must be empirical (test results)

A panmictic null (n·r² ≈ χ²₁ for unlinked SNPs) does not hold for real LD references. Test: for each of the three downstream-benchmark reference sets (2.14M, post-QC `anchors_qc` from `08_smartpca_2m_*_40k`), 1,000 random SNPs were drawn (seed 1) and r² computed for all ~390,000 **inter-chromosomal** pairs (unlinked by construction; mean-imputed missing genotypes).

| Reference | n | λ = mean n·r² | 99.9th pct r² | Observed r² ≥ 0.1 | χ²₁ null | Observed r² ≥ 0.2 | χ²₁ null | Observed r² ≥ 0.4 | χ²₁ null |
|---|---|---|---|---|---|---|---|---|---|
| Global (worldwide HGDP) | 172 | **2.37** | 0.239 | 1.3×10⁻² | 3.4×10⁻⁵ | 1.9×10⁻³ | 4.5×10⁻⁹ | **1.2×10⁻⁴** | 1.1×10⁻¹⁶ |
| Regional W/SC Eurasia | 90 | 1.07 | 0.145 | 4.4×10⁻³ | 2.7×10⁻³ | 2.1×10⁻⁴ | 2.2×10⁻⁵ | 7.6×10⁻⁶ | 2.0×10⁻⁹ |
| East Asia (CHB/JPT/CDX) | 120 | 1.02 | 0.099 | 9.7×10⁻⁴ | 5.3×10⁻⁴ | 3.0×10⁻⁵ | 9.6×10⁻⁷ | 0 | 4.3×10⁻¹² |

Conclusions:

- **Population structure inflates background r² genome-wide.** In the worldwide reference, unlinked SNPs are correlated 2.4× more than the null expects, and pairs at r² ≥ 0.4 are ~10¹² times more frequent than predicted. A χ²-based Poisson test would flag normal regions across the genome.
- **The tails are heavy even without structure.** Regional and East Asian references have λ ≈ 1, yet extreme r² values are 10–1,000× more frequent than χ²₁ predicts (most likely low-MAF SNPs, whose r² distribution is not χ²).
- **Implication for `residual_ld.tsv`:** with a background rate of ~10⁻⁴ at r² ≥ 0.4, part of the Global row's residual pairs may reflect structure-driven correlation rather than physical linkage. The comparison between methods remains fair (same reference for all), but the absolute Global counts should not be read as pure LD.
- **Fix adopted below:** estimate the background from sampled inter-chromosomal pairs in the user's own reference. This captures sample size, structure and MAF effects together. It does not capture admixture LD, which is intra-chromosomal and decays over cM distances; admixed references may still show elevated long-range signal (reported as a caveat).

## CLI

```
# 1. Scan (no pruning)
ldprio --bfile data --ld-samples ref.txt --ld-scan --out scan \
       [--maf 0.01 --geno 0.05 --excess-het auto]   # same QC as a pruning run
       [--r2 0.4]                  # threshold to evaluate (default 0.4)
       [--window 200]              # current variant-count window to evaluate (default 200)
       [--scan-max-kb 5000]        # long-range search distance (default 5000)
       [--scan-anchors 20000]      # random anchors for the decay curve (default 20000)
       [--annotate-build hg19|hg38]  # optional human region labels (off by default)
#  → scan.ldscan.txt, scan.ldscan.decay.tsv, scan.ldscan.regions.bed

# 2. Prune, excluding the reviewed regions
ldprio --bfile data --ld-samples ref.txt --priority-samples low.txt \
       --exclude-bed scan.ldscan.regions.bed --window-kb 850 --out pruned
```

- `--ld-scan` is a standalone mode: load, QC, scan, exit. No pruning.
- `--priority-samples` is optional under `--ld-scan` (used only to report priority sites lost per region if supplied).
- Pruning-only flags are ignored under `--ld-scan`, with a warning.
- QC is identical to a pruning run, so the scan describes the SNP set that would be pruned.
- There is deliberately no one-step "scan and exclude" option: regions are excluded only when the user passes a BED file explicitly, after reviewing it.
- Dropped from scope: `--scan-r2` trade-off table (multiple full prunes inside a diagnostic; no ground-truth answer).

## Analyses (in execution order)

### 0. Empirical background

- Sample 1,000,000 inter-chromosomal SNP pairs (random SNPs on different chromosomes; ~0.1–0.2 s with the bit-packed kernel).
- From these: λ = mean n·r² (n = jointly called reference samples per pair), and the background rate p₀(t) = share of pairs with r² ≥ t, for the user's threshold t and a grid of thresholds.
- If p₀(t) is estimated as 0, use the upper 95% bound (3 / pairs sampled = 3×10⁻⁶) as a conservative rate.
- Why 1,000,000 and not 100,000: with zero observed hits (e.g. East Asia at r² 0.4), 100,000 pairs gives a bound of 3×10⁻⁵; times ~650 partners in an 850 kb window that is ~0.02 chance edges per SNP, a false warning against the 0.01 cut-off. 1,000,000 pairs lowers it to ~0.002.
- **Structure warning:** if λ > 1.5, report "LD reference is strongly structured (λ = X); background correlation between unlinked SNPs is elevated. Consider a more homogeneous LD reference."

### 1. Initial window span and LD decay

- Report the physical span of the user's variant-count window (median, IQR, 5–95%).
- Decay curve: sample `--scan-anchors` random anchor SNPs (default 20,000) and compute r² to every SNP within `--scan-max-kb`. Bin by distance (25 kb bins to 1 Mb, coarser beyond). Per bin: pairs tested, share with r² ≥ threshold, excess over background (share − p₀), and 50th/95th/99th percentiles of r².
  - On 2.14M (~800 SNPs/Mb): ~16M pairs to 1 Mb; each 25 kb bin gets ~400k pairs, so a 1-in-1,000 rate is estimated to about ±5%.
  - Early stop: end the decay scan once several consecutive bins fall below the cut-off.
- **Initial d\*₀:** computed per chromosome as the smallest distance beyond which the excess over background falls below 10⁻³; take the **median across chromosomes**. Long-range regions are confined to a few chromosomes (MHC on chr6, 8p23.1 on chr8), so the median is robust to them. This breaks the dependency between d\* and analysis 2.

### 2. Long-range LD regions → BED

Only **long-range** LD is flagged: pairs above the threshold farther apart than the decay distance. Ordinary dense haplotype blocks are what pruning handles; excluding them would discard data and cost priority-sample sites.

- **Anchors:** spaced by physical distance (the nearest post-QC SNP every 25 kb), so density is comparable across arrays. A fixed SNP stride would give ~40 anchors/Mb on 2.14M but ~10/Mb on Human Origins and fewer on sparse arrays.
- **Test range:** each anchor against SNPs from a fixed **1 Mb** start to `--scan-max-kb`. On 2.14M: ~1.2×10⁵ anchors × ~3,000 partners ≈ 3.6×10⁸ pairs; a few seconds on 8 threads.
- **Count:** record each hit (r² ≥ threshold) against both SNPs' 500 kb bins.
- **Flag (background-calibrated):** expected hits per bin = pairs tested × p₀(t) from analysis 0. Flag a bin only if observed hits significantly exceed expectation (Poisson test, Bonferroni over bins) **and** hits ≥ 5.
- **Regions:** merge flagged bins less than 1 Mb apart. Region boundaries are the outer edges of the **flagged bins only**; partner SNPs outside flagged bins do not extend a region (prevents one noisy hit at 4.9 Mb from inflating a region by Mb). Drop single-bin regions unless strongly significant.
- **Labels:** generic `region_1`, `region_2`, … by default. Human labels (MHC, 8p23.1, 17q21.31, LCT) only with `--annotate-build hg19|hg38`. No build auto-detection: ldprio is used on non-human data (`--autosome-num`) and subset panels, where guessing would mislabel.

Output format (standard BED: 0-based start, end-exclusive):

```
#chrom  start     end       name      n_hits  expected  max_dist_kb  max_r2
6       25000000  34000000  region_1  1843    2.1       4950         0.91
8       7500000   12500000  region_2  622     1.4       3870         0.78
```

(With `--annotate-build hg19`, `name` becomes `MHC`, `8p23.1_inv`, etc.)

The summary also reports, per region, SNPs contained and (if `--priority-samples` is given) priority-sample sites that excluding it would cost.

### 3. Final d\* and window recommendation

- Recompute the decay curve excluding flagged regions; **d\*** = smallest distance beyond which the excess over background falls below 10⁻³ (fixed; not exposed as a flag initially), rounded up to 50 kb.
- **Primary recommendation:** `--window-kb d*` (and the PLINK equivalent `--indep-pairwise <d*>kb 1 <t>`).
- **Variant-count equivalent (diagnostic line, not a second command):** for each post-QC SNP, count SNPs within d\* downstream on the same chromosome; report the 95th percentile as the variant count that would reach d\* at 95% of positions. Kept for users accustomed to `200 25 0.4`, but presented as information, since it over-reaches in dense regions and depends on the panel and QC.
- Report the fraction of positions at which the user's current window (default 200) reaches d\*.

### 4. Background-calibrated chance warning

- Expected chance edges per SNP at the recommended window = (pairs tested per SNP) × p₀(t), using the empirical background from analysis 0 (not χ²₁).
- Warn if > 0.01 per SNP, and report the smallest t on the threshold grid that keeps chance edges below 0.01 per SNP, or state that the reference is too small/structured.

### Related pruning-run option: `--residual-ld` (opt-in)

After pruning, count pairs still ≥ threshold within 1 Mb (as `paper_benchmarks/scripts/13_residual_ld.py` does) and add them to the console and HTML report, alongside the expected count from the empirical background (so structured references are not misread as residual linkage). Off by default (~10–20% extra time).

## `--exclude-bed regions.bed`

- Accepts any BED file: scan output, the Price et al. (2008) list, or hand-edited.
- Applied right after loading the .bim and **before QC**, so excluded SNPs never enter the LD graph, scoring, cleanup, recovery or output (same as PLINK `--exclude range`).
- Coordinates: BED is 0-based half-open, .bim is 1-based. Exclude a SNP if `start < pos <= end`. Unit-test this boundary.
- Accepts `chr6` and `6`. Errors on unresolvable chromosome names.
- Logged in console and HTML report: regions read, SNPs excluded per region, priority sites lost.

## Output summary example (`scan.ldscan.txt`)

Numbers illustrative for 2.14M:

```
LD reference: 172 samples. Background (inter-chromosomal pairs):
  lambda = 2.37; P(r² >= 0.4 | unlinked) = 1.2e-4
  WARNING: LD reference is strongly structured; background correlation
  between unlinked SNPs is elevated. Consider a more homogeneous reference.

LD decays to background (excess < 1e-3 at r² 0.4) by:  850 kb

Recommended:
  ldprio  --window-kb 850 --r2 0.4
  PLINK   --indep-pairwise 850kb 1 0.4

  (A variant-count window would need ~1,100 SNPs to reach 850 kb at 95% of
   positions on this panel after QC. Your current window, 200 SNPs, spans a
   median of 252 kb and reaches 850 kb at only 4% of positions.)

Chance edges at r² 0.4 and 850 kb: 0.08 per SNP (WARNING: > 0.01)

Long-range LD regions flagged: 2 (written to scan.ldscan.regions.bed)
  6:25.0-34.0 Mb   region_1   1,843 hits (2.1 expected)  4,212 SNPs; 31 priority sites
  8:7.5-12.5 Mb    region_2     622 hits (1.4 expected)  2,980 SNPs; 18 priority sites
```

## Why a physical window is the primary recommendation

- LD decays with physical (genetic) distance, not SNP count.
- A variant-count window's span varies ~4-fold within one panel (127–526 kb on 2.14M) and shifts with QC and with each cleanup pass (ldprio counts the window among surviving SNPs).
- d\* is a property of the reference population and transfers across arrays; a SNP count does not.
- Lengthening a variant-count window enough for sparse regions inflates pairs tested in dense regions, and with them chance edges.
- Downsides: per-SNP cost varies with local density (handled by the existing chunked parallelism in `build_ld_graph_window`); PLINK needs step 1 with kb windows; physical distance is still a proxy for recombination (a future `--window-cm` could use a genetic map when the .bim has one).

## Performance

All analyses share the existing bit-packed r² kernel.

| Step | Expected time (2.14M, ~120–360 refs, 8 threads) |
|---|---|
| Load + QC | dominates (as in a pruning run) |
| Background (1M trans pairs) | ~0.1–0.2 s |
| Decay (20k anchors, to 1 Mb) | ~0.1–0.5 s |
| Long-range (25 kb anchors, 1–5 Mb) | a few seconds |
| `--residual-ld` after pruning (opt-in) | ~1–3 s |

On 1240k with 292 references, a full `--ld-scan` is expected at ~5–10 s, mostly .bed reading and QC. No extra memory beyond the LD matrix: pairs are binned on the fly.

## Code changes

- **`src/ld.rs`:** factor the kernel of `pair_r2_ge` into `pair_r2(a, b) -> Option<(f64, u64)>` (r² and jointly called sample count); `pair_r2_ge` becomes a thin wrapper so pruning output is unchanged. Add parallel anchor-based scanning reusing the per-chromosome chunking of `build_ld_graph_window`.
- **`src/scan.rs` (new):** inter-chromosomal background and λ, anchor selection (random for decay; physical spacing for long-range), decay binning, per-chromosome d\*₀ and median, background-calibrated Poisson flagging, bin merging (no partner-based widening), optional build labels, final d\* and variant-count diagnostic, BED and TSV writers.
- **`src/plink.rs`:** `read_bed_regions()` and a position filter applied to `Bim::read_autosomes` output before QC.
- **`src/main.rs`:** flags `--ld-scan`, `--exclude-bed`, `--scan-max-kb`, `--scan-anchors`, `--annotate-build`, `--residual-ld`; `--ld-scan` branch after QC, returning before graph construction.
- **`src/report.rs`:** LD-scan section (decay plot with background line, regions table) and residual-LD / excluded-region rows.

## Validation

- **Unit tests:**
  - Synthetic block-LD panel with known decay recovers d\*.
  - Synthetic two-population panel: λ > 1 detected, structure warning raised, no regions flagged from structure alone.
  - Zero background hits: the 3/N bound with N = 1,000,000 does not trigger the chance-edge warning at an 850 kb window.
  - Planted long-range block is flagged; no regions flagged on shuffled data.
  - A single distant noisy hit does not widen a region beyond its flagged bins.
  - BED boundary (`start < pos <= end`) and `chr` prefix handling.
  - `pair_r2_ge` output unchanged after refactor (existing determinism tests).
- **Real data (paper_benchmarks references):**
  - Background: reproduce the λ values above (Global ≈ 2.4; Regional and East Asia ≈ 1.0).
  - d\* broadly similar across HO, 1240k and 2.14M for the same reference population.
  - Pruning with the suggested `--window-kb` reproduces the near-zero residual pairs of the 1 Mb control in `residual_ld.tsv`.
  - 358 East Asian references (2.14M): MHC flagged. 199 NW European references: MHC and 8p23.1 flagged. Global reference: no genome-wide over-flagging despite λ ≈ 2.4.
  - Re-running `11_loadings_by_arm.py` with `--exclude-bed` should drop the East Asian PC2 MHC share (~27% under ldprio) to near zero.

## Decisions (former open questions)

1. **d\* cut-off:** fixed at 10⁻³ excess over background; expose as `--scan-eps` only if requested.
2. **Build labels:** opt-in via `--annotate-build hg19|hg38`; no auto-detection.
3. **`--residual-ld`:** opt-in, off by default.
4. **Release:** v2.6 after the v2.5.1 paper is submitted; not mentioned in the manuscript. Kept ready in case reviewers ask about physical windows or long-range LD exclusion.
