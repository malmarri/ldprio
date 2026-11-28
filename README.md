# ldprio

LD pruning that preserves the SNPs your low-coverage samples actually cover — standalone Rust binary, no PLINK or Python required.

Standard `plink --indep-pairwise` picks one surviving SNP per LD block without looking at per-sample missingness, discarding most of the few sites a low-coverage or ancient sample covers. PLINK 2's `--indep-preferred` can protect a list of SNPs, but when two listed SNPs conflict it falls back to allele frequency, so it cannot decide between samples that need different SNPs from the same block. `ldprio` estimates LD from high-quality diploids (`--ld-samples`) and resolves each block by which `--priority-samples` are called there and how many sites each already has, favouring the sparsest, while keeping the output strictly LD-independent.

<p align="center">
  <img src="docs/ld-block.svg" alt="One LD block of five redundant SNPs: high coverage samples have calls at all five, the ancient sample only at s3. plink keeps s1, leaving the ancient sample with no SNP from this block; ldprio keeps s3, so the ancient sample keeps its site. High coverage samples keep one SNP either way." width="860">
</p>

## Install

Download a pre-compiled binary from [Releases](https://github.com/malmarri/ldprio/releases/latest) (no dependencies required):

```bash
# Linux (x86_64, static — works on any HPC cluster)
curl -sL https://github.com/malmarri/ldprio/releases/latest/download/ldprio-linux-x86_64.tar.gz | tar -xz && chmod +x ldprio

# macOS (Apple Silicon)
curl -sL https://github.com/malmarri/ldprio/releases/latest/download/ldprio-macos-arm64.tar.gz | tar -xz && chmod +x ldprio
```

*(Intel macOS and Linux ARM64 archives are also on the Releases page, or build from source with `cargo build --release`.)*

## Quick start

```bash
./ldprio \
    --bfile dataset \
    --priority-samples priority_samples.txt \
    --ld-samples ld_samples.txt \
    --maf 0.01 \
    --make-bed --report \
    --out dataset_pruned
```

- Writes `dataset_pruned.snplist`, plus `.bed/.bim/.fam` (`--make-bed`) and a self-contained HTML summary (`--report`).
- Sample lists: one sample per line (`IID` or `FID<TAB>IID`).
- Only autosomes (chromosomes 1–22) are pruned and written out; for other species set the autosome count with `--autosome-num N`, as in PLINK.

## How it works

1. **Priority pool:** identifies SNPs covered by `--priority-samples`. Nominate the samples your analysis is about (see [Choosing priority samples](#choosing-priority-samples)).
2. **LD-sample QC (optional):** filters autosomes by `--geno`, `--maf`, and `--excess-het` on `--ld-samples`.
3. **LD graph & greedy selection:** computes exact pairwise Pearson r² on `--ld-samples` (use ≥30 high-quality diploids; avoid pseudo-haploids) across the window (`--window` variants, or `--window-kb`), keeps priority-pool SNPs first according to `--weighting`, then fills the rest in genomic order.
4. **Cleanup:** with `--window` (counted in variants, as in PLINK), pruning widens the physical span of the window, so LD checks are repeated in memory until zero residual pairs above `--r2` remain, and SNPs left without a kept LD partner are recovered. With `--window-kb` the window is a fixed distance, so the first pass is already LD-independent and is simply verified.

### Key flags

- **`--weighting`** (how blocks contested between priority samples are settled):
  - `adaptive` *(default)* — combines coverage-normalized fairness with LD-graph awareness; works well for both varying and uniform coverage.
  - `inverse` — static $1 / (\text{called SNPs})$ weighting; favours the sparsest samples.
  - `fair` — samples take turns; evens out total SNPs kept per sample.
- **`--maf` / `--geno` / `--excess-het`** — optional QC calculated on `--ld-samples` before pruning. `--excess-het auto` removes excess-heterozygosity artifacts (`p < 1e-4` for N < 100 else `1e-6`, and `-F_IS > 0.20`) while preserving Wahlund homozygote excess from population structure.
- **`--window` / `--window-kb`** — LD window as a variant count (default `200`, PLINK-compatible) or as a physical distance in kb from `.bim` positions (e.g. `--window-kb 500`; needs a position-sorted `.bim`). A kb window means the same distance on any array and needs no cleanup passes; compare against `plink2 --indep-pairwise 500kb 1 0.4`.
- **`--transv`** — breaks ties in favour of transversions over ancient-DNA-damaged transitions (C↔T, G↔A).

## Options

| Option | Default | Description |
| --- | --- | --- |
| `--bfile` | required | Input PLINK 1 prefix (`.bed/.bim/.fam`) |
| `--out` | required | Output prefix |
| `--priority-samples` | required | Samples whose covered SNPs to favour |
| `--ld-samples` | required | High-quality diploid samples for LD & QC (≥30 recommended) |
| `--window` | `200` | Window size in variants |
| `--window-kb` | off | Window as physical distance in kb (replaces `--window`) |
| `--r2` | `0.4` | r² threshold |
| `--maf` | off | Minimum MAF in `--ld-samples` (e.g. `0.01`) |
| `--geno` | off | Maximum missing rate in `--ld-samples` (e.g. `0.05`) |
| `--excess-het` | off | One-sided excess-het p-value in `--ld-samples` (e.g. `1e-6` or `auto`) |
| `--weighting` | `adaptive` | `adaptive`, `inverse`, or `fair` |
| `--transv` | off | Prefer transversions on ties |
| `--make-bed` | off | Write pruned `.bed/.bim/.fam` |
| `--report` | off | Write self-contained HTML report (`<out>.report.html`) |
| `--max-cleanup` | `10` | Maximum cleanup passes (`--window` only) |
| `--autosome-num` | `22` | Number of autosomes (non-human data; chromosomes `1..N` are pruned) |
| `-t`, `--threads` | `0` | Threads (`0` = all cores) |

## Benchmarks

All comparisons use the full public 1240k dataset from Lazaridis, Alpaslan-Roodenberg et al., *Science* (2022) ([Harvard Dataverse: `doi:10.7910/DVN/3AR0CD`](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/3AR0CD)), **1,150,639 autosomal SNPs × 5,940 individuals**, and its 593,124 autosomal Human Origins (HO, v54.1) sites (`plink --extract`; individuals, calls and settings unchanged).

`ldprio` is compared with **PLINK 2** (v2.0.0-b.1.4) in two modes, with identical LD samples, QC and threshold:

- **PLINK 2:** standard `--indep-pairwise 200 25 0.4`. (PLINK 1.9 gives near-identical results.)
- **PLINK 2 preferred:** the same, plus `--indep-preferred` listing every SNP called in at least one nominated sample, the natural way to protect those samples in PLINK 2.
- **QC for all tools:** `--maf 0.01 --geno 0.05` on the LD samples (1,013,318 SNPs pass on 1240k, 498,104 on HO); `ldprio` uses `--window 200 --r2 0.4` and `adaptive` weighting.
- **LD samples:** the 292 modern diploids, every `.DG` sample with an `S_`, `A_` or `B_` IID prefix except the 8 discovery-panel genomes whose group label starts with `Ignore_` (the six archaic/ancient `.DG` genomes are also excluded; all other samples are pseudo-haploid):
  ```bash
  awk '$2 ~ /^[SAB]_.*\.DG$/ && $1 !~ /^Ignore/ {print $1"\t"$2}' SouthernArc_Public.fam > ld_samples.txt
  ```

The tables give the **share of each sample's called sites that survive pruning**. Re-pruning any `ldprio` output with PLINK 2 removes **0 SNPs**; re-pruning PLINK 2's own output with the same settings removes 0.4–0.5% of it.

### A realistic study: West Asian ancient genomes (Lazaridis et al. 2016)

The West Asian ancient sample set of Lazaridis et al., *Nature* (2016), rebuilt from the dataset: 78 individuals in 12 groups (Natufian, Levant_N, Levant_BA, Iran_N, Iran_Mesolithic, Iran_ChL, Iran_LN, Armenia_ChL/EBA/MLBA, Anatolia_N, CHG) called at 12,883–1,149,097 sites, with LD from the 73 European, West Asian and Caucasian `.DG` genomes. Two scenarios: nominate the 27 low-coverage individuals (5,000 to <150,000 called sites), or all 78.

| Mean share of called sites kept (1240k) | PLINK 2 | PLINK 2 preferred | `ldprio` |
| --- | ---: | ---: | ---: |
| 27 low-coverage individuals nominated | 19.6% | 23.5% | **38.0%** |
| ↳ the 51 individuals not nominated | 19.2% | 20.5% | **23.8%** |
| All 78 nominated | 19.4% | 19.2% | **29.0%** |
| ↳ Natufians (6) | 19.8% | 19.7% | **53.3%** |
| ↳ Levant_N (12) | 19.8% | 19.7% | **32.4%** |
| ↳ Anatolia_N (25, mostly high coverage) | 19.2% | 19.0% | **24.5%** |

The 27 low-coverage samples are called at 72% of the panel between them, so the preferred list protects most SNPs and decides few conflicts; with all 78 nominated it covers the whole panel and PLINK 2 preferred is no better than standard pruning. No individual, nominated or not, kept fewer sites with `ldprio` than with either PLINK 2 mode, and every group gained. On HO sites: 25.0% / 28.8% / **41.5%** (27 nominated) and 24.9% / 24.8% / **33.2%** (all 78).

Preferring only the SNPs of the sparsest 25%, 50% or 75% of nominated samples is a stronger PLINK 2 baseline, but it helps the chosen tier at the expense of the rest: the best such list kept 30.1% (27 nominated) and 22.6% (all 78), and `ldprio` still kept 1.22× and 1.17× more sites in total.

### Downsampled genomes

To control coverage, 20 high-coverage ancient genomes from the same dataset (903,606–1,149,739 called sites; 10 West Asian, 10 European) were downsampled to exactly 5,000, 15,000, 30,000, 60,000 or 120,000 called sites (three random replicates per level). First, the 20 copies of one level were nominated together (60 copies per row):

| Called sites (1240k) | PLINK 2 | PLINK 2 preferred | `ldprio` | `ldprio` vs preferred | HO: PLINK 2 / preferred / `ldprio` | HO: `ldprio` vs preferred |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 | 28.9% | 70.7% | **72.2%** | 1.02× | 36.1% / 72.6% / **73.5%** | 1.01× |
| 15,000 | 28.8% | 54.7% | **59.9%** | 1.09× | 36.2% / 60.2% / **63.7%** | 1.06× |
| 30,000 | 28.8% | 44.3% | **52.5%** | 1.19× | 36.1% / 51.1% / **57.3%** | 1.12× |
| 60,000 | 28.8% | 35.8% | **46.5%** | 1.30× | 36.1% / 43.0% / **51.9%** | 1.21× |
| 120,000 | 28.8% | 30.7% | **42.1%** | 1.37× | 36.1% / 38.0% / **47.8%** | 1.26× |

For a few samples of similar, very low coverage, PLINK 2 preferred nearly matches `ldprio`. As coverage rises the copies cover more of the panel and compete for the same blocks, and `ldprio`'s lead grows. Replicates agreed to within 0.03×.

Then all 100 copies of a replicate (all five levels) were nominated together, as in a study whose samples vary in coverage:

| Called sites (1240k) | PLINK 2 | PLINK 2 preferred | `ldprio` |
| ---: | ---: | ---: | ---: |
| 5,000 | 28.9% | 29.1% | **72.2%** |
| 15,000 | 28.8% | 29.1% | **49.0%** |
| 30,000 | 28.8% | 29.1% | **38.2%** |
| 60,000 | 28.8% | 29.1% | **33.9%** |
| 120,000 | 28.8% | 29.1% | **32.6%** |

The preferred list now covers almost the whole panel, so PLINK 2 preferred matches standard pruning, while `ldprio` still gives the sparsest copies 72%. In total `ldprio` kept 1.22× more sites than PLINK 2 preferred (1.15× on HO) and 1.14× more than the best coverage-tier list.

<details>
<summary>The 20 downsampled genomes</summary>

| Region | Individual | Group ID | Called sites |
| --- | --- | --- | ---: |
| West Asia | `KK1.SG` | `GEO_Kotias` | 1,149,097 |
| West Asia | `I0707` | `TUR_Marmara_Barcın_N` | 989,345 |
| West Asia | `Bar8.SG` | `TUR_Marmara_Barcın_Hofmanova_N` | 1,140,766 |
| West Asia | `I1169` | `ISR_ChL` | 1,001,797 |
| West Asia | `I3913_all` | `IRN_DinkhaTepe_BIA_A` | 975,252 |
| West Asia | `I3987` | `JOR_LBA` | 912,297 |
| West Asia | `I4269_all` | `IRN_Hasanlu_IA` | 977,574 |
| West Asia | `SFI-34.SG` | `LBN_IA` | 953,937 |
| West Asia | `SI-53.SG` | `LBN_Mdv` | 1,119,284 |
| West Asia | `I1630` | `ARM_Agarak_Mdv` | 950,124 |
| Europe | `Chan.SG` | `ESP_HG` | 1,035,761 |
| Europe | `N28.SG` | `POL_BKG` | 966,262 |
| Europe | `LugarCanto42.SG` | `PRT_MN` | 1,088,912 |
| Europe | `GB.SG` | `ROU_GuraBaciului_ChL` | 1,116,437 |
| Europe | `bally.SG` | `IRL_MN` | 1,149,739 |
| Europe | `SEC002` | `ITA_Sardinia_LateC` | 903,766 |
| Europe | `I2450` | `GBR_England_Bell_Beaker` | 903,606 |
| Europe | `scy009.SG` | `UKR_Scythian` | 1,017,322 |
| Europe | `DAV-A-8_38.SG` | `ISL_Pre_Christian` | 979,762 |
| Europe | `vik_84001.SG` | `SWE_Viking.SG` | 1,114,641 |

</details>

### Natufians

The 6 Epipaleolithic Natufians (`ISR_Natufian_EpiP`) nominated on their own, with the 292 worldwide LD samples. `ldprio` pruned the 1.7 GB dataset in **under 6 seconds** (Apple M2 Pro, 8 threads) to 365,544 SNPs, vs. 330,350 (PLINK 2) and 333,985 (PLINK 2 preferred).

| Natufian sample | Called sites (1240k) | PLINK 2 | PLINK 2 preferred | `ldprio` | HO: PLINK 2 / preferred / `ldprio` |
| --- | ---: | ---: | ---: | ---: | ---: |
| `I1687_d` | 12,883 | 30.0% | 60.2% | **84.8%** | 36.0% / 64.6% / **82.4%** |
| `I1685_d` | 15,262 | 30.3% | 60.2% | **79.2%** | 36.9% / 63.9% / **78.0%** |
| `I0861_d` | 16,613 | 30.2% | 60.2% | **75.3%** | 36.7% / 64.2% / **75.6%** |
| `I1069_published` | 26,699 | 29.1% | 60.3% | **69.2%** | 36.2% / 64.3% / **70.8%** |
| `I1690_published` | 29,423 | 29.5% | 60.2% | **64.6%** | 36.3% / 63.7% / **67.1%** |
| `I1072_d` | 122,713 | 30.0% | **60.1%** | 55.2% | 36.5% / **63.9%** / 59.6% |
| **Mean** | | 29.9% | 60.2% | **71.4%** | 36.4% / 64.1% / **72.3%** |

`ldprio` favours the sparser Natufians, so the best-covered one (`I1072_d`) keeps slightly fewer sites than with PLINK 2 preferred (0.92×) while the sparsest keeps 1.41× more. With a regional LD reference (73 European, West Asian and Caucasian genomes) the Natufians kept 58.9% with `ldprio`, 46.8% with PLINK 2 preferred and 19.8% with PLINK 2.

## Choosing priority samples

Nominated samples compete for the same LD blocks, and with the default `--weighting adaptive` the sample with fewer calls tends to win a contested block. Each sample you add therefore reduces the gain of the others, and adding samples **sparser** than the ones you care about costs the most.

To measure this, we reran the [Natufian benchmark](#natufians) with the same settings, keeping its six Natufians (12k–123k calls) nominated throughout. We then also nominated more low-coverage ancient samples from the same dataset (1,334 samples called at 5,000–150,000 sites), adding them either in random order or sparsest first; PLINK 2 preferred was given the SNPs called in all nominated samples. The table shows the Natufians' mean share of called sites kept (standard PLINK 2: 29.9% throughout).

| Extra samples nominated | Random extras: PLINK 2 preferred | Random extras: `ldprio` | Sparsest extras: PLINK 2 preferred | Sparsest extras: `ldprio` |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 60.2% | **71.4%** | 60.2% | **71.4%** |
| 10 | 40.7% | **64.3%** | 57.3% | **61.6%** |
| 25 | 34.6% | **58.5%** | 53.5% | 53.7% |
| 50 | 31.8% | **52.8%** | **48.3%** | 46.8% |
| 100 | 30.5% | **48.1%** | 41.4% | 41.9% |
| 250 | 29.9% | **44.0%** | 32.6% | **41.3%** |
| all 1,334 | 29.8% | **43.0%** | 29.8% | **43.0%** |

- **Nominate the samples your analysis is about**, not every low-coverage sample in the panel.
- **Adding sparser samples costs the most.** With 25–100 extras sparser than the Natufians, `ldprio` hands them the contested blocks: the Natufians keep about what PLINK 2 preferred gives them, while the added samples keep 1.29–1.32× more.
- **Large nominations are still safe.** PLINK 2's preferred list stops discriminating once it covers the panel (from ~250 extras it equals standard pruning), while `ldprio` keeps resolving blocks per sample: with all 1,340 samples nominated they kept 1.36× more of their sites than with PLINK 2, and no sample, nominated or not, fell below PLINK 2 in any run (200 held-out samples that were never nominated gained 1.18–1.32× on average).

*Random order shown for one order; Natufian gains over PLINK 2 varied by at most ±0.07× across 5 random orders.*

## Performance

Runtime and peak memory on the full Natufian benchmark dataset (1,150,639 autosomal SNPs × 5,940 individuals) on an Apple M2 Pro laptop (16 GB RAM), with the [Natufian benchmark](#natufians) settings:

- **Priority samples:** the 6 Natufians (`ISR_Natufian_EpiP`: I0861_d, I1069_published, I1072_d, I1685_d, I1687_d, I1690_published).
- **LD samples:** the 292 modern `.DG` diploids (IIDs starting `S_`, `A_` or `B_`, excluding `Ignore_` groups).
- **Settings:** `--maf 0.01 --geno 0.05`, default window (200 variants, r² 0.4), `adaptive` weighting.

| Threads | Time | Peak memory |
| ---: | ---: | ---: |
| 1 (`-t 1`) | 12.8 s | 687 MB |
| 8 (`-t 8`) | 5.7 s | 686 MB |

Times are the median of 5 runs (ranges 12.7–12.9 s and 5.6–5.9 s). Both thread counts give identical output.

## Tests

```bash
cargo test --release
```

## License

MIT — see [LICENSE](LICENSE).
