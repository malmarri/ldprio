# ldprio

LD pruning that preserves the SNPs your low-coverage samples actually cover — standalone Rust binary, no PLINK or Python required.

Standard `plink --indep-pairwise` picks one surviving SNP per LD block without looking at per-sample missingness, discarding most of the few sites a low-coverage or ancient sample covers. `ldprio` estimates LD from high-quality diploids (`--ld-samples`) and biases which SNP survives each block toward sites covered by your `--priority-samples`, keeping the output strictly LD-independent.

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
- **`--window` / `--window-kb`** — LD window as a variant count (default `200`, PLINK-compatible) or as a physical distance in kb from `.bim` positions (e.g. `--window-kb 500`; needs a position-sorted `.bim`). A kb window means the same distance on any array and needs no cleanup passes; compare against `plink --indep-pairwise 500kb 1 0.4`.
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

## Benchmark: Southern Arc Natufians (1240k)

Evaluated on the full public 1240k dataset from Lazaridis, Alpaslan-Roodenberg et al., *Science* (2022) ([Harvard Dataverse: `doi:10.7910/DVN/3AR0CD`](https://dataverse.harvard.edu/dataset.xhtml?persistentId=doi:10.7910/DVN/3AR0CD)) — **1,150,639 autosomal SNPs × 5,940 individuals** — with the 6 Epipaleolithic Natufian (`ISR_Natufian_EpiP`) samples as `--priority-samples`.

- **LD samples:** the 292 modern diploids — every `.DG` sample with an `S_`, `A_` or `B_` IID prefix, except the 8 discovery-panel genomes whose group label starts with `Ignore_`. The six archaic/ancient `.DG` genomes (Altai, Vindija, Denisova, Ust'-Ishim, Loschbour, Stuttgart) are also excluded; all other samples in the dataset are pseudo-haploid.
  ```bash
  awk '$2 ~ /^[SAB]_.*\.DG$/ && $1 !~ /^Ignore/ {print $1"\t"$2}' SouthernArc_Public.fam > ld_samples.txt
  ```
- **Same QC for both tools:** `--maf 0.01 --geno 0.05` on the LD samples (1,013,318 SNPs pass, identically in `ldprio` and PLINK), then `--window 200 --r2 0.4` (PLINK: `--indep-pairwise 200 25 0.4`).

`ldprio` pruned the 1.7 GB dataset in **under 6 seconds** (Apple M2 Pro, 8 threads) to 365,544 SNPs vs. 338,804 for PLINK. Re-running `plink --indep-pairwise 200 25 0.4` on the `ldprio` output prunes **0 SNPs**.

| Natufian sample | Input calls | Standard PLINK | `ldprio` (`adaptive`) | Raw gain | Share-of-panel gain* |
| --- | ---: | ---: | ---: | ---: | ---: |
| `I1687_d` | 12,883 | 3,936 (30.6%) | **10,929 (84.8%)** | **+178%** | **2.57×** |
| `I1685_d` | 15,262 | 4,746 (31.1%) | **12,083 (79.2%)** | **+155%** | **2.36×** |
| `I0861_d` | 16,613 | 5,142 (30.9%) | **12,512 (75.3%)** | **+143%** | **2.26×** |
| `I1069_published` | 26,699 | 7,966 (29.8%) | **18,482 (69.2%)** | **+132%** | **2.15×** |
| `I1690_published` | 29,423 | 8,892 (30.2%) | **18,995 (64.6%)** | **+114%** | **1.98×** |
| `I1072_d` | 122,713 | 37,751 (30.8%) | **67,707 (55.2%)** | **+79%** | **1.66×** |
| **Mean share** | | **30.6%** | **71.4%** | | |

*\*Adjusted for the 1.08× difference in overall pruned panel size (`365,544` vs. `338,804` SNPs).*

### Same benchmark on Human Origins sites

To test a sparser array, the benchmark was rerun on the 593,124 autosomal Human Origins (v54.1) sites, extracted from the same dataset (`plink --extract`). Individuals, genotype calls, sample lists and settings are unchanged; 498,104 SNPs pass QC in both tools. `ldprio` pruned to 227,126 SNPs vs. 217,586 for PLINK, and re-running `plink --indep-pairwise 200 25 0.4` on the `ldprio` output prunes **0 SNPs**.

| Natufian sample | Input calls | Standard PLINK | `ldprio` (`adaptive`) | Raw gain | Share-of-panel gain* |
| --- | ---: | ---: | ---: | ---: | ---: |
| `I1687_d` | 6,879 | 2,542 (37.0%) | **5,671 (82.4%)** | **+123%** | **2.14×** |
| `I1685_d` | 8,095 | 3,027 (37.4%) | **6,317 (78.0%)** | **+109%** | **2.00×** |
| `I0861_d` | 9,577 | 3,605 (37.6%) | **7,240 (75.6%)** | **+101%** | **1.92×** |
| `I1069_published` | 14,481 | 5,323 (36.8%) | **10,257 (70.8%)** | **+93%** | **1.85×** |
| `I1690_published` | 15,615 | 5,734 (36.7%) | **10,478 (67.1%)** | **+83%** | **1.75×** |
| `I1072_d` | 65,350 | 24,234 (37.1%) | **38,957 (59.6%)** | **+61%** | **1.54×** |
| **Mean share** | | **37.1%** | **72.3%** | | |

*\*Adjusted for the 1.04× difference in overall pruned panel size (`227,126` vs. `217,586` SNPs).*

Gains are smaller than on 1240k because PLINK already keeps more of each sample's sites on the sparser panel (37.1% vs. 30.6%), while `ldprio` keeps a similar share (72.3% vs. 71.4%).

### Downsampled genomes

To measure the effect of coverage on its own, 20 high-coverage ancient genomes from the same dataset (903,606–1,149,739 called sites; 10 West Asian, 10 European) were downsampled to exactly 5,000, 15,000, 30,000, 60,000 or 120,000 called sites, keeping a random subset of each genome's calls (three random replicates per level). For each level and replicate, the 20 copies were nominated together; all other settings were as above. Gain = sites a copy keeps with `ldprio` / sites it keeps with PLINK, averaged over the 60 copies per level (range in brackets).

| Called sites (1240k) | PLINK | `ldprio` | Gain | Called sites on HO sites | HO: PLINK → `ldprio` | HO gain |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 | 29.6% | 72.2% | **2.45×** (2.33–2.63) | 2,650 (2,518–2,798) | 36.7% → 73.5% | **2.00×** (1.76–2.25) |
| 15,000 | 29.5% | 59.9% | **2.03×** (1.97–2.10) | 7,959 (7,677–8,495) | 36.8% → 63.7% | **1.73×** (1.51–1.87) |
| 30,000 | 29.6% | 52.5% | **1.78×** (1.73–1.83) | 15,906 (15,313–16,858) | 36.8% → 57.3% | **1.56×** (1.39–1.69) |
| 60,000 | 29.6% | 46.5% | **1.57×** (1.55–1.60) | 31,802 (30,827–33,525) | 36.8% → 51.9% | **1.41×** (1.27–1.51) |
| 120,000 | 29.5% | 42.1% | **1.43×** (1.40–1.45) | 63,620 (61,557–67,181) | 36.7% → 47.8% | **1.30×** (1.22–1.35) |

PLINK keeps the same share of a sample's sites whatever its coverage; `ldprio`'s advantage grows as coverage falls. No copy fell below PLINK, and the three replicates agreed to within 0.03×.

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

## Choosing priority samples

Nominated samples compete for the same LD blocks, and with the default `--weighting adaptive` the sample with fewer calls tends to win a contested block. Each sample you add therefore reduces the gain of the others, and adding samples **sparser** than the ones you care about costs the most.

To measure this, we reran the [Natufian benchmark](#benchmark-southern-arc-natufians-1240k) above with the same settings, keeping its six Natufians (12k–123k calls) nominated throughout. We then also nominated more low-coverage ancient samples from the same dataset (1,334 samples called at 5,000–150,000 sites), adding them either in random order or sparsest first. The table shows the Natufians' gain: the number of their SNPs kept by `ldprio` relative to PLINK, averaged over the six.

| Extra samples nominated | Natufian gain (random extras) | Natufian gain (sparsest extras) |
| ---: | ---: | ---: |
| 0 | 2.33× | 2.33× |
| 10 | 2.11× | 2.02× |
| 25 | 1.92× | 1.76× |
| 50 | 1.74× | 1.53× |
| 100 | 1.58× | 1.37× |
| all 1,334 | 1.41× | 1.41× |

- **Nominate the samples your analysis is about**, not every low-coverage sample in the panel.
- **Adding sparser samples costs the most.** If your focal samples are not the sparsest, every much sparser sample you add takes contested blocks from them.
- **Large nominations are still safe.** With all 1,340 samples nominated, they kept 1.33× more of their SNPs than with PLINK on average, and no sample, nominated or not, fell below PLINK in any run (200 held-out samples that were never nominated gained 1.15–1.29× on average).

*Random-order results varied by at most ±0.05× across 5 replicate orders.*

## Performance

Runtime and peak memory on the full Natufian benchmark dataset (1,150,639 autosomal SNPs × 5,940 individuals) on an Apple M2 Pro laptop (16 GB RAM), with the [benchmark](#benchmark-southern-arc-natufians-1240k) settings:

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
