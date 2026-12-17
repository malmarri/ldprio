# Benchmarks

All benchmarks compare **`ldprio` v2.5.1** (default `adaptive` weighting, 200-variant window, `r² = 0.4`) against **PLINK 2** (`v2.0.0-b.1.4`, `--indep-pairwise 200 25 0.4`, both standard and with `--indep-preferred`), using the same LD reference and QC (`--maf 0.01 --geno 0.05` on the LD reference).

All scripts, sample lists, summary tables, and R plotting scripts to reproduce these benchmarks are in [`paper_benchmarks/`](../paper_benchmarks/README.md).

---

## 1. Southern Arc low-coverage cohort (`n = 91`, `<5%` coverage)

91 newly published Southern Arc ancient genomes (Lazaridis et al., 2022) with `<5%` autosomal 1240k coverage and `≥5,000` called sites (`5,004–56,693`), pruned with a regional LD reference of 73 Western Eurasian modern diploid (`.DG`) genomes (`903,620` QC-passing SNPs).

| Coverage bin | `n` | Called sites (1240k) | PLINK 2 | PLINK 2 preferred | Best tier (25%) | **`ldprio`** |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000–10,000 | 19 | 5,004–9,279 | 19.9% | 23.2% | 51.5% | **57.8%** |
| 10,000–20,000 | 23 | 10,006–19,411 | 19.5% | 22.9% | 26.7% | **37.2%** |
| 20,000–30,000 | 15 | 21,100–29,847 | 19.8% | 23.2% | 21.7% | **30.5%** |
| 30,000–45,000 | 24 | 30,085–41,594 | 19.7% | 23.1% | 21.7% | **28.5%** |
| 45,000–57,532 | 10 | 48,173–56,693 | 19.5% | 23.0% | 21.3% | **26.7%** |
| **All (`<5%`)** | **91** | **5,004–56,693** | **19.7%** | **23.1%** | **29.2%** | **36.9%** |

- **91/91** genomes kept more sites with `ldprio` than with standard PLINK 2 (`1.88×` mean, `7,707` vs `4,851` SNPs) or PLINK 2 preferred (`1.60×` mean, `5,695` SNPs).
- Sparsest genome (`5,004` called sites): **67.9%** (`3.46×` over standard PLINK 2 at `19.6%`, `2.86×` over PLINK 2 preferred at `23.7%`).
- **MAF neutrality:** median MAF `0.185` for both `ldprio` and PLINK 2 preferred (`MAF < 0.05`: `15.3%` vs `16.0%`).
- **Panel-size-matched control (`r² = 0.45`):** loosening PLINK 2 to `r² = 0.45` matches `ldprio`'s panel size (`245,933–247,333` vs `246,350` SNPs), yet PLINK 2 reaches at most **31.5%** mean (**55.0%** sparsest) vs **36.9%** (**67.9%**) with `ldprio` at stricter `r² = 0.40`.

---

## 2. Controlled coverage downsampling (`20` ancient genomes × `5` levels × `3` replicates)

20 ancient individuals (`>900,000` called 1240k sites) randomly downsampled to `5k–120k` sites; 292 worldwide modern `.DG` LD reference (`1,013,318` QC SNPs on 1240k, `498,104` on HO).

### Uniform coverage (one level nominated at a time, 1240k)

| Called sites | PLINK 2 | PLINK 2 preferred | **`ldprio`** | vs PLINK 2 | vs Preferred |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 | 28.9% | 70.7% | **72.2%** | 2.50× | 1.02× |
| 15,000 | 28.8% | 54.7% | **59.9%** | 2.08× | 1.09× |
| 30,000 | 28.8% | 44.3% | **52.5%** | 1.82× | 1.19× |
| 60,000 | 28.8% | 35.8% | **46.5%** | 1.62× | 1.30× |
| 120,000 | 28.8% | 30.7% | **42.1%** | 1.46× | 1.37× |

### Mixed coverage (all 100 downsampled individuals of a replicate nominated together, 1240k)

| Called sites | PLINK 2 | Pref: all | Pref: ≤60k | Pref: ≤30k | Pref: ≤15k | Pref: ≤5k | **`ldprio`** |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 | 28.9% | 29.1% | 31.4% | 37.9% | 50.3% | 70.7% | **72.2%** |
| 15,000 | 28.8% | 29.1% | 31.3% | 37.9% | 50.3% | 29.1% | **49.0%** |
| 30,000 | 28.8% | 29.1% | 31.4% | 37.9% | 29.4% | 29.2% | **38.2%** |
| 60,000 | 28.8% | 29.1% | 31.4% | 29.2% | 29.3% | 29.1% | **33.9%** |
| 120,000 | 28.8% | 29.1% | 29.0% | 29.3% | 29.3% | 29.1% | **32.6%** |
| **Mean SNPs/ind** | 13,247 | 13,382 | 13,866 | 14,321 | 14,330 | 13,808 | **16,385** |

---

## 3. Six Epipaleolithic Natufians, optimality & LD independence

| Panel | PLINK 2 | PLINK 2 preferred | **`ldprio`** |
| --- | ---: | ---: | ---: |
| 1240k (6 Natufians, 12.9k–122.7k sites) | 29.9% | 60.2% | **71.4%** *(sparsest: 84.8%)* |
| Human Origins (6.9k–65.4k sites) | 36.4% | 64.1% | **72.3%** *(sparsest: 82.4%)* |

- **Strict LD independence:** re-pruning any `ldprio` output with PLINK 2 removes **0 SNPs** (PLINK 2's own output loses `0.4–0.5%` on re-pruning).
- **Optimality:** against a clique-cover mathematical upper bound on each Natufian's LD subgraph, `ldprio` retains **≥99.81%** of the clique-cover upper bound when run per sample (`11,010 / ≤11,012` SNPs for `I1687_d`).

---

## 4. Downstream ADMIXTURE (`-P`) and `smartpca` v18725 projection validation

Modern diploid (`.DG`) HGDP genomes (AADR v54.1 Human Origins for Global and Regional ADMIXTURE) and 1000 Genomes Project East Asian `.DG` genomes (AADR v66.2M restricted to Human Origins sites for East Asia ADMIXTURE; full 1.88M autosomal AADR v66.2M panel for all three `smartpca` scales), downsampled prior to QC and pseudo-haploidised across four rotated mixed-coverage replicates (`5k`, `10k`, `20k`, `40k`). Reference allele frequencies were learned **unsupervised** on each arm's anchors alone and held fixed (`-P`) when projecting both downsampled and full-coverage diploid test genomes onto that arm's own `.P` matrix (self-referenced TVD %; anchor shift `0.10–0.39%`). For `smartpca`, anchors, full diploid truth, and downsampled test genomes were projected in a **single joint run** per arm and replicate (`altnormstyle: NO, lsqproject: YES, newshrink: YES, numoutlieriter: 0`; `0.000000 SD` anchor mismatch). Primary endpoint: per-genome cohort mean across all four tiers; secondary endpoint: sparse stratum (`≤10k`); `40k` differences summarised with paired 95% CIs (all span zero vs PLINK preferred). Per-tier `p`-values are two-sided paired Wilcoxon signed-rank tests shown as raw `[Holm-adjusted across 4 tiers]`.

### Unsupervised ADMIXTURE (Human Origins; Supplementary Tables S7–S8)

| Scale & Summary | PLINK SNPs | Preferred SNPs | `ldprio` SNPs | PLINK TVD | Preferred TVD | **`ldprio` TVD** | Wilcoxon `p` (vs PLINK / Pref) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Global `K = 9`: `≤10k` (`n = 32`) | 2,453 | 3,002 | **4,685** | 14.98% | 13.97% | **11.55%** | **2.5e-7** / **3.3e-4** |
| Global `K = 9`: **All tiers (`n = 32`)** | 6,142 | 7,503 | **8,525** | 11.54% | 10.79% | **9.41%** | **5.1e-8** / **7.7e-6** |
| Reg. W/SC Eurasia `K = 4`: `≤10k` (`n = 20`) | 1,955 | 2,804 | **4,423** | 12.73% | 10.29% | **8.97%** | **1.3e-4** / 0.097 |
| Reg. W/SC Eurasia `K = 4`: **All tiers (`n = 20`)** | 4,890 | 7,002 | **7,796** | 10.11% | 8.25% | **7.54%** | **3.6e-5** / 0.053 |
| Sub-reg. East Asia `K = 3`: `≤10k` (`n = 24`) | 1,687 | 2,292 | **3,915** | 15.61% | 11.52% | **8.90%** | **6.0e-7** / **0.0016** |
| Sub-reg. East Asia `K = 3`: **All tiers (`n = 24`)** | 4,229 | 5,740 | **6,632** | 11.21% | 8.98% | **7.60%** | **2.4e-7** / **0.0096** |

### Single-run joint `smartpca` v18725 (AADR v66.2M; Supplementary Table S9)

| Scale & Summary | PLINK SNPs | Preferred SNPs | `ldprio` SNPs | PLINK SD | Preferred SD | **`ldprio` SD** | Wilcoxon `p` (vs PLINK / Pref) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Global PC1–2: `≤10k` (`n = 32`) | 1,610 | 2,955 | **4,647** | 0.206 | 0.141 | **0.109** | **7.7e-6** / **0.0021** |
| Global PC1–2: **All tiers (`n = 32`)** | 4,017 | 7,374 | **7,967** | 0.153 | 0.103 | **0.085** | **7.9e-8** / **0.0032** |
| Reg. W/SC PC1–2: `≤10k` (`n = 20`) | 1,234 | 2,828 | **4,350** | 0.529 | 0.373 | **0.263** | **1.9e-5** / **0.0032** |
| Reg. W/SC PC1–2: **All tiers (`n = 20`)** | 3,071 | 7,055 | **7,486** | 0.405 | 0.269 | **0.218** | **5.7e-6** / **0.024** |
| Reg. W/SC PC1–3: **All tiers (`n = 20`)** | 3,071 | 7,055 | **7,486** | 0.677 | 0.415 | **0.366** | **9.5e-6** / 0.090 |
| Sub-reg. EAS PC1–2: `≤10k` (`n = 24`) | 903 | 2,103 | **3,572** | 1.358 | 0.995 | **0.660** | **1.8e-4** / **7.6e-5** |
| Sub-reg. EAS PC1–2: **All tiers (`n = 24`)** | 2,268 | 5,283 | **5,748** | 1.035 | 0.746 | **0.562** | **3.9e-6** / **4.3e-4** |

Full per-tier tables (including `5k`, `10k`, `20k`, `40k` raw and Holm-adjusted `p`-values and `40k` 95% CIs) can be printed directly via `Rscript paper_benchmarks/scripts/09_downstream_stats.R`.

---

## 5. Runtime and peak memory

Full Southern Arc dataset (`1,150,639` autosomal SNPs × `5,940` individuals, `292` LD-reference samples, `--maf 0.01 --geno 0.05`, Apple M2 Pro, median of 5 runs after warm-up; 1-thread and 8-thread outputs bit-for-bit identical):

| Tool & scenario | 1 thread | 8 threads | Peak RAM |
| --- | ---: | ---: | ---: |
| `ldprio` v2.5.1 (6 Natufian priority samples) | 18.1 s | **7.2 s** | 449–453 MB |
| `ldprio` v2.5.1 (all 1,340 low-coverage priority samples) | 25.5 s | **14.3 s** | 935–940 MB |
| PLINK 2 v2.0.0-b.1.4 (plain or `--indep-preferred`) | — | 1.6 s | 258–259 MB |
