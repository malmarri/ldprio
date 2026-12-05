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
- **Optimality:** against a clique-cover mathematical upper bound on each Natufian's LD subgraph, `ldprio` retains **≥99.81%** of the NP-hard optimum when run per sample (`11,010 / ≤11,012` SNPs for `I1687_d`).

---

## 4. Downstream ADMIXTURE projection (`-P`) validation

Modern diploid (`.DG`) HGDP genomes on the Human Origins autosomal panel (`593,124` SNPs; AADR v54.1), downsampled prior to QC and pseudo-haploidized across four rotated mixed-coverage replicates (`5k`, `15k`, `30k`, `60k`). Deviation is total variation distance (`TVD %`) against full-coverage diploid projection onto fixed anchor allele frequencies; `p`-values are two-sided paired Wilcoxon signed-rank tests (`ldprio` vs standard PLINK / PLINK preferred).

### Global (`K = 7`; 128 anchors, 24 admixed test genomes; unthinned pseudo-haploid floor `1.02%`)

| Tier | PLINK SNPs | Preferred SNPs | `ldprio` SNPs | PLINK TVD | Preferred TVD | **`ldprio` TVD** | Wilcoxon `p` (vs PLINK / Pref) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 (`n = 24`) | 1,698 | 2,018 (+18.8%) | **3,824 (+125.2%)** | 13.52% | 11.04% | **9.62%** | **0.0082** / 0.194 |
| 15,000 (`n = 24`) | 5,067 | 6,029 (+19.0%) | **8,933 (+76.3%)** | 7.68% | 7.17% | **5.61%** | **0.0026** / **0.011** |
| 30,000 (`n = 24`) | 10,139 | 12,060 (+18.9%) | **13,976 (+37.8%)** | 5.84% | 5.44% | **5.17%** | 0.175 / 0.539 |
| 60,000 (`n = 24`) | 20,341 | 24,146 (+18.7%) | 23,773 (+16.9%) | 4.76% | 4.33% | **4.34%** | 0.089 / 0.324 |
| **≤15,000 (`n = 48`)** | 3,382 | 4,024 (+19.0%) | **6,378 (+88.6%)** | 10.60% | 9.11% | **7.62%** | **9.1e-5** / **0.0090** |
| **All tiers (`n = 96`)** | 9,311 | 11,063 (+18.8%) | **12,626 (+35.6%)** | 7.95% | 7.00% | **6.19%** | **7.5e-6** / **0.0074** |

### Regional West Eurasian (`K = 4`; 90 anchors, `F_ST = 0.020–0.043`, 20 admixed test genomes; floor `1.14%`)

| Tier | PLINK SNPs | Preferred SNPs | `ldprio` SNPs | PLINK TVD | Preferred TVD | **`ldprio` TVD** | Wilcoxon `p` (vs PLINK / Pref) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 5,000 (`n = 20`) | 1,308 | 1,662 (+27.0%) | **3,396 (+159.6%)** | 16.83% | 14.38% | **11.16%** | **1.3e-4** / **0.019** |
| 15,000 (`n = 20`) | 3,898 | 4,961 (+27.3%) | **7,797 (+100.0%)** | 8.73% | 8.13% | **6.17%** | **0.015** / 0.053 |
| 30,000 (`n = 20`) | 7,818 | 9,962 (+27.4%) | **11,733 (+50.1%)** | 7.56% | 6.63% | **5.91%** | **0.0010** / 0.216 |
| 60,000 (`n = 20`) | 15,626 | 19,898 (+27.3%) | 19,273 (+23.3%) | 4.99% | 3.95% | 4.61% | 0.571 / 0.097 |
| **≤15,000 (`n = 40`)** | 2,603 | 3,311 (+27.2%) | **5,597 (+115.0%)** | 12.78% | 11.25% | **8.67%** | **2.7e-5** / **0.0028** |
| **All tiers (`n = 80`)** | 7,163 | 9,121 (+27.3%) | **10,550 (+47.3%)** | 9.53% | 8.27% | **6.96%** | **6.0e-7** / **0.013** |

---

## 5. Runtime and peak memory

Full Southern Arc dataset (`1,150,639` autosomal SNPs × `5,940` individuals, `292` LD-reference samples, `--maf 0.01 --geno 0.05`, Apple M2 Pro, median of 5 runs after warm-up; 1-thread and 8-thread outputs bit-for-bit identical):

| Tool & scenario | 1 thread | 8 threads | Peak RAM |
| --- | ---: | ---: | ---: |
| `ldprio` v2.5.1 (6 Natufian priority samples) | 18.1 s | **7.2 s** | 449–453 MB |
| `ldprio` v2.5.1 (all 1,340 low-coverage priority samples) | 25.5 s | **14.3 s** | 935–940 MB |
| PLINK 2 v2.0.0-b.1.4 (plain or `--indep-preferred`) | — | 1.6 s | 258–259 MB |
