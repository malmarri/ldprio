# Paper Benchmarks & Reproducibility

This directory contains the sample lists, scripts, downsampling utility, summary data, and R plotting scripts required to reproduce all benchmarks, Supplementary Tables S1–S9, Supplementary Figures S1–S5, and Figures 1–3 in the `ldprio` manuscript.

## Datasets

No genotype data are redistributed here. All datasets are publicly available on Harvard Dataverse:

1. **Southern Arc dataset** (Lazaridis et al., 2022; 1,150,639 autosomal 1240k SNPs × 5,940 individuals): https://doi.org/10.7910/DVN/3AR0CD
2. **Allen Ancient DNA Resource (AADR v54.1, Human Origins panel)** (Mallick et al., 2024; incorporating the HGDP modern diploid genomes of Bergström et al., 2020): https://doi.org/10.7910/DVN/FFIDCW
3. **Allen Ancient DNA Resource (AADR v66.2M, 2.14M-SNP panel)** (Mallick et al., 2024; for downstream `smartpca` projection benchmarks): https://reich.hms.harvard.edu/allen-ancient-dna-resource-aadr-downloadable-genotypes-present-day-and-ancient-dna-data

## Prerequisites

- `ldprio` v2.6.1 or later (`cargo build --release` from the repository root). The archived runtime and memory figures were measured with v2.5.1; pruning output is identical.
- `thin` downsampling utility (`cargo build --release` inside `paper_benchmarks/thin_tool/`)
- `plink2` v2.0.0-b.1.4+
- `admixture` v1.3.0 (for downstream ADMIXTURE projection benchmarks)
- `smartpca` v18725+ (`DReichLab/EIG` with `newshrink: YES` support, for downstream PCA projection benchmarks)
- Python 3.9+ (`numpy`, `Pillow`) and R (`ggplot2`, `ggrepel`, `png`, `scales`, `grid`)

## Setup

```bash
# 1. Build ldprio and the downsampling helper
cargo build --release
(cd paper_benchmarks/thin_tool && cargo build --release)
(cd paper_benchmarks/optimality && cargo build --release)

# 2. Configure local dataset and binary paths
cp paper_benchmarks/config.env.example paper_benchmarks/config.env
# Edit paper_benchmarks/config.env with paths to SouthernArc_Public and v54.1.p1_HO_public
```

## Running the Benchmarks

```bash
source paper_benchmarks/config.env

# (i) Southern Arc <5% low-coverage cohort (n = 91) + r² = 0.45 panel-size control (Fig. 1A, Tables S2 & S3)
bash paper_benchmarks/scripts/01_southern_arc_lt5pct.sh

# (ii) Controlled coverage downsampling: 20 ancient genomes x 5 tiers x 3 reps, uniform & mixed (Fig. 1B, Tables S4 & S5)
bash paper_benchmarks/scripts/02_controlled_downsampling.sh

# (iii) Six Epipaleolithic Natufians, physical-window checks, LD-independence verification (Fig. 1C, Table S6)
bash paper_benchmarks/scripts/03_natufian_benchmark.sh

# Clique-cover upper bound per Natufian (the ≥99.81% optimality check)
bash paper_benchmarks/scripts/05_optimality_bounds.sh

# (iv) Priority-sample scaling sweep (6 Natufians + up to 1,334 extra low-coverage genomes; Fig. 1D)
bash paper_benchmarks/scripts/04_priority_sweep.sh

# (v) Downstream self-referenced unsupervised ADMIXTURE projection (-P) validation (5k/10k/20k/40k): Global K = 9, Regional W/SC Eurasia K = 4, Sub-regional East Asia K = 3 (Fig. 2A-C, Table S7)
python3 paper_benchmarks/scripts/07_admixture_unsupervised_proj.py --mode k9
python3 paper_benchmarks/scripts/07_admixture_unsupervised_proj.py --mode k4
python3 paper_benchmarks/scripts/07_admixture_unsupervised_proj.py --mode eas

# (vi) Downstream single-run joint smartpca v18725 projection on AADR v66.2M (5k/10k/20k/40k; Global, Regional W/SC Eurasia, Sub-regional East Asia; Fig. 2D-F, Table S8)
# Each run also computes the unthinned joint pseudo-haploid floor and writes scatter_<mode>.tsv
# (concatenated into summary_data/figure3_pca_scatter_5k10k.tsv for Fig. 3A-C and Supp. Figs. S1-S2)
python3 paper_benchmarks/scripts/08_smartpca_validation.py --mode global
python3 paper_benchmarks/scripts/08_smartpca_validation.py --mode regional
python3 paper_benchmarks/scripts/08_smartpca_validation.py --mode eas
python3 paper_benchmarks/scripts/08_smartpca_validation.py --merge-scatter paper_benchmarks/summary_data/figure3_pca_scatter_5k10k.tsv

# Exact paired Wilcoxon + Holm-adjusted statistics across all downstream ADMIXTURE & smartpca tables
Rscript paper_benchmarks/scripts/09_downstream_stats.R

# Genome-wide PC1-PC4 SNP loadings: build the cohorts (10), then compare unpruned and pruned panels
# on 2.14M (11; Supplementary Figures S3-S4) and Human Origins (12; Supplementary Figure S5)
python3 paper_benchmarks/scripts/10_pca_loadings.py --panel all
python3 paper_benchmarks/scripts/11_loadings_by_arm.py --panel all
python3 paper_benchmarks/scripts/12_loadings_by_arm_ho.py --panel all

# Residual LD within 1 Mb, after scripts 01, 11 and 12 (Table S9)
python3 paper_benchmarks/scripts/13_residual_ld.py

# --ld-scan diagnostics and --exclude-bed comparison, after script 10 (summary_data/ld_scan_*.tsv)
DATA_DIR="$WORKDIR" LDPRIO="$LDPRIO_BIN" SMARTPCA="$SMARTPCA_BIN" bash paper_benchmarks/scripts/14_ld_scan_benchmark.sh

# Runtime and peak memory (6 Natufians and all 1,340 low-coverage samples, 1 & 8 threads)
bash paper_benchmarks/scripts/06_runtime_memory.sh
```

## Regenerating Figures Directly

Summary tables for all panels are included in `summary_data/`, so Figures 1–3 and Supplementary Figures S1–S2 can be regenerated directly without re-running the genotype pipelines:

```bash
cd paper_benchmarks/figures
Rscript figure1_4panel.R
Rscript figure2_accuracy.R
Rscript figure3_pca_and_loadings.R
Rscript figure3_pca_scatter.R
```

## Directory Layout

- `sample_lists/` — exact FID/IID lists and anchor/test assignments for every benchmark (including `sweep_heldout_200.tsv`, the 200 non-nominated low-coverage genomes archived from Benchmark iv)
- `thin_tool/` — standalone Rust pseudo-haploid downsampler used in benchmarks (ii) and (v–vi)
- `optimality/` — standalone Rust tool for the clique-cover upper bound (script 05)
- `scripts/` — parameterized bash/Python/R scripts for benchmarks (i)–(vi), downstream statistics (`09_downstream_stats.R`), and runtime/memory
- `summary_data/` — lightweight per-sample and per-tier summary CSV/TSV outputs from the paper
- `figures/` — R scripts reproducing Figure 1 (`figure1_4panel.R`), Figure 2 (`figure2_accuracy.R`), Figure 3 (`figure3_pca_and_loadings.R`, using the pre-rendered `panelD_eas_pc2_2m.png`), and Supplementary Figures S1–S2 (`figure3_pca_scatter.R`)
