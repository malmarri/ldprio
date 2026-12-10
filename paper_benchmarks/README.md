# Paper Benchmarks & Reproducibility

This directory contains the sample lists, scripts, downsampling utility, summary data, and R plotting scripts required to reproduce all benchmarks, Supplementary Tables S1–S9, and Figures 1–2 in the `ldprio` manuscript.

## Datasets

No genotype data are redistributed here. All datasets are publicly available on Harvard Dataverse:

1. **Southern Arc dataset** (Lazaridis et al., 2022; 1,150,639 autosomal 1240k SNPs × 5,940 individuals): https://doi.org/10.7910/DVN/3AR0CD
2. **Allen Ancient DNA Resource (AADR v54.1, Human Origins panel)** (Mallick et al., 2024; incorporating the HGDP modern diploid genomes of Bergström et al., 2020): https://doi.org/10.7910/DVN/FFIDCW

## Prerequisites

- `ldprio` v2.5.1 (`cargo build --release` from the repository root)
- `thin` downsampling utility (`cargo build --release` inside `paper_benchmarks/thin_tool/`)
- `plink2` v2.0.0-b.1.4+
- `admixture` v1.3.0 (for downstream ADMIXTURE projection benchmarks)
- Python 3.9+ and R (`ggplot2`, `scales`, `grid`)

## Setup

```bash
# 1. Build ldprio and the downsampling helper
cargo build --release
(cd paper_benchmarks/thin_tool && cargo build --release)

# 2. Configure local dataset and binary paths
cp paper_benchmarks/config.env.example paper_benchmarks/config.env
# Edit paper_benchmarks/config.env with paths to SouthernArc_Public and v54.1.p1_HO_public
```

## Running the Benchmarks

```bash
source paper_benchmarks/config.env

# (i) Southern Arc <5% low-coverage cohort (n = 91) + r² = 0.45 panel-size control (Fig. 1A, Tables S3 & S6)
bash paper_benchmarks/scripts/01_southern_arc_lt5pct.sh

# (ii) Controlled coverage downsampling: 20 ancient genomes x 5 tiers x 3 reps, uniform & mixed (Fig. 1B, Tables S2 & S4)
bash paper_benchmarks/scripts/02_controlled_downsampling.sh

# (iii) Six Epipaleolithic Natufians, physical-window checks, LD-independence verification (Fig. 1C, Table S5)
bash paper_benchmarks/scripts/03_natufian_benchmark.sh

# (iv) Priority-sample scaling sweep (6 Natufians + up to 1,334 extra low-coverage genomes; Fig. 1D)
bash paper_benchmarks/scripts/04_priority_sweep.sh

# (v) Downstream unsupervised ADMIXTURE projection (-P) validation: Global K = 9 (Fig. 2A-B, Table S7) & Regional K = 4 (Fig. 2C-D, Table S8)
python3 paper_benchmarks/scripts/07_admixture_unsupervised_proj.py --mode k9
python3 paper_benchmarks/scripts/07_admixture_unsupervised_proj.py --mode k4

# (v, sensitivity check) Supervised ADMIXTURE (--supervised + -P): Global K = 7 & Regional K = 4 (Table S9)
python3 paper_benchmarks/scripts/05_admixture_validation.py --mode k7
python3 paper_benchmarks/scripts/05_admixture_validation.py --mode k4

# Runtime and peak memory (6 Natufians and all 1,340 low-coverage samples, 1 & 8 threads)
bash paper_benchmarks/scripts/06_runtime_memory.sh
```

## Regenerating Figures 1 and 2 Directly

Summary tables for all panels are included in `summary_data/`, so Figures 1 and 2 can be regenerated directly without re-running the genotype pipelines:

```bash
cd paper_benchmarks/figures
Rscript figure1_4panel.R
Rscript figure2_admixture.R
```

## Directory Layout

- `sample_lists/` — exact FID/IID lists and anchor/test assignments for every benchmark
- `thin_tool/` — standalone Rust pseudo-haploid downsampler used in benchmarks (ii) and (v)
- `scripts/` — parameterized bash/Python scripts for benchmarks (i)–(v) and runtime/memory
- `summary_data/` — lightweight per-sample and per-tier summary CSV/TSV outputs from the paper
- `figures/` — R scripts reproducing Figure 1 (`figure1_4panel.R`) and Figure 2 (`figure2_admixture.R`)
