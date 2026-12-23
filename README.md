# ldprio

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24945735.svg)](https://doi.org/10.5281/zenodo.24945735)

LD pruning that preserves the SNPs your low-coverage samples actually cover — standalone Rust binary, no PLINK or Python required.

Standard `plink --indep-pairwise` picks one surviving SNP per LD block without looking at per-sample missingness, discarding most of the few sites a low-coverage or ancient sample covers. `ldprio` estimates LD from high-quality samples (`--ld-samples`) and resolves each block by which `--priority-samples` are called there and how many sites each already has, favouring the sparsest, while keeping the output strictly LD-independent.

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
- **Sorted input required:** the `.bim` must be sorted by base-pair position within each chromosome; unsorted files are rejected. To sort, run `plink --bfile dataset --make-bed --out dataset_sorted` with PLINK 1.9 (PLINK 2 `--make-bed` does not sort).
- If positions are missing (`0`), the order cannot be checked: `--window` assumes the file is already in genomic order, `--exclude-bed` cannot match those SNPs, and `--window-kb`, `--ld-scan` and `--residual-ld` stop with an error.
- Sample lists: one sample per line (`IID` or `FID<TAB>IID`).
- Only autosomes (chromosomes 1–22) are pruned and written out; for other species set the autosome count with `--autosome-num N`, as in PLINK.

### Optional: check LD decay & exclude long-range LD regions

On dense panels (e.g. 1240k, 2.14M, or WGS), a fixed 200-SNP window shrinks in physical span, and long-range LD blocks (such as the MHC or inversions) can still affect fine-scale PCA. You can run a fast (~2–3 s) diagnostic scan on your LD reference first:

```bash
# 1. Scan your LD reference (no pruning)
./ldprio --bfile dataset --ld-samples ld_samples.txt --maf 0.01 --ld-scan --out scan

# 2. Review scan.ldscan.txt and scan.ldscan.regions.bed, then prune with the suggested settings
./ldprio --bfile dataset --priority-samples priority_samples.txt --ld-samples ld_samples.txt \
    --maf 0.01 --exclude-bed scan.ldscan.regions.bed --window-kb 750 --make-bed --out dataset_pruned
```

- `--ld-scan` checks your LD reference for structure or small sample size, suggests a physical `--window-kb`, and writes any strong long-range (>1 Mb) LD regions to `scan.ldscan.regions.bed`.
- Region labels are generic by default (`region_1`, `region_2`, …), so it works on any species (`--autosome-num N`); pass `--annotate-build hg19` or `hg38` to label known human loci (MHC, 8p23.1, 17q21.31, pericentromeric blocks).
- `--exclude-bed` also accepts any standard BED file.

## How it works

1. **Priority pool:** identifies SNPs covered by `--priority-samples`.
2. **LD-sample QC (optional):** filters autosomes by `--geno`, `--maf`, and `--excess-het` on `--ld-samples`.
3. **LD graph & greedy selection:** computes exact pairwise Pearson r² on `--ld-samples` (use ≥30 high-quality diploids; avoid pseudo-haploids) across the window (`--window` variants, or `--window-kb`), keeps priority-pool SNPs first according to `--weighting`, then fills the rest in genomic order.
4. **Cleanup:** with `--window` (variant count, PLINK-style), LD checks repeat in memory until zero residual pairs above `--r2` remain, and SNPs left without a kept LD partner are recovered. With `--window-kb` the first pass is already LD-independent and is simply verified.

### Key flags

- **`--weighting`** — `adaptive` *(default; favours the sparsest samples with LD-graph awareness)*, `inverse` *(static 1/calls; maximizes cohort mean share)*, or `fair` *(turn-taking; evens out total SNPs kept)*.
- **`--maf` / `--geno` / `--excess-het`** — optional QC on `--ld-samples` before pruning (`--excess-het auto` removes excess-heterozygosity artifacts while preserving Wahlund homozygote excess).
- **`--window` / `--window-kb`** — LD window in variants (default `200`, PLINK-compatible) or physical kb from a position-sorted `.bim` (e.g. `--window-kb 500`, single-pass).
- **`--transv`** — breaks ties in favour of transversions over ancient-DNA-damaged transitions (C↔T, G↔A).

## Choosing priority samples

- **Nominate the samples your analysis is about**, not every low-coverage sample in the panel. Nominated samples compete for the same LD blocks, and with `--weighting adaptive` the sparsest sample wins contested blocks.
- **Adding sparser samples costs the most** for other nominated samples, though large nominations remain safe (no sample falls below standard PLINK 2 pruning).
- See the [priority-sample sweep](docs/benchmarks.md#priority-sample-sweep-choosing-priority-samples) for full numbers.

## Benchmarks

Evaluated against PLINK 2 (`v2.0.0-b.1.4`, `--indep-pairwise 200 25 0.4` with and without `--indep-preferred`, `--maf 0.01 --geno 0.05` on the LD reference):

| Benchmark | PLINK 2 | PLINK 2 `--indep-preferred` | `ldprio` |
| --- | ---: | ---: | ---: |
| 91 Southern Arc `<5%` genomes (mean / sparsest) | 19.7% / 19.6% | 23.1% / 23.7% *(best tier: 29.2% / 52.1%)* | **36.9% / 67.9%** *(91/91 wins)* |
| Mixed-coverage downsampling, 5,000 sites (1240k) | 28.9% | 29.1% | **72.2%** *(2.50×)* |
| Six Natufians nominated alone (1240k / HO) | 29.9% / 36.4% | 60.2% / 64.1% | **71.4% / 72.3%** |
| ADMIXTURE HO all-tier mean TVD (Global / Reg. W/SC / EAS) | 11.54% / 10.11% / 11.21% | 10.79% / 8.25% / 8.98% | **9.41% / 7.54% / 7.60%** *(−18% to −32% vs PLINK)* |
| `smartpca` 2.14M all-tier PC1–2 drift (Global / Reg. / EAS) | 0.153 / 0.405 / 1.035 SD | 0.103 / 0.269 / 0.746 SD | **0.085 / 0.218 / 0.562 SD** *(−44% to −46% vs PLINK)* |

Re-pruning any `ldprio` output with PLINK 2 removes **0 SNPs**. On the full 1,150,639-SNP × 5,940-individual Southern Arc dataset (292 LD-reference samples, Apple M2 Pro, 8 threads), `ldprio v2.5.1` runs in **7.2 s** (`453 MB` RAM) for 6 priority samples and **14.3 s** (`940 MB` RAM) for all **1,340** low-coverage priority samples.

- 👉 **[Full benchmark results & tables](docs/benchmarks.md)**
- 👉 **[Reproducibility scripts, sample lists & figure code (`paper_benchmarks/`)](paper_benchmarks/README.md)**

## Options

| Option | Default | Description |
| --- | --- | --- |
| `--bfile` | required | Input PLINK 1 prefix (`.bed/.bim/.fam`), sorted by position within each chromosome |
| `--out` | required | Output prefix |
| `--priority-samples` | required* | Samples whose covered SNPs to favour (*optional under `--ld-scan`) |
| `--ld-samples` | required | High-quality diploid samples for LD & QC (≥30 recommended) |
| `--ld-scan` | off | Check LD reference quality, recommend `--window-kb`, and write strong >1 Mb LD regions to `<out>.ldscan.regions.bed` (no pruning) |
| `--scan-max-kb` | `5000` | Maximum search distance in kb (`3500–50000`) for `--ld-scan` |
| `--scan-anchors` | `20000` | Random anchor SNPs sampled for the `--ld-scan` decay curve |
| `--annotate-build` | off | Optional human build (`hg19` or `hg38`) to label known regions in `--ld-scan` |
| `--exclude-bed` | off | Exclude variants inside 0-based BED regions before QC and LD pruning |
| `--residual-ld` | off | After pruning, report remaining pairs with r² ≥ threshold within 1 Mb |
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

## Tests

```bash
cargo test --release
```

## Citation

If you use `ldprio`, please cite the [preprint](https://www.biorxiv.org/content/10.64898/2026.12.20.775559v1):

> Almarri, M.A. and Haber, M. (2026) ldprio: coverage-aware LD pruning for low-coverage genomes. *bioRxiv*, 2026.12.20.775559. https://doi.org/10.64898/2026.12.20.775559

```bibtex
@article{almarri2026ldprio,
  title   = {ldprio: coverage-aware {LD} pruning for low-coverage genomes},
  author  = {Almarri, Mohamed A. and Haber, Marc},
  journal = {bioRxiv},
  year    = {2026},
  doi     = {10.64898/2026.12.20.775559},
  url     = {https://www.biorxiv.org/content/10.64898/2026.12.20.775559v1}
}
```

## License

MIT — see [LICENSE](LICENSE).
