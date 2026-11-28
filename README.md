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

On a realistic West Asian ancient DNA callset (Lazaridis et al. 2016; 78 ancients, 1240k panel, 73 regional LD genomes, `--maf 0.01 --geno 0.05`, window 200, r² 0.4), mean share of each sample's called sites surviving pruning:

| Scenario | PLINK 2 | PLINK 2 `--indep-preferred` | `ldprio` |
| --- | ---: | ---: | ---: |
| 27 low-coverage individuals nominated | 19.6% | 23.5% | **38.0%** |
| All 78 nominated | 19.4% | 19.2% | **29.0%** |
| ↳ Natufians (6, sparsest group) | 19.8% | 19.7% | **53.3%** |

Re-pruning any `ldprio` output with PLINK 2 removes **0 SNPs**. Pruning a 1.15M-SNP panel takes **4–7 seconds** and **~400–550 MB RAM** on 8 threads (Apple M2 Pro).

👉 **[See full benchmarks (downsampling, mixed coverage, Natufians, sweep, MAF & runtime checks)](docs/benchmarks.md)**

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

## Tests

```bash
cargo test --release
```

## License

MIT — see [LICENSE](LICENSE).
