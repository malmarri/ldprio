#!/usr/bin/env bash
# Benchmark (ii): Controlled coverage downsampling (20 ancient individuals with >900k 1240k sites,
# 5 coverage tiers [5k, 15k, 30k, 60k, 120k] x 3 replicates, uniform and mixed nomination).
# Reproduces Figure 1B and Supplementary Tables S2 and S4.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
OUT="$WORKDIR/02_controlled_downsampling"
mkdir -p "$OUT"

awk '{print $1"\t"$2}' "$SL/downsample_20.tsv" > "$OUT/tests20.keep"
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$OUT/tests20.keep" --autosome \
  --make-bed --out "$OUT/tests20_raw" --threads "$THREADS"
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" --autosome \
  --make-bed --out "$OUT/ld292_raw" --threads "$THREADS"

# Downsample to 5k, 15k, 30k, 60k, 120k x 3 replicates (seed 20261128)
"$THIN_BIN" "$OUT/tests20_raw" "$OUT/thinned" 20261128 "5000,15000,30000,60000,120000" 3
"$PLINK2_BIN" --bfile "$OUT/ld292_raw" \
  --pmerge "$OUT/thinned.bed" "$OUT/thinned.bim" "$OUT/thinned.fam" \
  --make-bed --out "$OUT/merged_1240k" --threads "$THREADS"

# Plain PLINK 2 baseline
"$PLINK2_BIN" --bfile "$OUT/merged_1240k" --keep "$SL/ld_samples_292.txt" \
  --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
  --out "$OUT/plink_plain" --threads "$THREADS"

# Uniform coverage (one level nominated at a time)
for lv in 5 15 30 60 120; do
  for rep in 1 2 3; do
    tag="uni_c${lv}k_r${rep}"
    awk -v t="_c${lv}k_r${rep}" '$2 ~ t {print $1"\t"$2}' "$OUT/thinned.fam" > "$OUT/$tag.prio"
    "$PLINK2_BIN" --bfile "$OUT/merged_1240k" --keep "$OUT/$tag.prio" --geno 0.999999 \
      --write-snplist --out "$OUT/$tag.pref" --threads "$THREADS"
    "$PLINK2_BIN" --bfile "$OUT/merged_1240k" --keep "$SL/ld_samples_292.txt" \
      --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
      --indep-preferred "$OUT/$tag.pref.snplist" --out "$OUT/$tag.p2pref" --threads "$THREADS"
    "$LDPRIO_BIN" --bfile "$OUT/merged_1240k" --priority-samples "$OUT/$tag.prio" \
      --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
      --threads "$THREADS" --out "$OUT/$tag.ldprio"
  done
done

# Mixed coverage (all 100 downsampled individuals of a replicate nominated together)
for rep in 1 2 3; do
  tag="mix_r${rep}"
  awk -v t="_r${rep}$" '$2 ~ t {print $1"\t"$2}' "$OUT/thinned.fam" > "$OUT/$tag.prio"
  "$LDPRIO_BIN" --bfile "$OUT/merged_1240k" --priority-samples "$OUT/$tag.prio" \
    --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
    --threads "$THREADS" --out "$OUT/$tag.ldprio"
  for lv in 5 15 30 60 120; do
    awk -v lv="$lv" '{split($2,a,"_c"); split(a[2],b,"k"); if (b[1]+0 <= lv) print}' "$OUT/$tag.prio" > "$OUT/$tag.le${lv}.keep"
    "$PLINK2_BIN" --bfile "$OUT/merged_1240k" --keep "$OUT/$tag.le${lv}.keep" --geno 0.999999 \
      --write-snplist --out "$OUT/$tag.le${lv}.pref" --threads "$THREADS"
    "$PLINK2_BIN" --bfile "$OUT/merged_1240k" --keep "$SL/ld_samples_292.txt" \
      --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
      --indep-preferred "$OUT/$tag.le${lv}.pref.snplist" \
      --out "$OUT/$tag.p2_le${lv}" --threads "$THREADS"
  done
done
echo "Done. Outputs in $OUT"
