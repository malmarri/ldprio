#!/usr/bin/env bash
# Benchmark (i): Southern Arc low-coverage cohort (91 newly published genomes with <5% coverage,
# 5,004–56,693 called 1240k sites; 73 regional Western Eurasian .DG LD reference).
# Reproduces Figure 1A, Supplementary Table S3, and Supplementary Table S6 (r² = 0.45 panel-size control).
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
OUT="$WORKDIR/01_southern_arc_lt5pct"
mkdir -p "$OUT"

awk 'NR>1{print $1"\t"$2}' "$SL/sa_lt5pct_91.tsv" > "$OUT/sa91.keep"
cat "$OUT/sa91.keep" "$SL/ld_samples_regional_73.txt" > "$OUT/all.keep"

# Extract autosomes and compute QC on the 73 regional LD samples
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$OUT/all.keep" --autosome \
  --make-bed --out "$OUT/sub_auto" --threads "$THREADS"
"$PLINK2_BIN" --bfile "$OUT/sub_auto" --keep "$SL/ld_samples_regional_73.txt" \
  --maf 0.01 --geno 0.05 --write-snplist --out "$OUT/qc" --threads "$THREADS"

# Build preferred SNP lists: all 91 + sparsest 25% (k=23), 50% (k=46), 75% (k=68)
head -n 23 "$OUT/sa91.keep" > "$OUT/tier_25.keep"
head -n 46 "$OUT/sa91.keep" > "$OUT/tier_50.keep"
head -n 68 "$OUT/sa91.keep" > "$OUT/tier_75.keep"
for tag in sa91 tier_25 tier_50 tier_75; do
  "$PLINK2_BIN" --bfile "$OUT/sub_auto" --extract "$OUT/qc.snplist" --keep "$OUT/$tag.keep" \
    --geno 0.999999 --write-snplist --out "$OUT/pref_$tag" --threads "$THREADS"
done

# ldprio (r2 = 0.40)
"$LDPRIO_BIN" --bfile "$OUT/sub_auto" --priority-samples "$OUT/sa91.keep" \
  --ld-samples "$SL/ld_samples_regional_73.txt" --maf 0.01 --geno 0.05 \
  --window 200 --r2 0.4 --threads "$THREADS" --out "$OUT/ldprio_r40"

# PLINK 2 at r2 = 0.40 and panel-size-matched r2 = 0.45 (Table S6)
for r2 in 0.4 0.45; do
  rtag="${r2/./}"
  "$PLINK2_BIN" --bfile "$OUT/sub_auto" --keep "$SL/ld_samples_regional_73.txt" \
    --maf 0.01 --geno 0.05 --indep-pairwise 200 25 "$r2" \
    --out "$OUT/plink_plain_r$rtag" --threads "$THREADS"
  for tag in sa91 tier_25 tier_50 tier_75; do
    "$PLINK2_BIN" --bfile "$OUT/sub_auto" --keep "$SL/ld_samples_regional_73.txt" \
      --maf 0.01 --geno 0.05 --indep-pairwise 200 25 "$r2" \
      --indep-preferred "$OUT/pref_$tag.snplist" \
      --out "$OUT/plink_${tag}_r$rtag" --threads "$THREADS"
  done
done

# Count called sites surviving each SNP list
"$PLINK2_BIN" --bfile "$OUT/sub_auto" --keep "$OUT/sa91.keep" --missing sample-only \
  --out "$OUT/called_total" --threads "$THREADS"
for sp in "$OUT/ldprio_r40.snplist" "$OUT"/plink_*_r*.prune.in; do
  base="$(basename "$sp" | sed 's/\.snplist$//; s/\.prune\.in$//')"
  "$PLINK2_BIN" --bfile "$OUT/sub_auto" --keep "$OUT/sa91.keep" --extract "$sp" \
    --missing sample-only --out "$OUT/kept_$base" --threads "$THREADS"
done
echo "Done. Outputs in $OUT"
