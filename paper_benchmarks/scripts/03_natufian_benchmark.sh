#!/usr/bin/env bash
# Benchmark (iii): Six Epipaleolithic Natufians nominated alone (1240k sites, 292 LD ref),
# plus physical-window checks (250–1,000 kb) and PLINK 2 re-pruning independence verification.
# Reproduces Figure 1C and Supplementary Table S5.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
OUT="$WORKDIR/03_natufian"
mkdir -p "$OUT"

# Preferred SNP list (all SNPs called in at least one Natufian)
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/natufians_6.txt" --autosome \
  --geno 0.999999 --write-snplist --out "$OUT/nat_pref" --threads "$THREADS"

# Variant-count window (200 variants, r2 = 0.4)
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" --autosome \
  --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
  --out "$OUT/plink_plain_v200" --threads "$THREADS"
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" --autosome \
  --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
  --indep-preferred "$OUT/nat_pref.snplist" \
  --out "$OUT/plink_pref_v200" --threads "$THREADS"
"$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$SL/natufians_6.txt" \
  --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
  --window 200 --r2 0.4 --threads "$THREADS" --out "$OUT/ldprio_v200"

# Verify strict LD independence by re-pruning ldprio output with PLINK 2
"$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" \
  --extract "$OUT/ldprio_v200.snplist" --indep-pairwise 200 25 0.4 \
  --out "$OUT/reprune_check" --threads "$THREADS"
echo "Residual LD SNPs dropped on re-pruning ldprio output: $(wc -l < "$OUT/reprune_check.prune.out")"

# Physical-window checks (250, 500, 1000 kb)
for kb in 250 500 1000; do
  "$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" --autosome \
    --maf 0.01 --geno 0.05 --indep-pairwise "${kb}kb" 1 0.4 \
    --indep-preferred "$OUT/nat_pref.snplist" \
    --out "$OUT/plink_pref_kb${kb}" --threads "$THREADS"
  "$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$SL/natufians_6.txt" \
    --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
    --window-kb "$kb" --r2 0.4 --threads "$THREADS" --out "$OUT/ldprio_kb${kb}"
done
echo "Done. Outputs in $OUT"
