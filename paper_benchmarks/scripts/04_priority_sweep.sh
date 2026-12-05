#!/usr/bin/env bash
# Benchmark (iv): Priority-sample scaling sweep — six Natufians plus up to 1,334 extra
# low-coverage ancient genomes nominated (sparsest-first and random orders), holding out 200 samples.
# Reproduces Figure 1D.
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
OUT="$WORKDIR/04_priority_sweep"
mkdir -p "$OUT"

# Sparsest-first ordering of the 1,334 extra low-coverage genomes
sort -t$'\t' -k3,3n "$SL/sweep_extra_1334.tsv" | awk '{print $1"\t"$2}' > "$OUT/extra_sparse.txt"

for k in 0 10 25 50 100 250 500 1000 1334; do
  cat "$SL/natufians_6.txt" > "$OUT/prio_sparse_${k}.txt"
  if [ "$k" -gt 0 ]; then
    head -n "$k" "$OUT/extra_sparse.txt" >> "$OUT/prio_sparse_${k}.txt"
  fi
  "$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$OUT/prio_sparse_${k}.txt" --autosome \
    --geno 0.999999 --write-snplist --out "$OUT/pref_sparse_${k}" --threads "$THREADS"
  "$PLINK2_BIN" --bfile "$SOUTHERN_ARC_BFILE" --keep "$SL/ld_samples_292.txt" --autosome \
    --maf 0.01 --geno 0.05 --indep-pairwise 200 25 0.4 \
    --indep-preferred "$OUT/pref_sparse_${k}.snplist" \
    --out "$OUT/plink_sparse_${k}" --threads "$THREADS"
  "$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$OUT/prio_sparse_${k}.txt" \
    --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
    --window 200 --r2 0.4 --threads "$THREADS" --out "$OUT/ldprio_sparse_${k}"
done
echo "Done. Outputs in $OUT"
