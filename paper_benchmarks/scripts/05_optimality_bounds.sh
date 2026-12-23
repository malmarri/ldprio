#!/usr/bin/env bash
# Clique-cover upper bound on the SNPs each Natufian could keep, compared with ldprio
# run with that Natufian as the only priority sample (the ">=99.81%" optimality check).
# Requires: (cd paper_benchmarks/optimality && cargo build --release)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
BOUNDS_BIN="${BOUNDS_BIN:-$SCRIPT_DIR/../optimality/target/release/bounds}"
OUT="$WORKDIR/05_optimality"
mkdir -p "$OUT"

"$BOUNDS_BIN" "$SOUTHERN_ARC_BFILE" "$SL/natufians_6.txt" "$SL/ld_samples_292.txt" > "$OUT/bounds.tsv"
printf 'sample\tcalls_after_qc\tlower\tupper\tldprio_alone\tpct_of_upper\n' > "$OUT/optimality.tsv"
tail -n +2 "$OUT/bounds.tsv" | while IFS=$'\t' read -r s c lo up; do
  awk -v s="$s" '$2 == s' "$SL/natufians_6.txt" > "$OUT/$s.prio"
  "$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$OUT/$s.prio" \
    --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 --window 200 --r2 0.4 \
    --threads "$THREADS" --out "$OUT/$s" 2> "$OUT/$s.log"
  # With one priority sample, the priority pool is exactly that sample's called SNPs
  kept=$(sed -nE 's/.*final:.*priority retained ([0-9,]+)\/.*/\1/p' "$OUT/$s.log" | tr -d ,)
  awk -v s="$s" -v c="$c" -v l="$lo" -v u="$up" -v k="$kept" \
    'BEGIN{printf "%s\t%s\t%s\t%s\t%s\t%.2f\n", s, c, l, u, k, 100 * k / u}' >> "$OUT/optimality.tsv"
done
cat "$OUT/optimality.tsv"
