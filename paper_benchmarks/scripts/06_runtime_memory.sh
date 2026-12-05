#!/usr/bin/env bash
# Runtime and peak memory benchmarks on the full Southern Arc dataset (1,150,639 SNPs x 5,940 individuals;
# 292 LD-reference samples), 1 and 8 threads, median of 5 runs after 1 warm-up run:
#   1) 6 Natufian priority samples (plus PLINK 2 plain and --indep-preferred at 8 threads)
#   2) All 1,340 low-coverage priority samples (6 Natufians + 1,334 extra)
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "$SCRIPT_DIR/../config.env"

SL="$SCRIPT_DIR/../sample_lists"
OUT="$WORKDIR/06_runtime_memory"
mkdir -p "$OUT"
N="${N_RUNS:-5}"

cat "$SL/natufians_6.txt" > "$OUT/prio_6.txt"
cat "$SL/natufians_6.txt" <(awk '{print $1"\t"$2}' "$SL/sweep_extra_1334.tsv") > "$OUT/prio_1340.txt"

bench_ldprio() {
  local label="$1" prio="$2"
  echo "=== ldprio ($label) ==="
  for th in 1 8; do
    "$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$prio" \
      --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
      -t "$th" --out "$OUT/${label}_t${th}" > /dev/null 2>&1
    : > "$OUT/${label}_times_t${th}"
    for _ in $(seq "$N"); do
      /usr/bin/time -l "$LDPRIO_BIN" --bfile "$SOUTHERN_ARC_BFILE" --priority-samples "$prio" \
        --ld-samples "$SL/ld_samples_292.txt" --maf 0.01 --geno 0.05 \
        -t "$th" --out "$OUT/${label}_t${th}" > /dev/null 2> "$OUT/t.err"
      awk '/ real /{t=$1} /maximum resident set size/{m=$1/1048576} END{printf "%s %.0f\n", t, m}' "$OUT/t.err" >> "$OUT/${label}_times_t${th}"
    done
    sort -n "$OUT/${label}_times_t${th}" | awk -v th="$th" -v n="$N" \
      '{t[NR]=$1; if($2>m)m=$2} END{printf "threads=%s runs=%d median_s=%.1f min_s=%.1f max_s=%.1f peak_MB=%d\n", th, n, t[int((n+1)/2)], t[1], t[n], m}'
  done
  cmp "$OUT/${label}_t1.snplist" "$OUT/${label}_t8.snplist" && echo "1 and 8 threads: identical output"
}

bench_ldprio "natufians6" "$OUT/prio_6.txt"
bench_ldprio "lowcov1340" "$OUT/prio_1340.txt"
