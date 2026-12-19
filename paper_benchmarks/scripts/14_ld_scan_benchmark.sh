#!/usr/bin/env bash
# Reproduce the ldprio v2.6.1 --ld-scan diagnostics and East Asian 374-sample
# like-for-like smartpca comparison (--exclude-bed --window-kb 750 vs --window 200).
# Requires: ldprio >= 2.6.1, smartpca (EIGENSOFT v18725), and AADR v66.2M / HO PLINK filesets.
set -euo pipefail

LDPRIO="${LDPRIO:-ldprio}"
SMARTPCA="${SMARTPCA:-smartpca}"
THREADS="${THREADS:-8}"
DATA_DIR="${DATA_DIR:-/tmp/ldprio_loadings_verify}"
OUT_DIR="${OUT_DIR:-ld_scan_benchmark_out}"
mkdir -p "${OUT_DIR}"

# 1. Run --ld-scan across homogeneous (East Asia 374, NW Europe 215) on 2.14M and HO,
#    plus structured Global (172) and slower-decaying Regional (90) on 2.14M.
for pair in \
  "eas374_2m:${DATA_DIR}/10_loadings_eas374/m2_unpruned" \
  "eas374_ho:${DATA_DIR}/10_loadings_eas374/ho_unpruned" \
  "nweur_2m:${DATA_DIR}/10_loadings_nweur/m2_unpruned" \
  "nweur_ho:${DATA_DIR}/10_loadings_nweur/ho_unpruned" \
  "global_2m:${DATA_DIR}/10_loadings_global/m2_unpruned" \
  "regional_2m:${DATA_DIR}/10_loadings_regional/m2_unpruned"; do
  name="${pair%%:*}"
  bfile="${pair#*:}"
  ref="${OUT_DIR}/${name}.ref"
  awk '{print $1, $2}' "${bfile}.fam" > "${ref}"
  "${LDPRIO}" \
    --bfile "${bfile}" \
    --ld-samples "${ref}" \
    --maf 0.01 --geno 0.05 --r2 0.4 \
    --ld-scan --annotate-build hg19 \
    --threads "${THREADS}" \
    --out "${OUT_DIR}/${name}"
done

# 2. Like-for-like 374-sample East Asian 2.14M pruning & smartpca loadings check:
#    (a) --exclude-bed <scan BED> --window-kb 750
#    (b) --window 200 (default variant-count window)
EAS_BFILE="${DATA_DIR}/10_loadings_eas374/m2_unpruned"
EAS_REF="${OUT_DIR}/eas374_2m.ref"

"${LDPRIO}" \
  --bfile "${EAS_BFILE}" \
  --ld-samples "${EAS_REF}" \
  --priority-samples "${EAS_REF}" \
  --maf 0.01 --geno 0.05 --r2 0.4 \
  --exclude-bed "${OUT_DIR}/eas374_2m.ldscan.regions.bed" \
  --window-kb 750 --residual-ld --make-bed \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/eas374_kb750"

"${LDPRIO}" \
  --bfile "${EAS_BFILE}" \
  --ld-samples "${EAS_REF}" \
  --priority-samples "${EAS_REF}" \
  --maf 0.01 --geno 0.05 --r2 0.4 \
  --window 200 --make-bed \
  --threads "${THREADS}" \
  --out "${OUT_DIR}/eas374_w200"

for arm in eas374_kb750 eas374_w200; do
  awk '{print $2, ($5==1?"M":($5==2?"F":"U")), $1}' "${OUT_DIR}/${arm}.fam" > "${OUT_DIR}/${arm}.ind"
  cat > "${OUT_DIR}/${arm}.par" <<EOF
genotypename:    ${OUT_DIR}/${arm}.bed
snpname:         ${OUT_DIR}/${arm}.bim
indivname:       ${OUT_DIR}/${arm}.ind
evecoutname:     ${OUT_DIR}/${arm}.evec
evaloutname:     ${OUT_DIR}/${arm}.eval
snpweightoutname:${OUT_DIR}/${arm}.snpweight
numoutevec:      4
numoutlieriter:  0
altnormstyle:    NO
numthreads:      ${THREADS}
EOF
  "${SMARTPCA}" -p "${OUT_DIR}/${arm}.par" > "${OUT_DIR}/${arm}.smartpca.log"
done

echo "Done. Outputs in ${OUT_DIR}."
