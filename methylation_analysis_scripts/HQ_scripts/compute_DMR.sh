#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
  echo "Usage: bash run_methbat_signature_from_cpgtools.sh <cec|blood> <PROJECT_ROOT> <nEXP_vs_EXP|nEXP_vs_expInt|EXP_vs_expInt>"
  exit 1
fi

TISSUE="$1"       # cec or blood
PRJ="$2"
COMPARE="$3"

CPG_ROOT="${PRJ}/data/methylation_pipeline/4_cpgtools/ref_sites_only/${TISSUE}"
OUT_DIR="${PRJ}/outputs/methbat_dmr/${TISSUE}"
COLL="${OUT_DIR}/methbat_collection_${COMPARE}.tsv"

mkdir -p "${OUT_DIR}"

if [[ "${TISSUE}" == "cec" ]]; then
  SAMPLE_PREFIX="cornea_sample_"
elif [[ "${TISSUE}" == "blood" ]]; then
  SAMPLE_PREFIX="blood_sample_"
else
  echo "[ERROR] TISSUE must be cec or blood"
  exit 1
fi

case "${COMPARE}" in
  nEXP_vs_EXP)
    CONTROL_PATTERN="${SAMPLE_PREFIX}*_0"
    CASE_PATTERN="${SAMPLE_PREFIX}*_1"
    ;;
  nEXP_vs_expInt)
    CONTROL_PATTERN="${SAMPLE_PREFIX}*_0"
    CASE_PATTERN="${SAMPLE_PREFIX}*_expInt"
    ;;
  EXP_vs_expInt)
    CONTROL_PATTERN="${SAMPLE_PREFIX}*_1"
    CASE_PATTERN="${SAMPLE_PREFIX}*_expInt"
    ;;
  *)
    echo "[ERROR] COMPARE must be one of: nEXP_vs_EXP, nEXP_vs_expInt, EXP_vs_expInt"
    exit 1
    ;;
esac

printf "identifier\tfilename\tlabels\n" > "${COLL}"

# control group
find "${CPG_ROOT}" -mindepth 1 -maxdepth 1 -type d -name "${CONTROL_PATTERN}" | sort | while read -r d; do
    id=$(basename "${d}")
    prefix="${d}/${id}_cpg"
    if [[ -f "${prefix}.combined.bed" || -f "${prefix}.combined.bed.gz" ]]; then
        printf "%s\t%s\tcontrol\n" "${id}" "${prefix}" >> "${COLL}"
    fi
done

# case group
find "${CPG_ROOT}" -mindepth 1 -maxdepth 1 -type d -name "${CASE_PATTERN}" | sort | while read -r d; do
    id=$(basename "${d}")
    prefix="${d}/${id}_cpg"
    if [[ -s "${prefix}.combined.bed" || -s "${prefix}.combined.bed.gz" ]]; then
        printf "%s\t%s\tcase\n" "${id}" "${prefix}" >> "${COLL}"
    fi
done

echo "[INFO] Wrote collection file: ${COLL}"
column -t "${COLL}" | sed 's/^/[COLL] /'

/home/aszabo/miniconda3/bin/methbat signature \
  --threads 8 \
  --baseline-category control \
  --compare-category case \
  --input-collection "${COLL}" \
  --output-prefix "${OUT_DIR}/${COMPARE}" \
  --min-cpgs 5 \
  --max-gap 1000 \
  --min-delta 0.2 \
  --min-sample-frac 0.5 \
  --min-zscore 2 \
  --target-confidence 0.90

echo
echo "[INFO] Candidate DMR regions:"
grep -v '^#' "${OUT_DIR}/${COMPARE}.signature_regions.bed" || true

echo
echo "[INFO] chr18 candidates near TCF4:"
grep -v '^#' "${OUT_DIR}/${COMPARE}.signature_regions.bed" | \
awk '$1=="chr18" && $2 < 55590000 && $3 > 55585000' || true