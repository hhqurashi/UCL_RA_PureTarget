#!/usr/bin/env bash
set -euo pipefail

PRJ=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD
RUN_ROOT="${PRJ}/outputs_checking_UCL2026"
HIFI_ROOT="${RUN_ROOT}/hifi_bam"
OUT_DIR="${RUN_ROOT}/run5_overall_stats"

mkdir -p "${OUT_DIR}"

BAM_LIST="${OUT_DIR}/run5_hifi_bams.txt"
MERGED_BAM="${OUT_DIR}/run5_all_samples_merged.bam"
STATS_TXT="${OUT_DIR}/run5_stats.txt"

find "${HIFI_ROOT}" -type f -name "*.bam" | sort > "${BAM_LIST}"

echo "[INFO] Merging all run 5 HiFi BAMs..."
samtools merge -f -b "${BAM_LIST}" "${MERGED_BAM}"
samtools index "${MERGED_BAM}"

echo "[INFO] Running samtools stats..."
samtools stats "${MERGED_BAM}" > "${STATS_TXT}"

echo "[DONE] Wrote:"
echo "  ${MERGED_BAM}"
echo "  ${MERGED_BAM}.bai"
echo "  ${STATS_TXT}"