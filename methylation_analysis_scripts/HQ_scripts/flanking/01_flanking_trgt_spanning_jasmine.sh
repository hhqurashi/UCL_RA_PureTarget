#!/usr/bin/env bash
set -euo pipefail

# to extract TRGT-spanning reads from Jasmine outputs on a per-sample basis

if [[ $# -ne 3 ]]; then
    echo "Usage: bash 01_flanking_trgt_spanning_jasmine.sh <manifest_csv> <TISSUE: cec|blood> <PROJECT_ROOT>"
    exit 1
fi

CSV="$1"
TISSUE="$2"
PRJ="$3"

if [[ ! -f "${CSV}" ]]; then
    echo "[ERROR] Manifest not found: ${CSV}"
    exit 1
fi

case "${TISSUE}" in
    cec|blood) ;;
    *)
        echo "[ERROR] TISSUE must be 'cec' or 'blood'"
        exit 1
        ;;
esac

SUBSET_BAMS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${TISSUE}_phased/per-sample"
ALLELE="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${TISSUE}"

mkdir -p "${SUBSET_BAMS}" "${ALLELE}"

command -v samtools >/dev/null 2>&1 || { echo "[ERROR] samtools not found in PATH"; exit 1; }

if [[ "${TISSUE}" == "cec" ]]; then
    INTERRUPTED_IDS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCornea/interrupted_read_ids.txt"
else
    INTERRUPTED_IDS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expBlood/interrupted_read_ids.txt"
fi

while IFS= read -r p || [[ -n "$p" ]]; do
    [[ -z "${p}" ]] && continue

    sample=$(echo "${p}"   | cut -f 1 -d ",")
    trgt=$(echo "${p}"     | cut -f 2 -d ",")
    jasmine=$(echo "${p}"  | cut -f 3 -d ",")

    echo "[INFO] sample=${sample}"

    if [[ ! -f "${trgt}" ]]; then
        echo "[WARN] Missing TRGT BAM for ${sample}: ${trgt} -- skipping"
        continue
    fi

    if [[ ! -f "${jasmine}" ]]; then
        echo "[WARN] Missing Jasmine BAM for ${sample}: ${jasmine} -- skipping"
        continue
    fi

    samtools view -d AL:0 "${trgt}" | awk -F "\t" '{print $1}' > "${ALLELE}/${sample}_reads_0.txt"
    samtools view -d AL:1 "${trgt}" | awk -F "\t" '{print $1}' > "${ALLELE}/${sample}_reads_1.txt"

    samtools view \
        -N "${ALLELE}/${sample}_reads_1.txt" \
        -b \
        -o "${SUBSET_BAMS}/${sample}_1.bam" \
        "${jasmine}"
    samtools index "${SUBSET_BAMS}/${sample}_1.bam"

    samtools view \
        -N "${ALLELE}/${sample}_reads_0.txt" \
        -b \
        -o "${SUBSET_BAMS}/${sample}_0.bam" \
        "${jasmine}"
    samtools index "${SUBSET_BAMS}/${sample}_0.bam"

    # expanded reads with interruptions
    if [[ -f "${INTERRUPTED_IDS}" ]]; then
        samtools view \
            -N "${INTERRUPTED_IDS}" \
            -b \
            -o "${SUBSET_BAMS}/${sample}_expInt.bam" \
            "${jasmine}"
        samtools index "${SUBSET_BAMS}/${sample}_expInt.bam"
    fi

done < "${CSV}"

echo "[DONE] Subset phased Jasmine BAMs written to: ${SUBSET_BAMS}"