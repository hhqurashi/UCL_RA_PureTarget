#!/usr/bin/env bash
set -euo pipefail

# to merge all the selected sample BAMs together for pooled flanking methylation analysis
# adapted from NZ's pool_bams.sh, but using current manifests and paths

if [[ $# -ne 3 ]]; then
    echo "Usage: bash 04_flanking_pool_bams.sh <manifest_csv> <TISSUE: cec|blood> <PROJECT_ROOT>"
    exit 1
fi

MANIFEST="$1"
TISSUE="$2"
PRJ="$3"

if [[ ! -f "${MANIFEST}" ]]; then
    echo "[ERROR] Manifest not found: ${MANIFEST}"
    exit 1
fi

case "${TISSUE}" in
    cec)
        TISSUE_LABEL="CEC"
        INTERRUPTED_IDS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCornea/interrupted_read_ids.txt"
        ;;
    blood)
        TISSUE_LABEL="Blood"
        INTERRUPTED_IDS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expBlood/interrupted_read_ids.txt"
        ;;
    *)
        echo "[ERROR] TISSUE must be 'cec' or 'blood'"
        exit 1
        ;;
esac

OUT="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_exp${TISSUE_LABEL}"
TRGT_READS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/read_ids"
PHASING="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${TISSUE}"
SUBSET_BAMS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${TISSUE}_phased/merged"

mkdir -p "${OUT}" "${TRGT_READS}" "${PHASING}" "${SUBSET_BAMS}"

command -v samtools >/dev/null 2>&1 || { echo "[ERROR] samtools not found in PATH"; exit 1; }

TRGT_LIST="${OUT}/trgt_bams.txt"
JASMINE_LIST="${OUT}/jasmine_bams.txt"

cut -f 2 -d "," "${MANIFEST}" > "${TRGT_LIST}"
cut -f 3 -d "," "${MANIFEST}" > "${JASMINE_LIST}"

echo "[INFO] Merging TRGT BAMs..."
samtools merge -f -b "${TRGT_LIST}" "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt.bam"
samtools index "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt.bam"

echo "[INFO] Extracting merged TRGT read IDs..."
samtools view "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt.bam" | cut -f1 > "${TRGT_READS}/merged_hifi_exp${TISSUE_LABEL}_trgt_spanning_reads.txt"

echo "[INFO] Merging Jasmine BAMs..."
samtools merge -f -b "${JASMINE_LIST}" "${OUT}/merged_hifi_exp${TISSUE_LABEL}_jasmine.bam"
samtools index "${OUT}/merged_hifi_exp${TISSUE_LABEL}_jasmine.bam"

echo "[INFO] Subsetting merged Jasmine BAM to merged TRGT-spanning reads..."
samtools view \
    -h \
    -N "${TRGT_READS}/merged_hifi_exp${TISSUE_LABEL}_trgt_spanning_reads.txt" \
    -b \
    -o "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine.bam" \
    "${OUT}/merged_hifi_exp${TISSUE_LABEL}_jasmine.bam"
samtools index "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine.bam"

echo "[INFO] Splitting pooled TRGT BAM by allele..."

# allele 1
samtools view -d AL:1 "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt.bam" | \
    awk -F "\t" '{print $1}' > "${PHASING}/merged_hifi_exp${TISSUE_LABEL}_reads_1.txt"

samtools view \
    -h \
    -N "${PHASING}/merged_hifi_exp${TISSUE_LABEL}_reads_1.txt" \
    -b \
    -o "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_1.bam" \
    "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine.bam"
samtools index "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_1.bam"

# allele 0
samtools view -d AL:0 "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt.bam" | \
    awk -F "\t" '{print $1}' > "${PHASING}/merged_hifi_exp${TISSUE_LABEL}_reads_0.txt"

samtools view \
    -h \
    -N "${PHASING}/merged_hifi_exp${TISSUE_LABEL}_reads_0.txt" \
    -b \
    -o "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_0.bam" \
    "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine.bam"
samtools index "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_0.bam"

# interrupted
if [[ -f "${INTERRUPTED_IDS}" ]]; then
    echo "[INFO] Creating pooled interrupted BAM from ${INTERRUPTED_IDS}..."
    samtools view \
        -h \
        -N "${INTERRUPTED_IDS}" \
        -b \
        -o "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_interrupted.bam" \
        "${OUT}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine.bam"
    samtools index "${SUBSET_BAMS}/merged_hifi_exp${TISSUE_LABEL}_trgt_jasmine_interrupted.bam"
else
    echo "[WARN] Interrupted read list not found: ${INTERRUPTED_IDS}"
fi

echo "[DONE] Pooled merged BAMs written under: ${OUT}"
echo "[DONE] Pooled subset BAMs written under: ${SUBSET_BAMS}"