#!/usr/bin/env bash
set -euo pipefail

# for calling methylation scores from subset phased Jasmine BAMs

if [[ $# -ne 2 ]]; then
    echo "Usage: bash 02_flanking_pb_methylation.sh <TISSUE: cec|blood> <PROJECT_ROOT>"
    exit 1
fi

TISSUE="$1"
PRJ="$2"
MODEL=/home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/models/pileup_calling_model.v1.tflite

case "${TISSUE}" in
    cec|blood) ;;
    *)
        echo "[ERROR] TISSUE must be 'cec' or 'blood'"
        exit 1
        ;;
esac

CPG_OUT="${PRJ}/data/methylation_pipeline/4_cpgtools/ref_sites_only/${TISSUE}"
REF="${PRJ}/refs/hg38.fa"
SUBSET_JASMINE_BAMS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${TISSUE}_phased/per-sample"

CPG_TOOLS=/home/aszabo/bin/pb-CpG-tools-v2.3.2-x86_64-unknown-linux-gnu/bin/aligned_bam_to_cpg_scores
[[ -x "${CPG_TOOLS}" ]] || { echo "[ERROR] pb-CpG-tools not found at ${CPG_TOOLS}"; exit 1; }

mkdir -p "${CPG_OUT}"

for bam in "${SUBSET_JASMINE_BAMS}"/*.bam; do
    [[ -e "${bam}" ]] || continue

    sample=$(basename "${bam}" | cut -d "." -f 1)

    echo "[INFO] ${sample}"
    mkdir -p "${CPG_OUT}/${sample}"

    "${CPG_TOOLS}" \
        --bam "${bam}" \
        --pileup-mode model \
        --modsites-mode reference \
        --model "${MODEL}" \
        --min-coverage 4 \
        --min-mapq 1 \
        --output-prefix "${CPG_OUT}/${sample}/${sample}_cpg" \
        --threads 4 \
        --ref "${REF}"

    if compgen -G "${CPG_OUT}/${sample}/*.combined.bed.gz" > /dev/null; then
        gunzip -f "${CPG_OUT}/${sample}"/*.combined.bed.gz
    fi
done

echo "[DONE] CpGtools outputs written to: ${CPG_OUT}"