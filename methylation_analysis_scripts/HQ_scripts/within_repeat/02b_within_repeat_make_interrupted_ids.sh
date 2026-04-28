#!/bin/bash
set -euo pipefail

# pooled interrupted-read detection using the same logic as the original workflow:
# make pooled TRGT fasta -> bbduk with literal=CGG -> extract read IDs from interrupted.fa

if [[ $# -lt 5 ]]; then
    echo "Usage: bash 02b_within_repeat_make_interrupted_ids.sh <manifest.csv> <TISSUE> <project_root> <make_fasta_R> <bbduk_cmd>"
    exit 1
fi

CSV=$1
TISSUE=$2
PRJ=$3
MAKE_FASTA_R=$4
BBDUK_CMD=$5

OUT="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_exp${TISSUE}"
mkdir -p "${OUT}"

tmp_bams=$(mktemp)
trap 'rm -f "${tmp_bams}"' EXIT

while IFS= read -r p; do
    [[ -z "${p}" ]] && continue
    trgt=$(echo "${p}" | cut -f 2 -d "," | sed 's/^ *//;s/ *$//')
    echo "${trgt}" >> "${tmp_bams}"
done < "${CSV}"

samtools merge -f -b "${tmp_bams}" -o "${OUT}/merged_hifi_exp${TISSUE}_trgt.bam"
samtools index "${OUT}/merged_hifi_exp${TISSUE}_trgt.bam"

samtools view "${OUT}/merged_hifi_exp${TISSUE}_trgt.bam" | cut -f1 > "${OUT}/merged_hifi_exp${TISSUE}_trgt_spanning_reads.txt"

samtools view "${OUT}/merged_hifi_exp${TISSUE}_trgt.bam" | \
    awk -F "\t" '{print $1","$10}' > "${OUT}/merged_hifi_exp${TISSUE}_trgt.csv"

Rscript --vanilla "${MAKE_FASTA_R}" \
    "${OUT}/merged_hifi_exp${TISSUE}_trgt.csv" \
    "${OUT}/merged_hifi_exp${TISSUE}_trgt.fasta"

"${BBDUK_CMD}" \
    in="${OUT}/merged_hifi_exp${TISSUE}_trgt.fasta" \
    out="${OUT}/uninterrupted.fa" \
    outm="${OUT}/interrupted.fa" \
    literal=CGG k=3 mm=f rcomp=f mcf=0.05

if [[ -s "${OUT}/interrupted.fa" ]]; then
    grep '^>' "${OUT}/interrupted.fa" | sed 's/^>//' > "${OUT}/interrupted_read_ids.txt" || true
else
    : > "${OUT}/interrupted_read_ids.txt"
fi