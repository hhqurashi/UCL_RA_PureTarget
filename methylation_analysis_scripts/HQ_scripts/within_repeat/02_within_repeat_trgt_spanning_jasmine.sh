#!/bin/bash
set -euo pipefail

### to extract TRGT-spanning reads from Jasmine outputs on a per-sample basis

if [[ $# -lt 3 ]]; then
    echo "Usage: bash 02_within_repeat_trgt_spanning_jasmine.sh <manifest.csv> <TISSUE> <project_root>"
    exit 1
fi

CSV=$1
TISSUE=$2
PRJ=$3

tissue_lc=$(echo "${TISSUE}" | tr '[:upper:]' '[:lower:]')

SUBSET_BAMS="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${tissue_lc}_phased/per-sample"
ALLELE="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${tissue_lc}"

mkdir -p "${SUBSET_BAMS}" "${ALLELE}"

while IFS= read -r p; do
    [[ -z "${p}" ]] && continue

    sample=$(echo "${p}"   | cut -f 1 -d "," | sed 's/^ *//;s/ *$//')
    trgt=$(echo "${p}"     | cut -f 2 -d "," | sed 's/^ *//;s/ *$//')
    jasmine=$(echo "${p}"  | cut -f 3 -d "," | sed 's/^ *//;s/ *$//')

    # Separate reads based on TRGT phasing
    samtools view -d AL:0 "${trgt}" | \
        awk -F "\t" '{print $1}' > "${ALLELE}/${sample}_reads_0.txt"

    samtools view -d AL:1 "${trgt}" | \
        awk -F "\t" '{print $1}' > "${ALLELE}/${sample}_reads_1.txt"

    # allele 1
    samtools view \
        -N "${ALLELE}/${sample}_reads_1.txt" \
        -b \
        -o "${SUBSET_BAMS}/${sample}_1.bam" \
        "${jasmine}"

    samtools index "${SUBSET_BAMS}/${sample}_1.bam"

    # allele 0
    samtools view \
        -N "${ALLELE}/${sample}_reads_0.txt" \
        -b \
        -o "${SUBSET_BAMS}/${sample}_0.bam" \
        "${jasmine}"

    samtools index "${SUBSET_BAMS}/${sample}_0.bam"

    # expanded reads with interruptions
    # this is handled separately in the pooled interrupted-read workflow
done < "${CSV}"