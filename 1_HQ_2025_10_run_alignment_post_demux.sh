#!/usr/bin/env bash
set -euo pipefail

#WHEN RUNNING NEXT ALTER NAMING CONVENTION FOR SAVED FILES

# UCL_Oct_2025
INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
OUTPUT_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/mapped_bam
REF=${INPUT_DIR}/hg38.fa
REF_INDEX=${INPUT_DIR}/hg38.fa.mmi
README=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/data/updated_README_all_samples_genotypes.csv
HIFI_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/hifi_bam

DEMUX_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/demultiplexed_UCL_October_2025

mkdir -p "${OUTPUT_DIR}"

for bam in "${DEMUX_DIR}"/*.bam; do
  echo "[map] $bam"

  barcode=$(basename "${bam}" | cut -f3 -d"-" | cut -f1 -d"." | tr -d 'bc')
  sample_dir=$(grep "${barcode}" <(grep 'UCL_Oct_2025' "${README}") | cut -f1,3 -d"," | sed -e 's/,/_/g')
  sample_name=$(grep "${barcode}" <(grep 'UCL_Oct_2025' "${README}") | awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

  sample_name=$(echo "${sample_name}" | sed 's/[ ()]/_/g')
  sample_dir=$(echo "${sample_dir}" | sed 's/[ ()]/_/g')

  mkdir -p "${OUTPUT_DIR}/${sample_dir}"
  mkdir -p "${HIFI_DIR}/${sample_dir}"         

  extracthifi "${bam}" "${HIFI_DIR}/${sample_dir}/${sample_name}.bam"

  echo "Aligning ${sample_name}"
  pbmm2 align "${REF_INDEX}" "${HIFI_DIR}/${sample_dir}/${sample_name}.bam" \
    "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam" --preset CCS --sort

  echo "Indexing ${sample_name}"
  samtools index "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam" \
                 "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai"
done