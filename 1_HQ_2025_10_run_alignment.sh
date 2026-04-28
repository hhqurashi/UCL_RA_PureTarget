#!/usr/bin/env bash
set -euo pipefail

#WHEN RUNNING NEXT ALTER NAMING CONVENTION FOR SAVED FILES

# UCL_Jan_2026
INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
OUTPUT_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/mapped_bam
REF=${INPUT_DIR}/hg38.fa
REF_INDEX=${INPUT_DIR}/hg38.fa.mmi
README=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/data/updated_README_all_samples_genotypes.csv
UCL_Jan_2026=/home/hqurashi/data/m64045e_251218_164712.subreads.bam
HIFI_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/hifi_bam

BARCODES=${INPUT_DIR}/SMRTbell_Barcoded_Adapter_Plate_3.0_bc2001-bc2096.fasta
OUTPUT_DEMULTIPLEX=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/demultiplexed_UCL_January_2026
OUT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026

mkdir -p "${OUTPUT_DIR}" "${OUT}/ccs" "${OUTPUT_DEMULTIPLEX}" "${HIFI_DIR}"

ccs --hifi-kinetics "${UCL_Jan_2026}" "${OUT}/ccs/UCL_January_2026.ccs.bam"

# demultiplex
lima --hifi-preset SYMMETRIC-ADAPTERS --split-bam-named --peek-guess \
  "${OUT}/ccs/UCL_January_2026.ccs.bam" "${BARCODES}" \
  "${OUTPUT_DEMULTIPLEX}/UCL_January_2026.bam"

for bam in "${OUTPUT_DEMULTIPLEX}"/*.bam; do
  echo "${bam}"

  barcode=$(basename "${bam}" | cut -f3 -d"-" | cut -f1 -d"." | tr -d 'bc')
  echo "${barcode}"

  sample_dir=$(grep "${barcode}" <(grep 'UCL_Jan_2026' "${README}") | cut -f1,3 -d"," | sed -e 's/,/_/g')
  sample_name=$(grep "${barcode}" <(grep 'UCL_Jan_2026' "${README}") | awk -F "," '{print($4 "_" $1 "_" $2 "_" $8)}')

  sample_name=$(echo "${sample_name}" | sed 's/[ ()]/_/g')
  sample_dir=$(echo "${sample_dir}" | sed 's/[ ()]/_/g')

  mkdir -p "${OUTPUT_DIR}/${sample_dir}" "${HIFI_DIR}/${sample_dir}"

  extracthifi "${bam}" "${HIFI_DIR}/${sample_dir}/${sample_name}.bam"

  echo "Aligning ${sample_name}"
  pbmm2 align "${REF_INDEX}" "${HIFI_DIR}/${sample_dir}/${sample_name}.bam" \
    "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam" --preset CCS --sort

  echo "Indexing ${sample_name}"
  samtools index "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam" \
                 "${OUTPUT_DIR}/${sample_dir}/mapped_${sample_name}.bam.bai"
done