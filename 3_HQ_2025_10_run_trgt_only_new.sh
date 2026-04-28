#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
REF=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/refs/hg38.fa
REPEAT=${INPUT_DIR}/trgt_TCF4_CTC_repeat_hg38.bed   # TCF4 BED
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt

IN_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/methylation
OUT_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/trgt

############################################
# SELECT WHICH SAMPLES TO RUN
#
# Put sample_dir values here (the folder under outputs/methylation),
# e.g. sample_40, sample_41, sample_42, ...
#
# Leave empty () to run ALL samples.
############################################
#RUN_SAMPLE_DIRS=(sample_43_LH)   # <-- edit this list as needed
RUN_SAMPLE_DIRS=(sample_41_F35T_rep1 sample_41_F35T_rep2 sample_41_F35T_rep3 sample_43_LH sample_44_SM)          # <-- uncomment to run ALL

# helper: returns 0 if element exists in array, else 1
in_list() {
  local x="$1"; shift
  local e
  for e in "$@"; do [[ "$e" == "$x" ]] && return 0; done
  return 1
}

for bam in "${IN_ROOT}"/*/jasmine/*.5mc.bam; do
  sample_dir=$(basename "$(dirname "$(dirname "$bam")")")   # e.g. sample_37_JH (or sample_40)
  base=$(basename "$bam" .5mc.bam)                          # e.g. cornea_sample_40

  # If RUN_SAMPLE_DIRS is non-empty, only run those sample_dir values
  if (( ${#RUN_SAMPLE_DIRS[@]} > 0 )); then
    if ! in_list "$sample_dir" "${RUN_SAMPLE_DIRS[@]}"; then
      echo "[TRGT] Skipping ${sample_dir} (not in RUN_SAMPLE_DIRS)"
      continue
    fi
  fi

  # Optional skipping for problematic samples (example kept)
  if [[ "$sample_dir" == "sample_40" && "$base" == "cornea_sample_40" ]]; then
    echo "[TRGT] Skipping $sample_dir :: $base (no TCF4 reads)."
    continue
  fi

  out_vcf="${OUT_ROOT}/vcf/${sample_dir}"
  out_sorted="${OUT_ROOT}/vcf_sorted/${sample_dir}"
  out_bam="${OUT_ROOT}/spanning/${sample_dir}"
  out_svg="${OUT_ROOT}/plots/${sample_dir}"
  mkdir -p "$out_vcf" "$out_sorted" "$out_bam" "$out_svg"

  echo "[TRGT] ${sample_dir} :: ${base}"

  # ----------------- Genotype (cluster_targeted) -----------------
  "$TRGT" genotype \
    --genome "$REF" \
    --genotyper cluster \
    --repeats "$REPEAT" \
    --reads "$bam" \
    --output-prefix "${out_vcf}/trgt_${base}" \
    --max-depth 10000 \
    --threads 16 \
    --preset targeted

  # ----------------- Sort/index VCF and spanning BAM -----------------
  bcftools sort -Oz -o "${out_sorted}/sorted_trgt_${base}.vcf.gz" \
    "${out_vcf}/trgt_${base}.vcf.gz"
  bcftools index "${out_sorted}/sorted_trgt_${base}.vcf.gz"

  samtools sort -o "${out_bam}/sorted_trgt_${base}.spanning.bam" \
    "${out_vcf}/trgt_${base}.spanning.bam"
  samtools index "${out_bam}/sorted_trgt_${base}.spanning.bam"

  # ----------------- PLOTS WITHOUT METH (SVG) -----------------
  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_${base}.spanning.bam" \
    --repeat-id TCF4 \
    --image "${out_svg}/allele_nometh_${base}.svg" \
    --plot-type allele

  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_${base}.spanning.bam" \
    --repeat-id TCF4 \
    --image "${out_svg}/waterfall_nometh_${base}.svg" \
    --plot-type waterfall

  # ----------------- PLOTS WITH METH (SVG) -----------------
  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_${base}.spanning.bam" \
    --repeat-id TCF4 \
    --image "${out_svg}/allele_meth_${base}.svg" \
    --show meth \
    --plot-type allele

  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_${base}.spanning.bam" \
    --repeat-id TCF4 \
    --image "${out_svg}/waterfall_meth_${base}.svg" \
    --show meth \
    --plot-type waterfall
done