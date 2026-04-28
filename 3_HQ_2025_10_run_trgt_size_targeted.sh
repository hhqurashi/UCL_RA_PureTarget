#!/usr/bin/env bash
set -euo pipefail
trap 'echo "[ERROR] line $LINENO: $BASH_COMMAND" >&2' ERR

INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
REF=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/refs/hg38.fa
REPEAT=${INPUT_DIR}/trgt_TCF4_CTC_repeat_hg38.bed
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt

IN_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/methylation

# keep size_targeted separate from your main cluster_targeted outputs
OUT_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/trgt_size_targeted

shopt -s nullglob

for bam in "${IN_ROOT}"/*/jasmine/*.5mc.bam; do
  sample_dir=$(basename "$(dirname "$(dirname "$bam")")")
  base=$(basename "$bam" .5mc.bam)

  # existing skip: problematic cornea sample_40 with no TCF4 reads
  if [[ "$sample_dir" == "sample_40" && "$base" == "cornea_sample_40" ]]; then
    echo "[TRGT size_targeted] Skipping $sample_dir :: $base (no TCF4 reads)."
    continue
  fi

  # new skip: sample_42 has no reads at TCF4
  case "$base" in
    sample_42*|blood_sample_42*|cornea_sample_42*|imm_cornea_sample_42*)
      echo "[TRGT size_targeted] Skipping $sample_dir :: $base (no TCF4 reads)."
      continue
      ;;
  esac

  out_vcf="${OUT_ROOT}/vcf/${sample_dir}"
  out_sorted="${OUT_ROOT}/vcf_sorted/${sample_dir}"
  out_bam="${OUT_ROOT}/spanning/${sample_dir}"
  out_svg="${OUT_ROOT}/plots/${sample_dir}"
  mkdir -p "$out_vcf" "$out_sorted" "$out_bam" "$out_svg"

  echo "[TRGT size_targeted] ${sample_dir} :: ${base}"

  # ----------------- Genotype (size_targeted) -----------------
  "$TRGT" genotype \
    --genome "$REF" \
    --genotyper size \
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