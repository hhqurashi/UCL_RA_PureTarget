#!/usr/bin/env bash
set -euo pipefail

shopt -s nullglob

INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
REF=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/refs/hg38.fa
REPEAT=${INPUT_DIR}/trgt_DMPK_repeat_hg38.bed
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt

IN_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/methylation
OUT_ROOT=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs/trgt

for bam in "${IN_ROOT}"/*/jasmine/*.5mc.bam; do
  sample_dir=$(basename "$(dirname "$(dirname "$bam")")")     # e.g. sample_37_JH
  base=$(basename "$bam" .5mc.bam)                            # e.g. blood_sample_...

  out_vcf="${OUT_ROOT}/vcf_dmpk/${sample_dir}"
  out_sorted="${OUT_ROOT}/vcf_sorted_dmpk/${sample_dir}"
  out_bam="${OUT_ROOT}/spanning_dmpk/${sample_dir}"
  out_svg="${OUT_ROOT}/plots/${sample_dir}/DMPK"

  mkdir -p "$out_vcf" "$out_sorted" "$out_bam" "$out_svg"

  echo "[TRGT][DMPK] ${sample_dir} :: ${base}"

  # Genotype
  "$TRGT" genotype \
    --genome "$REF" \
    --genotyper cluster \
    --repeats "$REPEAT" \
    --reads "$bam" \
    --output-prefix "${out_vcf}/trgt_DMPK_${base}" \
    --max-depth 10000 \
    --threads 16 \
    --preset targeted

  # Sort/index VCF and spanning BAM
  bcftools sort -Oz \
    -o "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz" \
    "${out_vcf}/trgt_DMPK_${base}.vcf.gz"
  bcftools index "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz"

  samtools sort -o "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam" \
    "${out_vcf}/trgt_DMPK_${base}.spanning.bam"
  samtools index "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam"

  # ---------- PLOTS WITHOUT METH ----------
  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam" \
    --repeat-id DMPK \
    --image "${out_svg}/allele_nometh_${base}.svg" \
    --plot-type allele

  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam" \
    --repeat-id DMPK \
    --image "${out_svg}/waterfall_nometh_${base}.svg" \
    --plot-type waterfall

  # ---------- PLOTS WITH METH ----------
  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam" \
    --repeat-id DMPK \
    --image "${out_svg}/allele_meth_${base}.svg" \
    --show meth \
    --plot-type allele

  "$TRGT" plot \
    --genome "$REF" \
    --repeats "$REPEAT" \
    --vcf "${out_sorted}/sorted_trgt_DMPK_${base}.vcf.gz" \
    --spanning-reads "${out_bam}/sorted_trgt_DMPK_${base}.spanning.bam" \
    --repeat-id DMPK \
    --image "${out_svg}/waterfall_meth_${base}.svg" \
    --show meth \
    --plot-type waterfall
done