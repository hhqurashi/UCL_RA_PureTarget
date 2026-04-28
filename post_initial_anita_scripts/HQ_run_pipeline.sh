#!/usr/bin/env bash
set -euo pipefail

INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
# OUTPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data
# using the extract hifi output
OUTPUT_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/results

REPEAT=${INPUT_DIR}/trgt_TCF4_repeat_hg38.bed
REPEAT_ID=TCF4
REF=${INPUT_DIR}/hg38.fa

# Project + TRGT v4 outputs that you already produced
PRJ=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt
REF=${PRJ}/refs/hg38.fa                     # you used this earlier
REPEAT=${INPUT_DIR}/trgt_TCF4_CTC_repeat_hg38.bed  # CTC version you used

TRGT_ROOT=${PRJ}/results/trgt               # contains vcf/, vcf_sorted/, spanning/, plots/
SPANNING=${TRGT_ROOT}/spanning
VCF_SORTED=${TRGT_ROOT}/vcf_sorted

# Downstream outputs
ALLELE_DB=${TRGT_ROOT}/allele_db
CUSTOM_OUT=${PRJ}/results/custom_TRGT/size_wgs
GRAPH_OUT=${PRJ}/results/trgt/graphpad_reads
mkdir -p "${ALLELE_DB}" "${CUSTOM_OUT}" "${GRAPH_OUT}"

# We keep 'combinations' for the SNP-phasing block; use single combo matching your run
combinations=("size wgs")

# ===================== 1) ALLELE DATABASE (FECD_alleles.txt) =====================
echo "[*] Building allele database from ${SPANNING} ..."
: > "${ALLELE_DB}/FECD_alleles.txt"   # truncate/create

# Skip sample_40 cornea (no TCF4 reads)
skip_regex='sorted_trgt_cornea_sample_40\.spanning\.bam$'

shopt -s nullglob
for bam in "${SPANNING}"/*/sorted_trgt_*.spanning.bam; do
  base=$(basename "$bam" .spanning.bam)           # e.g. sorted_trgt_cornea_sample_15
  [[ "$bam" =~ $skip_regex ]] && { echo "  - skip ${base} (no TCF4 reads)"; continue; }

  sample="${base#sorted_trgt_}"                   # e.g. cornea_sample_15
  # count sequences per allele tag (AL:i:0 / AL:i:1)
  for tag in "AL:i:0" "AL:i:1"; do
    all_alleles=$(samtools view "$bam" | grep "$tag" | awk '{print $10}' | grep -o 'CAG.*CAG' || true)

    # tally unique sequences
    declare -A seq_counts=()
    while IFS= read -r seq; do
      [[ -n "$seq" ]] && seq_counts["$seq"]=$(( ${seq_counts["$seq"]:-0} + 1 ))
    done <<< "$all_alleles"

    [[ ${#seq_counts[@]} -eq 0 ]] && continue

    tmp=$(mktemp)
    for seq in "${!seq_counts[@]}"; do echo "${seq_counts[$seq]} $seq"; done | sort -k1,1nr -k2,2 > "$tmp"
    mapfile -t unique_sequences < <(awk '{print $2}' "$tmp")
    mapfile -t read_counts      < <(awk '{print $1}' "$tmp")
    rm -f "$tmp"

    column_sequences=$(IFS=, ; echo "${unique_sequences[*]}")
    column_counts=$(IFS=, ; echo "${read_counts[*]}")
    consensus_allele=${unique_sequences[0]}

    printf "TCF4\t%s\t%s\t%s\t%s\n" \
      "$sample" "$consensus_allele" "$column_sequences" "$column_counts" \
      >> "${ALLELE_DB}/FECD_alleles.txt"
  done
done
echo "[OK] Wrote ${ALLELE_DB}/FECD_alleles.txt"


# ===================== 2) R SCRIPT: extract interruptions (Script 4) =====================
echo "[*] Running Script 4 (run_pipeline_extract_interruptions.R) ..."
Rscript --vanilla /media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/scripts/post_initial_anita_scripts/run_pipeline_extract_interruptions.R \
  --input   "${ALLELE_DB}/FECD_alleles.txt" \
  --output  "${CUSTOM_OUT}" \
  --bambase "${SPANNING}" \
  --genotyper size \
  --preset  wgs
echo "[OK] Script 4 complete -> ${CUSTOM_OUT}"



# ===================== 3) R SCRIPT: custom BEDs (Script 3) =====================
echo "[*] Running Script 3 (run_pipeline_create_bed_file.R) ..."
Rscript --vanilla /media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/scripts/post_initial_anita_scripts/run_pipeline_create_bed_file.R \
  --input-dir  "${CUSTOM_OUT}/motifs_per_sample" \
  --output-dir "${CUSTOM_OUT}/custom_bed" \
  --chr "chr18" --pos-start 55586116 --pos-end 55586227 \
  --id "TCF4"  --main-motifs "CAG,CGG,CAGCGG,GAG"
echo "[OK] Script 3 complete -> ${CUSTOM_OUT}/custom_bed"


# ===================== 4) R SCRIPT: per-allele tables (Script 5, optional) =====================
echo "[*] Running Script 5 (run_pipeline_per_allele_extract_interruptions.R) ..."
Rscript --vanilla /media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/scripts/post_initial_anita_scripts/run_pipeline_per_allele_extract_interruptions.R \
  --input   "${ALLELE_DB}/FECD_alleles.txt" \
  --output  "${CUSTOM_OUT}/per_allele" \
  --bambase "${SPANNING}" \
  --genotyper size \
  --preset  wgs
echo "[OK] Script 5 complete -> ${CUSTOM_OUT}/per_allele"


# ===================== 5) TRGT read tables for GraphPad =====================
echo "[*] Generating TRGT read tables for GraphPad ..."
shopt -s nullglob
for bam in "${SPANNING}"/*/sorted_trgt_*.spanning.bam; do
  base=$(basename "$bam" .spanning.bam)          # sorted_trgt_cornea_sample_XX
  [[ "$bam" =~ $skip_regex ]] && { echo "  - skip ${base} (no TCF4 reads)"; continue; }

  sample="${base#sorted_trgt_}"                  # cornea_sample_XX or blood_sample_YY
  short_sample="${sample#cornea_}"               # drop cornea_ prefix for filenames

  # matching VCF alongside
  sample_dir_bn=$(basename "$(dirname "$bam")")            # e.g. blood_sample_11_EC_22606_PB_Oct
  vcf="${VCF_SORTED}/${sample_dir_bn}/${base%.spanning.bam}.vcf.gz"
  [[ -f "$vcf" ]] || echo "  ! missing VCF in VCF_SORTED for $base, continuing"

  out_dir="${GRAPH_OUT}/${sample}"
  mkdir -p "$out_dir"
  out_txt="${out_dir}/TRGT_reads_${short_sample}.txt"
  echo -e "read_ID\tphase\tallele\tCAG_repeat\tinterruption" > "$out_txt"

  # note: this scans all reads; we only keep reads with a CAG block
  samtools view "$bam" | awk -v OFS='\t' '
    {
      qname=$1; seq=$10; phase=""; read_id=qname;
      # PacBio CCS names like .../12345/ccs -> pull the numeric id if present
      split(qname, a, "/"); if (length(a) >= 2) read_id=a[2];
      for (i=12; i<=NF; i++) if ($i ~ /^AL:i:/) { split($i,b,":"); phase=b[3]; break; }
      if (seq ~ /CAG.*CAG/) {
        allele=seq; n=gsub(/CAG/,"",allele);        # gsub returns count
        # rebuild clean fields
        print read_id, phase, substr(seq, match(seq,/CAG.*CAG/), RLENGTH), n, gensub(/(^:+|:+$)/,"","g",gensub(/CAG/,":","g",substr(seq, match(seq,/CAG.*CAG/), RLENGTH)));
      }
    }' >> "$out_txt"
done
echo "[OK] GraphPad TRGT read tables -> ${GRAPH_OUT}"



# ===================== 6) SNP-based phasing (produces Christina-style CSVs) =====================
# This block still uses Anita's mapped BAMs under ${OUTPUT_DIR}/mapped_bam/,
# but now pulls the TRGT spanning BAM from your ${SPANNING} (v4 outputs).
ALL_SNP=(55587510 55586850 55586797 55585658 55585157 55585054 55586153)
EXCLUDE=("pacbio_1_Control" "pacbio_2_Control" "pacbio_3_Control" "pacbio_4_Control" "sample_10")

MAPPED_BASE=${OUTPUT_DIR}/mapped_bam

for bam in "$MAPPED_BASE"/*/*.bam; do
  mapped_base=$(basename "$bam" .bam)            # e.g. mapped_cornea_sample_38
  trgt_sample_name=${mapped_base#mapped_}        # -> cornea_sample_38
  sample_name=${mapped_base#mapped_}             # keep a clean label too
  sample_dir=$(basename "$(dirname "$bam")")     # e.g. sample_38

  echo "[SNP-phase] ${sample_name} :: ${sample_dir}"

  echo "[SNP-phase] ${sample_name} :: ${sample_dir}"
  if [[ " ${EXCLUDE[*]} " =~ " ${sample_dir} " ]]; then
    echo "  - excluded"; continue
  fi

  mkdir -p "${OUTPUT_DIR}/Phasing/${sample_dir}"/{temporary_bam,read_ID,base,genotype,repeat_genotype,phased_reads}

  for SNP in "${ALL_SNP[@]}"; do
    base_pos1=$((SNP-1))
    base_pos2=$((SNP+1))
    base_range="chr18:${base_pos1}-${base_pos2}"

    samtools view "$bam" "$base_range" -b -o "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam"
    samtools index "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam"

    samtools view "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam" "chr18:${SNP}" \
      | grep -o '/[0-9]*/ccs' | grep -o '[0-9]*' \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt"

    samtools tview -p "chr18:${SNP}" -d T "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam" \
      | grep -o '^.' | tail -n+4 \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt"

    paste -d "," \
      "${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt" \
      "${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt" \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv"

    # locate your TRGT v4 spanning BAM for this sample name
    trgt_bam_path=$(find "${SPANNING}" -type f -name "sorted_trgt_${trgt_sample_name}.spanning.bam" -print -quit || true)
    [[ -z "${trgt_bam_path}" ]] && { echo "  ! no TRGT spanning bam for ${trgt_sample_name}; skipping SNP ${SNP}"; continue; }

    out_dir="${OUTPUT_DIR}/TRGTv3.0_combinations/size_wgs/SNP_phased_TRGTv3.0_size_wgs/${sample_dir}"
    mkdir -p "${out_dir}"

    while IFS= read -r line; do
      read_ID=$(echo "${line}" | cut -d, -f1)
      base=$(echo    "${line}" | cut -d, -f2)
      allele=$(samtools view "${trgt_bam_path}" | grep "/${read_ID}/" | grep -o 'CAG.*CAG' | head -n1)
      if [[ -z "${allele}" ]]; then continue; fi
      CAG_repeat=$(echo "${allele}" | grep -o "CAG" | wc -l)
      interruption=$(echo "${allele}" | sed 's/CAG/:/g' | sed 's/^:*//;s/:*$//;s/:*:/:/g')
      echo "${read_ID},${base},${allele},${CAG_repeat},${interruption}" >> "${out_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv"
      awk -F, '$4 != 0' "${out_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv" > "${out_dir}/clean_phased_chr18_${SNP}_${trgt_sample_name}.csv"
    done < "${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv"
  done
done

echo "[DONE] All stages finished."