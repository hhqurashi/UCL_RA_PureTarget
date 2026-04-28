#!/usr/bin/env bash
set -euo pipefail
trap 'echo "[ERROR] line $LINENO: $BASH_COMMAND" >&2' ERR

INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
OUTPUT_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs

# --- toggle test mode (0 = run all) ---
TEST_MODE=0
TEST_RE='^(sample_38|sample_39|pacbio_1)$'

PRJ=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt
REF=${PRJ}/refs/hg38.fa

REPEAT_ID=TCF4
REPEAT=${INPUT_DIR}/trgt_TCF4_CTC_repeat_hg38.bed

TRGT_ROOT=${PRJ}/outputs/trgt
SPANNING=${TRGT_ROOT}/spanning
VCF_SORTED=${TRGT_ROOT}/vcf_sorted

ALLELE_DB=${TRGT_ROOT}/allele_db
CUSTOM_OUT=${PRJ}/outputs/custom_TRGT/cluster_targeted
GRAPH_OUT=${TRGT_ROOT}/graphpad_reads
mkdir -p "${ALLELE_DB}" "${CUSTOM_OUT}" "${GRAPH_OUT}"

# OPTIONAL: clean old outputs to avoid stale/duplicate BEDs being picked up
CLEAN_CUSTOM=0
if [[ "${CLEAN_CUSTOM}" -eq 1 ]]; then
  rm -rf "${CUSTOM_OUT}/custom_bed" "${CUSTOM_OUT}/custom_TRGT_plots"
fi

echo "[*] Building allele database from ${SPANNING} ..."
: > "${ALLELE_DB}/FECD_alleles.txt"
skip_regex='sorted_trgt_cornea_sample_40\.spanning\.bam$'

shopt -s nullglob
for bam in "${SPANNING}"/*/sorted_trgt_*.spanning.bam; do
  sample_dir_bn=$(basename "$(dirname "$bam")")
  if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
    continue
  fi

  base=$(basename "$bam" .spanning.bam)
  [[ "$bam" =~ $skip_regex ]] && { echo "  - skip ${base} (no TCF4 reads)"; continue; }

  sample="${base#sorted_trgt_}"

  for tag in "AL:i:0" "AL:i:1"; do
    all_alleles=$(samtools view "$bam" | grep "$tag" | awk '{print $10}' | grep -o 'CAG.*CAG' || true)

    declare -A seq_counts=()
    while IFS= read -r seq; do
      [[ -n "$seq" ]] && seq_counts["$seq"]=$(( ${seq_counts["$seq"]:-0} + 1 ))
    done <<< "${all_alleles}"

    [[ ${#seq_counts[@]} -eq 0 ]] && continue

    tmp=$(mktemp)
    for seq in "${!seq_counts[@]}"; do
      echo "${seq_counts[$seq]} $seq"
    done | sort -k1,1nr -k2,2 > "$tmp"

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

echo "[*] Running Script 4 (run_pipeline_extract_interruptions.R) ..."
Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/run_pipeline_extract_interruptions.R" \
  --input   "${ALLELE_DB}/FECD_alleles.txt" \
  --output  "${CUSTOM_OUT}" \
  --bambase "${SPANNING}" \
  --genotyper cluster \
  --preset  targeted
echo "[OK] Script 4 complete -> ${CUSTOM_OUT}"

echo "[*] Running Script 3 (run_pipeline_create_bed_file.R) ..."
Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/run_pipeline_create_bed_file.R" \
  --input-dir  "${CUSTOM_OUT}/motifs_per_sample" \
  --output-dir "${CUSTOM_OUT}/custom_bed" \
  --chr "chr18" \
  --pos-start 55586116 \
  --pos-end   55586227 \
  --id "TCF4" \
  --main-motifs "CAG" \
  --motif-table "${CUSTOM_OUT}/motif_table/all_samples_motif_table.csv" \
  --top-n 7
echo "[OK] Script 3 complete -> ${CUSTOM_OUT}/custom_bed"

############################################
# regenerate TRGT plots with sample-specific BED
############################################
echo "[*] Regenerating TRGT allele/waterfall plots using sample-specific custom BEDs ..."

CUSTOM_PLOT_DIR="${CUSTOM_OUT}/custom_TRGT_plots"
mkdir -p "${CUSTOM_PLOT_DIR}"

for bam in "${SPANNING}"/*/sorted_trgt_*.spanning.bam; do
  sample_dir_bn=$(basename "$(dirname "$bam")")
  if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
    continue
  fi

  base=$(basename "$bam" .spanning.bam)
  [[ "$bam" =~ $skip_regex ]] && { echo "  - skip ${base} (no TCF4 reads)"; continue; }

  sample="${base#sorted_trgt_}"

  vcf="${VCF_SORTED}/${sample_dir_bn}/${base%.spanning.bam}.vcf.gz"
  if [[ ! -f "${vcf}" ]]; then
    echo "  ! missing VCF for ${base} at ${vcf}, skipping"
    continue
  fi

  # --- STRICT: pick exactly one BED for this sample ---
  mapfile -t beds < <(find "${CUSTOM_OUT}/custom_bed" -type f -name "${sample}_trgt.bed" 2>/dev/null || true)

  if (( ${#beds[@]} == 0 )); then
    echo "  ! no custom BED found for sample=${sample} (expected ${sample}_trgt.bed); skipping"
    continue
  fi
  if (( ${#beds[@]} > 1 )); then
    echo "  ! multiple BEDs found for sample=${sample}. This will break legend correctness."
    printf "    %s\n" "${beds[@]}"
    exit 1
  fi

  REPEAT_BED="${beds[0]}"

  out_dir="${CUSTOM_PLOT_DIR}/${sample_dir_bn}"
  mkdir -p "${out_dir}"

  echo "  - plotting ${sample} (dir ${sample_dir_bn}) using ${REPEAT_BED}"

  "${TRGT}" plot \
    --genome "${REF}" \
    --repeats "${REPEAT_BED}" \
    --vcf "${vcf}" \
    --spanning-reads "${bam}" \
    --repeat-id "${REPEAT_ID}" \
    --image "${out_dir}/allele_${sample}.svg" \
    --plot-type allele

  "${TRGT}" plot \
    --genome "${REF}" \
    --repeats "${REPEAT_BED}" \
    --vcf "${vcf}" \
    --spanning-reads "${bam}" \
    --repeat-id "${REPEAT_ID}" \
    --image "${out_dir}/waterfall_${sample}.svg" \
    --plot-type waterfall
done

echo "[OK] Motif-coloured TRGT plots -> ${CUSTOM_PLOT_DIR}"
############################################

echo "[*] Running Script 5 (run_pipeline_per_allele_extract_interruptions.R) ..."
Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/run_pipeline_per_allele_extract_interruptions.R" \
  --input   "${ALLELE_DB}/FECD_alleles.txt" \
  --output  "${CUSTOM_OUT}/per_allele" \
  --bambase "${SPANNING}" \
  --genotyper cluster \
  --preset  targeted
echo "[OK] Script 5 complete -> ${CUSTOM_OUT}/per_allele"

echo "[*] Generating TRGT read tables for GraphPad ..."

for bam in "${SPANNING}"/*/sorted_trgt_*.spanning.bam; do
  sample_dir_bn=$(basename "$(dirname "$bam")")
  if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
    continue
  fi

  base=$(basename "$bam" .spanning.bam)
  [[ "$bam" =~ $skip_regex ]] && { echo "  - skip ${base} (no TCF4 reads)"; continue; }

  sample="${base#sorted_trgt_}"
  short_sample="${sample#cornea_}"

  vcf="${VCF_SORTED}/${sample_dir_bn}/${base%.spanning.bam}.vcf.gz"
  [[ -f "$vcf" ]] || echo "  ! missing VCF in VCF_SORTED for $base, continuing"

  out_dir="${GRAPH_OUT}/${sample}"
  mkdir -p "$out_dir"
  out_txt="${out_dir}/TRGT_reads_${short_sample}.txt"
  echo -e "read_ID\tphase\tallele\tCAG_repeat\tinterruption" > "$out_txt"

  samtools view "$bam" | awk -v OFS='\t' '
    {
      qname=$1; seq=$10; phase=""; read_id=qname;
      split(qname, a, "/"); if (length(a) >= 2) read_id=a[2];
      for (i=12; i<=NF; i++) if ($i ~ /^AL:i:/) { split($i,b,":"); phase=b[3]; break; }
      if (seq ~ /CAG.*CAG/) {
        allele_seq=substr(seq, match(seq,/CAG.*CAG/), RLENGTH);
        n=gsub(/CAG/,"",allele_seq);
        intr=allele_seq;
        gsub(/CAG/,":",intr);
        gsub(/^:+/,"",intr);
        gsub(/:+$/,"",intr);
        gsub(/:+/,":",intr);
        print read_id, phase, allele_seq, n, intr;
      }
    }' >> "$out_txt"
done
echo "[OK] GraphPad TRGT read tables -> ${GRAPH_OUT}"

# (rest of your SNP block unchanged)
ALL_SNP=(55587510 55586850 55586797 55585658 55585157 55585054 55586153)
EXCLUDE=("pacbio_1" "pacbio_2" "pacbio_3" "pacbio_4" "sample_10")
MAPPED_BASE=${OUTPUT_DIR}/mapped_bam

for bam in "$MAPPED_BASE"/*/*.bam; do
  sample_dir=$(basename "$(dirname "$bam")")
  if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir" =~ $TEST_RE ]]; then
    continue
  fi
  if [[ " ${EXCLUDE[*]} " =~ " ${sample_dir} " ]]; then
    echo "[SNP-phase] skip ${sample_dir} (excluded)"
    continue
  fi

  mapped_base=$(basename "$bam" .bam)
  sample_name=${mapped_base#mapped_}
  trgt_sample_name=${mapped_base#mapped_}

  echo "[SNP-phase] ${sample_name} :: ${sample_dir}"

  mkdir -p "${OUTPUT_DIR}/Phasing/${sample_dir}"/{temporary_bam,read_ID,base,genotype,repeat_genotype,phased_reads}

  for SNP in "${ALL_SNP[@]}"; do
    base_pos1=$((SNP-1))
    base_pos2=$((SNP+1))
    base_range="chr18:${base_pos1}-${base_pos2}"

    samtools view "$bam" "$base_range" -b -o "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam"
    samtools index "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam"

    samtools view "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam" "chr18:${SNP}" \
      | grep -o '/[0-9]*/ccs' | grep -o '[0-9]*' \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt" || true

    samtools tview -p "chr18:${SNP}" -d T "${OUTPUT_DIR}/Phasing/${sample_dir}/temporary_bam/chr18_${SNP}_${sample_name}.bam" \
      | grep -o '^.' | tail -n+4 \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt" || true

    paste -d "," \
      "${OUTPUT_DIR}/Phasing/${sample_dir}/read_ID/chr18_${SNP}_${sample_name}_read_ID.txt" \
      "${OUTPUT_DIR}/Phasing/${sample_dir}/base/chr18_${SNP}_${sample_name}.base.txt" \
      > "${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv"

    trgt_bam_path=$(find "${SPANNING}" -type f -name "sorted_trgt_${trgt_sample_name}.spanning.bam" -print -quit || true)
    if [[ -z "${trgt_bam_path}" ]]; then
      echo "  ! no TRGT spanning bam for ${trgt_sample_name}; skipping SNP ${SNP}"
      continue
    fi

    out_dir="${OUTPUT_DIR}/TRGTv4.0_combinations/cluster_targeted/SNP_phased_TRGTv4.0_cluster_targeted/${sample_dir}"
    mkdir -p "${out_dir}"

    while IFS= read -r line; do
      read_ID=$(echo "${line}" | cut -d, -f1)
      base=$(echo    "${line}" | cut -d, -f2)
      [[ -z "${read_ID}" || -z "${base}" ]] && continue

      allele=$(samtools view "${trgt_bam_path}" | grep "/${read_ID}/" | grep -o 'CAG.*CAG' | head -n1 || true)
      [[ -z "${allele}" ]] && continue

      CAG_repeat=$(echo "${allele}" | grep -o "CAG" | wc -l)
      interruption=$(echo "${allele}" | sed 's/CAG/:/g' | sed 's/^:*//;s/:*$//;s/:*:/:/g')

      echo "${read_ID},${base},${allele},${CAG_repeat},${interruption}" \
        >> "${out_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv"
    done < "${OUTPUT_DIR}/Phasing/${sample_dir}/genotype/chr18_${SNP}_${sample_name}.csv"

    if [[ -f "${out_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv" ]]; then
      awk -F, '$4 != 0' "${out_dir}/phased_chr18_${SNP}_${trgt_sample_name}.csv" \
        > "${out_dir}/clean_phased_chr18_${SNP}_${trgt_sample_name}.csv" || true
    fi
  done
done

echo "[DONE] All stages finished."