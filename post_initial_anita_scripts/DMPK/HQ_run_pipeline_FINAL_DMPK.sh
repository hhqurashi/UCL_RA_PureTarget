#!/usr/bin/env bash
set -euo pipefail
trap 'echo "[ERROR] line $LINENO: $BASH_COMMAND" >&2' ERR

############################################
# USER TOGGLES
############################################
RUN_STEP1=1  # build allele DB
RUN_STEP2=1  # R extract interruptions
RUN_STEP3=1  # R create custom BED (uses sample-specific motifs)
RUN_STEP4=1  # TRGT plots
RUN_STEP5=1  # R per-allele interruptions
RUN_STEP6=1  # GraphPad tables
RUN_STEP7=1  # SNP phasing

CLEAN_STEP2_OUTPUTS=0  # if 1, wipe step2 outputs in CUSTOM_OUT_DMPK before rerun
CLEAN_CUSTOM=0         # if 1, wipe custom_bed + custom_TRGT_plots before rerun (recommended after changes)

# --- toggle test mode (0 = run all) ---
TEST_MODE=0
TEST_RE='^(sample_38)$'

############################################
# PATHS / CONFIG
############################################
INPUT_DIR=/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data
OUTPUT_DIR=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs

PRJ=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD
TRGT=/home/hqurashi/bin/trgt-v4.0.0-x86_64-unknown-linux-gnu/trgt
REF=${PRJ}/refs/hg38.fa

REPEAT_DMPK=${INPUT_DIR}/trgt_DMPK_repeat_hg38.bed
REPEAT_ID_DMPK=DMPK

TRGT_ROOT=${PRJ}/outputs/trgt
SPANNING_DMPK=${TRGT_ROOT}/spanning_dmpk
VCF_SORTED_DMPK=${TRGT_ROOT}/vcf_sorted_dmpk

ALLELE_DB_ROOT=${TRGT_ROOT}/allele_db
ALLELE_DB_DMPK_DIR=${ALLELE_DB_ROOT}/DMPK
ALLELE_DB_DMPK=${ALLELE_DB_DMPK_DIR}/DMPK_alleles.txt

CUSTOM_OUT_DMPK_ROOT=${PRJ}/outputs/custom_TRGT_DMPK
CUSTOM_OUT_DMPK=${CUSTOM_OUT_DMPK_ROOT}/cluster_targeted

GRAPH_OUT_ROOT=${TRGT_ROOT}/graphpad_reads
GRAPH_OUT_DMPK=${GRAPH_OUT_ROOT}/DMPK

mkdir -p "${ALLELE_DB_DMPK_DIR}" "${CUSTOM_OUT_DMPK}" "${GRAPH_OUT_DMPK}"

# DMPK: ignore first N CAGs as flanking (your case: 2)
FLANK_CAG_DROP_DMPK=2

# If you discover any DMPK samples with no repeat reads, you can add a skip regex here:
skip_regex_dmpk=''  # leave empty by default

# BED settings (you fixed end)
DMPK_CHR="chr19"
DMPK_POS_START=45770204
DMPK_POS_END=45770264

# Custom motif selection (match TCF4 style)
TOP_N_MOTIFS=7

shopt -s nullglob

############################################
# HELPERS
############################################
ts() { date +"%F %T"; }

compute_sample_dir() {
  # mirrors the R logic: drop tokens {blood, cornea, imm, sample, pacbio}
  local sample="$1"
  local IFS='_'
  read -r -a tok <<< "$sample"
  local out=()
  local t
  for t in "${tok[@]}"; do
    case "${t,,}" in
      blood|cornea|imm|sample|pacbio) ;;
      *) out+=("$t") ;;
    esac
  done
  if ((${#out[@]} == 0)); then
    echo "unknown"
  else
    local IFS='_'
    echo "${out[*]}"
  fi
}

trim_to_repeat_from_nplus1_cag() {
  local seq="$1"
  local drop="${2:-2}"
  awk -v s="$seq" -v drop="$drop" 'BEGIN{
    n=0;
    for(i=1;i<=length(s)-2;i++){
      if(substr(s,i,3)=="CAG"){
        n++;
        if(n==drop+1){
          print substr(s,i);
          exit;
        }
      }
    }
    print "";
  }'
}

############################################
# OPTIONAL CLEAN
############################################
if [[ "${CLEAN_CUSTOM}" -eq 1 ]]; then
  echo "[$(ts)] [*] CLEAN_CUSTOM=1 -> removing ${CUSTOM_OUT_DMPK}/custom_bed and ${CUSTOM_OUT_DMPK}/custom_TRGT_plots"
  rm -rf "${CUSTOM_OUT_DMPK}/custom_bed" "${CUSTOM_OUT_DMPK}/custom_TRGT_plots"
fi

############################################
# STEP 1) Build allele DB
############################################
if (( RUN_STEP1 )); then
  echo "[$(ts)] [*] STEP1: Building DMPK allele database from ${SPANNING_DMPK} ..."
  : > "${ALLELE_DB_DMPK}"

  for bam in "${SPANNING_DMPK}"/*/sorted_trgt_DMPK_*.spanning.bam; do
    sample_dir_bn=$(basename "$(dirname "$bam")")
    if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
      continue
    fi

    base=$(basename "$bam" .spanning.bam)

    if [[ -n "$skip_regex_dmpk" && "$bam" =~ $skip_regex_dmpk ]]; then
      echo "  - skip ${base} (skip_regex_dmpk matched)"
      continue
    fi

    sample="${base#sorted_trgt_DMPK_}"
    echo "  - processing ${sample_dir_bn} :: ${sample}"

    for tag in "AL:i:0" "AL:i:1"; do
      tmp_raw=$(mktemp)
      tmp_sorted=$(mktemp)

      samtools view "$bam" \
        | awk -v tag="$tag" -v drop="$FLANK_CAG_DROP_DMPK" '
          function trim_to_nplus1_cag(s, drop,   i,n) {
            n=0
            for(i=1;i<=length(s)-2;i++){
              if(substr(s,i,3)=="CAG"){
                n++
                if(n==drop+1) return substr(s,i)
              }
            }
            return ""
          }
          {
            has=0
            for(i=12;i<=NF;i++){
              if($i==tag){ has=1; break }
            }
            if(!has) next

            seq=$10
            if(match(seq, /CAG.*CAG/)){
              full=substr(seq, RSTART, RLENGTH)
              tract=trim_to_nplus1_cag(full, drop)
              if(tract!="") counts[tract]++
            }
          }
          END{
            for(k in counts) print counts[k], k
          }
        ' > "$tmp_raw" || true

      if [[ ! -s "$tmp_raw" ]]; then
        rm -f "$tmp_raw" "$tmp_sorted"
        continue
      fi

      sort -k1,1nr -k2,2 "$tmp_raw" > "$tmp_sorted"
      rm -f "$tmp_raw"

      mapfile -t unique_sequences < <(awk '{print $2}' "$tmp_sorted")
      mapfile -t read_counts      < <(awk '{print $1}' "$tmp_sorted")
      rm -f "$tmp_sorted"

      [[ ${#unique_sequences[@]} -eq 0 ]] && continue

      column_sequences=$(IFS=, ; echo "${unique_sequences[*]}")
      column_counts=$(IFS=, ; echo "${read_counts[*]}")
      consensus_allele=${unique_sequences[0]}

      printf "%s\t%s\t%s\t%s\t%s\n" \
        "${REPEAT_ID_DMPK}" \
        "$sample" \
        "$consensus_allele" \
        "$column_sequences" \
        "$column_counts" \
        >> "${ALLELE_DB_DMPK}"
    done
  done

  echo "[$(ts)] [OK] STEP1: Wrote ${ALLELE_DB_DMPK}"
fi

############################################
# STEP 2) Extract interruptions (R) + build motif_table (like TCF4)
############################################
if (( RUN_STEP2 )); then
  echo "[$(ts)] [*] STEP2: Running run_pipeline_extract_interruptions.R ..."

  if (( CLEAN_STEP2_OUTPUTS )); then
    echo "[$(ts)] [*] STEP2: CLEAN_STEP2_OUTPUTS=1 -> removing previous outputs under ${CUSTOM_OUT_DMPK}"
    rm -rf \
      "${CUSTOM_OUT_DMPK}/motifs" \
      "${CUSTOM_OUT_DMPK}/motifs_per_sample" \
      "${CUSTOM_OUT_DMPK}/motif_table" \
      "${CUSTOM_OUT_DMPK}/phased_reads"
  fi

  Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/DMPK/run_pipeline_extract_interruptions.R" \
    --input   "${ALLELE_DB_DMPK}" \
    --output  "${CUSTOM_OUT_DMPK}" \
    --bambase "${SPANNING_DMPK}" \
    --genotyper cluster \
    --preset  targeted

  echo "[$(ts)] [OK] STEP2 complete -> ${CUSTOM_OUT_DMPK}"
fi

############################################
# STEP 3) Create custom BED (R) using motif_table + top-N (MATCH TCF4)
############################################
if (( RUN_STEP3 )); then
  echo "[$(ts)] [*] STEP3: Running run_pipeline_create_bed_file.R (sample-specific motifs) ..."

  Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/DMPK/run_pipeline_create_bed_file.R" \
    --input-dir   "${CUSTOM_OUT_DMPK}/motifs_per_sample" \
    --output-dir  "${CUSTOM_OUT_DMPK}/custom_bed" \
    --chr         "${DMPK_CHR}" \
    --pos-start   "${DMPK_POS_START}" \
    --pos-end     "${DMPK_POS_END}" \
    --id          "${REPEAT_ID_DMPK}" \
    --main-motifs "CAG" \
    --motif-table "${CUSTOM_OUT_DMPK}/motif_table/all_samples_motif_table.csv" \
    --top-n       "${TOP_N_MOTIFS}"

  echo "[$(ts)] [OK] STEP3 complete -> ${CUSTOM_OUT_DMPK}/custom_bed"
fi

############################################
# STEP 4) Regenerate TRGT plots (deterministic BED path)
############################################
if (( RUN_STEP4 )); then
  echo "[$(ts)] [*] STEP4: Regenerating TRGT plots using sample-specific motif BEDs ..."

  CUSTOM_PLOT_DIR_DMPK="${CUSTOM_OUT_DMPK}/custom_TRGT_plots"
  mkdir -p "${CUSTOM_PLOT_DIR_DMPK}"

  for bam in "${SPANNING_DMPK}"/*/sorted_trgt_DMPK_*.spanning.bam; do
    sample_dir_bn=$(basename "$(dirname "$bam")")
    if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
      continue
    fi

    base=$(basename "$bam" .spanning.bam)
    if [[ -n "$skip_regex_dmpk" && "$bam" =~ $skip_regex_dmpk ]]; then
      echo "  - skip ${base} (skip_regex_dmpk matched)"
      continue
    fi

    sample="${base#sorted_trgt_DMPK_}"
    sample_dir=$(compute_sample_dir "$sample")

    vcf="${VCF_SORTED_DMPK}/${sample_dir_bn}/${base%.spanning.bam}.vcf.gz"
    if [[ ! -f "${vcf}" ]]; then
      echo "  ! missing VCF for ${base} at ${vcf}, skipping"
      continue
    fi

    REPEAT_BED="${CUSTOM_OUT_DMPK}/custom_bed/${sample_dir}/${sample}_trgt.bed"
    if [[ ! -f "${REPEAT_BED}" ]]; then
      echo "  ! missing custom BED for ${sample} at ${REPEAT_BED}, skipping plots"
      continue
    fi

    out_dir="${CUSTOM_PLOT_DIR_DMPK}/${sample_dir_bn}"
    mkdir -p "${out_dir}"

    echo "  - plotting ${sample} (dir ${sample_dir_bn}) using ${REPEAT_BED}"

    "${TRGT}" plot \
      --genome "${REF}" \
      --repeats "${REPEAT_BED}" \
      --vcf "${vcf}" \
      --spanning-reads "${bam}" \
      --repeat-id "${REPEAT_ID_DMPK}" \
      --image "${out_dir}/allele_DMPK_${sample}.svg" \
      --plot-type allele

    "${TRGT}" plot \
      --genome "${REF}" \
      --repeats "${REPEAT_BED}" \
      --vcf "${vcf}" \
      --spanning-reads "${bam}" \
      --repeat-id "${REPEAT_ID_DMPK}" \
      --image "${out_dir}/waterfall_DMPK_${sample}.svg" \
      --plot-type waterfall
  done

  echo "[$(ts)] [OK] STEP4 complete -> ${CUSTOM_PLOT_DIR_DMPK}"
fi

############################################
# STEP 5) Per-allele interruptions (R)
############################################
if (( RUN_STEP5 )); then
  echo "[$(ts)] [*] STEP5: Running run_pipeline_per_allele_extract_interruptions.R ..."

  Rscript --vanilla "${PRJ}/scripts/post_initial_anita_scripts/DMPK/run_pipeline_per_allele_extract_interruptions.R" \
    --input   "${ALLELE_DB_DMPK}" \
    --output  "${CUSTOM_OUT_DMPK}/per_allele" \
    --bambase "${SPANNING_DMPK}" \
    --genotyper cluster \
    --preset  targeted

  echo "[$(ts)] [OK] STEP5 complete -> ${CUSTOM_OUT_DMPK}/per_allele"
fi

############################################
# STEP 6) GraphPad TRGT read tables
############################################
if (( RUN_STEP6 )); then
  echo "[$(ts)] [*] STEP6: Generating GraphPad TRGT read tables ..."

  for bam in "${SPANNING_DMPK}"/*/sorted_trgt_DMPK_*.spanning.bam; do
    sample_dir_bn=$(basename "$(dirname "$bam")")
    if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir_bn" =~ $TEST_RE ]]; then
      continue
    fi

    base=$(basename "$bam" .spanning.bam)
    if [[ -n "$skip_regex_dmpk" && "$bam" =~ $skip_regex_dmpk ]]; then
      echo "  - skip ${base} (skip_regex_dmpk matched)"
      continue
    fi

    sample="${base#sorted_trgt_DMPK_}"
    short_sample="${sample#cornea_}"
    short_sample="${short_sample#blood_}"

    out_dir="${GRAPH_OUT_DMPK}/${sample}"
    mkdir -p "$out_dir"

    out_txt="${out_dir}/TRGT_reads_DMPK_${short_sample}.txt"
    echo -e "read_ID\tphase\tallele\tCAG_repeat\tinterruption" > "$out_txt"

    samtools view "$bam" | awk -v OFS='\t' -v drop_cag="${FLANK_CAG_DROP_DMPK}" '
      function trim_to_nplus1_cag(s, drop,   i,n) {
        n=0
        for(i=1;i<=length(s)-2;i++){
          if(substr(s,i,3)=="CAG"){
            n++
            if(n==drop+1) return substr(s,i)
          }
        }
        return ""
      }
      {
        qname=$1; seq=$10; phase=""; read_id=qname
        split(qname, a, "/"); if (length(a) >= 2) read_id=a[2]

        for (i=12;i<=NF;i++) {
          if ($i ~ /^AL:i:/) { split($i,b,":"); phase=b[3]; break }
        }

        if (seq ~ /CAG.*CAG/) {
          full = substr(seq, match(seq,/CAG.*CAG/), RLENGTH)
          tract = trim_to_nplus1_cag(full, drop_cag)
          if (tract != "") {
            tmp = tract
            n = gsub(/CAG/, "", tmp)

            intr = tract
            gsub(/CAG/, ":", intr)
            gsub(/^:+/, "", intr)
            gsub(/:+$/, "", intr)
            gsub(/:+/, ":", intr)

            print read_id, phase, tract, n, intr
          }
        }
      }' >> "$out_txt"
  done

  echo "[$(ts)] [OK] STEP6 complete -> ${GRAPH_OUT_DMPK}"
fi

############################################
# STEP 7) OPTIONAL SNP PHASING
# FIX: clean_phased now filters OUT reads with interruptions (pure CAG only)
############################################
if (( RUN_STEP7 )); then
  echo "[$(ts)] [*] STEP7: SNP-phasing DMPK ..."

  ALL_SNP_DMPK=(45770204 45770210 45770216 45770222)
  BASE_CHR_DMPK="chr19"

  EXCLUDE_DMPK=("pacbio_1" "pacbio_2" "pacbio_3" "pacbio_4" "sample_10")
  MAPPED_BASE=${OUTPUT_DIR}/mapped_bam

  PHASING_ROOT_DMPK=${OUTPUT_DIR}/Phasing_DMPK
  TRGT_COMB_ROOT_DMPK=${OUTPUT_DIR}/TRGTv4.0_combinations/cluster_targeted_DMPK

  for bam in "$MAPPED_BASE"/*/*.bam; do
    sample_dir=$(basename "$(dirname "$bam")")
    if [[ "${TEST_MODE}" -eq 1 ]] && [[ ! "$sample_dir" =~ $TEST_RE ]]; then
      continue
    fi
    if [[ " ${EXCLUDE_DMPK[*]} " =~ " ${sample_dir} " ]]; then
      echo "[SNP-phase DMPK] skip ${sample_dir} (excluded)"
      continue
    fi

    mapped_base=$(basename "$bam" .bam)
    sample_name=${mapped_base#mapped_}
    trgt_sample_name=${mapped_base#mapped_}

    echo "[SNP-phase DMPK] ${sample_name} :: ${sample_dir}"

    mkdir -p "${PHASING_ROOT_DMPK}/${sample_dir}"/{temporary_bam,read_ID,base,genotype,repeat_genotype,phased_reads}

    for SNP in "${ALL_SNP_DMPK[@]}"; do
      base_pos1=$((SNP-1))
      base_pos2=$((SNP+1))
      base_range="${BASE_CHR_DMPK}:${base_pos1}-${base_pos2}"

      samtools view "$bam" "$base_range" -b \
        -o "${PHASING_ROOT_DMPK}/${sample_dir}/temporary_bam/${BASE_CHR_DMPK}_${SNP}_${sample_name}.bam"
      samtools index "${PHASING_ROOT_DMPK}/${sample_dir}/temporary_bam/${BASE_CHR_DMPK}_${SNP}_${sample_name}.bam"

      samtools view "${PHASING_ROOT_DMPK}/${sample_dir}/temporary_bam/${BASE_CHR_DMPK}_${SNP}_${sample_name}.bam" \
        "${BASE_CHR_DMPK}:${SNP}" \
        | grep -o '/[0-9]*/ccs' | grep -o '[0-9]*' \
        > "${PHASING_ROOT_DMPK}/${sample_dir}/read_ID/${BASE_CHR_DMPK}_${SNP}_${sample_name}_read_ID.txt" || true

      samtools tview -p "${BASE_CHR_DMPK}:${SNP}" -d T \
        "${PHASING_ROOT_DMPK}/${sample_dir}/temporary_bam/${BASE_CHR_DMPK}_${SNP}_${sample_name}.bam" \
        | grep -o '^.' | tail -n+4 \
        > "${PHASING_ROOT_DMPK}/${sample_dir}/base/${BASE_CHR_DMPK}_${SNP}_${sample_name}.base.txt" || true

      paste -d "," \
        "${PHASING_ROOT_DMPK}/${sample_dir}/read_ID/${BASE_CHR_DMPK}_${SNP}_${sample_name}_read_ID.txt" \
        "${PHASING_ROOT_DMPK}/${sample_dir}/base/${BASE_CHR_DMPK}_${SNP}_${sample_name}.base.txt" \
        > "${PHASING_ROOT_DMPK}/${sample_dir}/genotype/${BASE_CHR_DMPK}_${SNP}_${sample_name}.csv"

      trgt_bam_path=$(find "${SPANNING_DMPK}" -type f -name "sorted_trgt_DMPK_${trgt_sample_name}.spanning.bam" -print -quit || true)
      if [[ -z "${trgt_bam_path}" ]]; then
        echo "  ! no DMPK TRGT spanning bam for ${trgt_sample_name}; skipping SNP ${SNP}"
        continue
      fi

      out_dir="${TRGT_COMB_ROOT_DMPK}/SNP_phased_TRGTv4.0_cluster_targeted/${sample_dir}"
      mkdir -p "${out_dir}"

      out_csv="${out_dir}/phased_${BASE_CHR_DMPK}_${SNP}_${trgt_sample_name}.csv"
      : > "${out_csv}"

      while IFS= read -r line; do
        read_ID=$(echo "${line}" | cut -d, -f1)
        base=$(echo    "${line}" | cut -d, -f2)
        [[ -z "${read_ID}" || -z "${base}" ]] && continue

        allele_full=$(samtools view "${trgt_bam_path}" \
          | grep "/${read_ID}/" \
          | grep -o 'CAG.*CAG' \
          | head -n1 || true)
        [[ -z "${allele_full}" ]] && continue

        allele=$(trim_to_repeat_from_nplus1_cag "${allele_full}" "${FLANK_CAG_DROP_DMPK}")
        [[ -z "${allele}" ]] && continue

        CAG_repeat=$(grep -o "CAG" <<< "${allele}" | wc -l)
        interruption=$(sed 's/CAG/:/g; s/^:*//; s/:*$//; s/:*:/:/g' <<< "${allele}")

        echo "${read_ID},${base},${allele},${CAG_repeat},${interruption}" \
          >> "${out_csv}"
      done < "${PHASING_ROOT_DMPK}/${sample_dir}/genotype/${BASE_CHR_DMPK}_${SNP}_${sample_name}.csv"

      # CLEAN: keep only reads with repeats AND NO interruptions (i.e. interruption column empty)
      if [[ -s "${out_csv}" ]]; then
        awk -F, '($4 != 0) && ($5 == "")' "${out_csv}" \
          > "${out_dir}/clean_phased_${BASE_CHR_DMPK}_${SNP}_${trgt_sample_name}.csv" || true
      fi
    done
  done

  echo "[$(ts)] [OK] STEP7 complete"
fi

echo "[$(ts)] [DONE] All selected DMPK stages finished."