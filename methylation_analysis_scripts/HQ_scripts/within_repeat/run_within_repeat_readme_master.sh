#!/usr/bin/env bash
set -euo pipefail
trap 'echo "[ERROR] line $LINENO: $BASH_COMMAND" >&2' ERR

if [[ $# -lt 2 ]]; then
  echo "Usage: bash run_within_repeat_readme_master.sh <manifest.csv> <TISSUE> [project_root] [bbduk_cmd]"
  exit 1
fi

MANIFEST=$1
TISSUE=$2
PRJ=${3:-/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD}
BBDUK_CMD=${4:-bbduk.sh}

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
tissue_lc=$(echo "${TISSUE}" | tr '[:upper:]' '[:lower:]')

mkdir -p \
  "${PRJ}/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq" \
  "${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${tissue_lc}" \
  "${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/${tissue_lc}_phased/per-sample" \
  "${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_exp${TISSUE}" \
  "${PRJ}/output/methylation_plots/line_graphs/within_repeat"

echo "[1/5] Extracting per-read methylation information with fiberseq..."
bash "${SCRIPT_DIR}/01_within_repeat_fiberseq.sh" "${PRJ}"

echo "[2/5] Subsetting Jasmine BAMs by TRGT phasing..."
bash "${SCRIPT_DIR}/02_within_repeat_trgt_spanning_jasmine.sh" "${MANIFEST}" "${TISSUE}" "${PRJ}"

echo "[3/5] Creating merged TRGT phasing read lists..."
ALLELE_DIR="${PRJ}/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/${tissue_lc}"

rm -f "${ALLELE_DIR}/merged_hifi_exp${TISSUE}_reads_0.txt" \
      "${ALLELE_DIR}/merged_hifi_exp${TISSUE}_reads_1.txt"

cat "${ALLELE_DIR}"/*_reads_0.txt > "${ALLELE_DIR}/merged_hifi_exp${TISSUE}_reads_0.txt"
cat "${ALLELE_DIR}"/*_reads_1.txt > "${ALLELE_DIR}/merged_hifi_exp${TISSUE}_reads_1.txt"

echo "[4/5] Detecting interrupted reads and creating interrupted_read_ids.txt..."
bash "${SCRIPT_DIR}/02b_within_repeat_make_interrupted_ids.sh" \
  "${MANIFEST}" \
  "${TISSUE}" \
  "${PRJ}" \
  "${SCRIPT_DIR}/02c_within_repeat_make_fasta.R" \
  "${BBDUK_CMD}"

echo "[5/5] Plotting within-repeat methylation..."
Rscript --vanilla "${SCRIPT_DIR}/03_within_repeat_plot_methylation.R" \
  "${MANIFEST}" \
  "${TISSUE}" \
  "${PRJ}"

echo "[DONE] Within-repeat methylation workflow finished for ${TISSUE}."