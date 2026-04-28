#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 3 ]]; then
    echo "Usage: bash run_flanking_readme_master.sh <manifest_csv> <TISSUE: cec|blood> <PROJECT_ROOT>"
    exit 1
fi

MANIFEST="$1"
TISSUE="$2"
PRJ="$3"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "[1/3] Subsetting Jasmine BAMs by TRGT phasing..."
bash "${SCRIPT_DIR}/01_flanking_trgt_spanning_jasmine.sh" "${MANIFEST}" "${TISSUE}" "${PRJ}"

echo "[2/3] Running pb-CpG-tools on phased subset BAMs..."
bash "${SCRIPT_DIR}/02_flanking_pb_methylation.sh" "${TISSUE}" "${PRJ}"

echo "[3/3] Plotting flanking methylation trends..."
Rscript --vanilla "${SCRIPT_DIR}/03_flanking_plot_methylation.R" "${TISSUE}" "${PRJ}"

echo "[DONE] Flanking-region workflow complete for tissue=${TISSUE}"
