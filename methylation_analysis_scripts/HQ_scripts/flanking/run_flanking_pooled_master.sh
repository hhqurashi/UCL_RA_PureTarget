#!/usr/bin/env bash
set -euo pipefail

# pooled flanking-region methylation workflow:
# pool bams -> pb-CpG-tools -> pooled plot

if [[ $# -ne 3 ]]; then
    echo "Usage: bash run_flanking_pooled_master.sh <manifest_csv> <TISSUE: cec|blood> <PROJECT_ROOT>"
    exit 1
fi

MANIFEST="$1"
TISSUE="$2"
PRJ="$3"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "[1/3] Creating pooled merged BAMs..."
bash "${SCRIPT_DIR}/04_flanking_pool_bams.sh" "${MANIFEST}" "${TISSUE}" "${PRJ}"

echo "[2/3] Running pb-CpG-tools on pooled subset BAMs..."
bash "${SCRIPT_DIR}/05_flanking_pb_methylation_pooled.sh" "${TISSUE}" "${PRJ}"

echo "[3/3] Plotting pooled flanking methylation trends..."
Rscript --vanilla "${SCRIPT_DIR}/06_flanking_plot_methylation_pooled.R" "${TISSUE}" "${PRJ}"

echo "[DONE] Pooled flanking workflow complete for tissue=${TISSUE}"