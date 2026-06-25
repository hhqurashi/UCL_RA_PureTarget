#!/usr/bin/env bash
set -euo pipefail

# Create a PureTarget conda/micromamba environment on Beck.
# Run from the directory containing puretarget_beck_environment.yml:
#   bash setup_puretarget_on_beck.sh

ENV_NAME="${1:-puretarget}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ENV_YML="${SCRIPT_DIR}/puretarget_beck_environment.yml"

if [[ ! -f "${ENV_YML}" ]]; then
  echo "[ERROR] Could not find ${ENV_YML}"
  exit 1
fi

if command -v micromamba >/dev/null 2>&1; then
  MAMBA="micromamba"
elif command -v mamba >/dev/null 2>&1; then
  MAMBA="mamba"
elif command -v conda >/dev/null 2>&1; then
  MAMBA="conda"
else
  echo "[ERROR] Could not find micromamba, mamba, or conda on PATH."
  echo "Install/initialise one of them on Beck first, then rerun this script."
  exit 1
fi

echo "[INFO] Using ${MAMBA}"

if "${MAMBA}" env list | awk '{print $1}' | grep -qx "${ENV_NAME}"; then
  echo "[ERROR] Environment '${ENV_NAME}' already exists."
  echo "If you want to recreate it, remove or rename it first:"
  echo "  ${MAMBA} env remove -n ${ENV_NAME}"
  exit 1
fi

echo "[INFO] Creating environment '${ENV_NAME}' from ${ENV_YML}"
"${MAMBA}" env create -n "${ENV_NAME}" -f "${ENV_YML}"

echo
echo "[INFO] Checking expected commands in ${ENV_NAME}"
for cmd in \
  python Rscript samtools bcftools bgzip tabix bedtools minimap2 pbmm2 ccs extracthifi lima \
  whatshap gatk trgt ft bbduk.sh
do
  printf "===== %s =====\n" "${cmd}"
  "${MAMBA}" run -n "${ENV_NAME}" bash -lc "command -v '${cmd}' || echo MISSING"
done

echo
echo "[INFO] Checking key R packages"
"${MAMBA}" run -n "${ENV_NAME}" Rscript -e 'pkgs <- c("data.table","dplyr","stringr","tidyr","ggplot2","ggrepel","ggfortify","ggthemes","R.utils","seqinr","readxl"); for (p in pkgs) { cat(p, ""); suppressPackageStartupMessages(library(p, character.only=TRUE)); cat(as.character(packageVersion(p)), "\n") }'

echo
echo "[INFO] Checking key Python packages"
"${MAMBA}" run -n "${ENV_NAME}" python - <<'PY'
import importlib
for pkg in ["numpy", "pandas", "pysam", "Bio", "pptx", "PIL", "cairosvg"]:
    mod = importlib.import_module(pkg)
    version = getattr(mod, "__version__", "OK")
    print(pkg, version)
PY

echo
echo "[DONE] Environment '${ENV_NAME}' is created."
echo
echo "Note: the original PureTarget scripts also referenced external binaries such as"
echo "pb-CpG-tools/aligned_bam_to_cpg_scores, its pileup model, MethBat, and possibly Jasmine."
echo "Those may live outside the conda env and may need their paths updated for Beck."
