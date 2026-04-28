#!/usr/bin/env bash
set -euo pipefail

PRJ=/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD
RUN_ROOT="${PRJ}/outputs_checking_UCL2026"
HIFI_ROOT="${RUN_ROOT}/hifi_bam"
METH_ROOT="${RUN_ROOT}/methylation"
TRGT_SPANNING_ROOT="${RUN_ROOT}/trgt/spanning"

OUT_XLSX="${RUN_ROOT}/run5_per_sample_read_summary.xlsx"
TMP_DIR=$(mktemp -d "${RUN_ROOT}/run5_summary_tmp.XXXXXX")
trap 'rm -rf "${TMP_DIR}"' EXIT

SUMMARY_TSV="${TMP_DIR}/summary.tsv"
DETAIL_DIR="${TMP_DIR}/details"
mkdir -p "${DETAIL_DIR}"

command -v samtools >/dev/null 2>&1 || { echo "[ERROR] samtools not found in PATH"; exit 1; }
command -v python3 >/dev/null 2>&1 || { echo "[ERROR] python3 not found in PATH"; exit 1; }
python3 -c "import openpyxl" >/dev/null 2>&1 || { echo "[ERROR] python openpyxl not installed"; exit 1; }

echo -e "sample_dir\tsample_name\tn_hifi_reads_all\tn_reads_TRGT_spanning\tavg_read_length_TRGT_spanning\tmin_read_length_TRGT_spanning\tmax_read_length_TRGT_spanning\ttrgt_spanning_bam_used\tdetail_tsv" > "${SUMMARY_TSV}"

for meth_bam in "${METH_ROOT}"/*/jasmine/*.5mc.bam; do
    sample_dir=$(basename "$(dirname "$(dirname "$meth_bam")")")
    base=$(basename "$meth_bam" .5mc.bam)

    echo "[INFO] Processing ${sample_dir} :: ${base}"

    # overall HiFi read count for context
    hifi_bam=$(find "${HIFI_ROOT}/${sample_dir}" -maxdepth 1 -type f -name "*.bam" | sort | head -n 1 || true)

    if [[ -n "${hifi_bam}" && -f "${hifi_bam}" ]]; then
        n_reads_all=$(samtools view -c "$hifi_bam")
    else
        n_reads_all="NA"
    fi

    # TCF4-focused metrics from the actual TRGT spanning BAM
    trgt_bam="${TRGT_SPANNING_ROOT}/${sample_dir}/sorted_trgt_${base}.spanning.bam"
    detail_tsv="${DETAIL_DIR}/${sample_dir}__${base}.tsv"

    if [[ -f "${trgt_bam}" ]]; then
        trgt_used=$(basename "${trgt_bam}")

        samtools view "${trgt_bam}" | awk -v detail_out="${detail_tsv}" '
            BEGIN {
                FS=OFS="\t"
                min=-1; max=0; sum=0; n=0
                print "read_number", "read_length" > detail_out
            }
            {
                len=length($10)

                left_flank=0
                right_flank=0

                for (i=12; i<=NF; i++) {
                    if ($i ~ /^FL:B:I,/) {
                        split($i, a, ",")
                        left_flank=a[2] + 0
                        right_flank=a[3] + 0
                        break
                    }
                }

                locus_len = len - left_flank - right_flank
                if (locus_len < 0) locus_len = 0

                n++
                print n, locus_len >> detail_out

                if (min==-1 || locus_len<min) min=locus_len
                if (locus_len>max) max=locus_len
                sum+=locus_len
            }
            END {
                if (n>0) {
                    printf "%d\t%.6f\t%d\t%d\n", n, sum/n, min, max
                } else {
                    printf "0\tNA\tNA\tNA\n"
                }
            }
        ' > "${TMP_DIR}/stats.txt"

        IFS=$'\t' read -r n_trgt avg_len_trgt min_len_trgt max_len_trgt < "${TMP_DIR}/stats.txt"
    else
        trgt_used="NA"
        n_trgt="NA"
        avg_len_trgt="NA"
        min_len_trgt="NA"
        max_len_trgt="NA"

        echo -e "read_number\tread_length" > "${detail_tsv}"
    fi

    echo -e "${sample_dir}\t${base}\t${n_reads_all}\t${n_trgt}\t${avg_len_trgt}\t${min_len_trgt}\t${max_len_trgt}\t${trgt_used}\t${detail_tsv}" >> "${SUMMARY_TSV}"
done

python3 - <<'PY' "${SUMMARY_TSV}" "${OUT_XLSX}"
import csv
import os
import sys
from openpyxl import Workbook
from openpyxl.styles import Font

summary_tsv = sys.argv[1]
out_xlsx = sys.argv[2]

wb = Workbook()
ws = wb.active
ws.title = "Summary"

with open(summary_tsv, newline="") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

summary_headers = [
    "sample_dir",
    "sample_name",
    "n_hifi_reads_all",
    "n_reads_TRGT_spanning",
    "avg_read_length_TRGT_spanning",
    "min_read_length_TRGT_spanning",
    "max_read_length_TRGT_spanning",
    "trgt_spanning_bam_used",
]

ws.append(summary_headers)
for cell in ws[1]:
    cell.font = Font(bold=True)

for r in rows:
    ws.append([r[h] for h in summary_headers])

summary_widths = {
    "A": 22, "B": 42, "C": 18, "D": 22,
    "E": 28, "F": 28, "G": 28, "H": 42
}
for col, width in summary_widths.items():
    ws.column_dimensions[col].width = width

used_sheet_names = set()

def make_sheet_name(name):
    safe = "".join("_" if c in r'[]:*?/\\' else c for c in name)
    safe = safe[:31] if safe else "Sheet"
    base = safe
    i = 1
    while safe in used_sheet_names:
        suffix = f"_{i}"
        safe = (base[:31-len(suffix)] + suffix)
        i += 1
    used_sheet_names.add(safe)
    return safe

used_sheet_names.add("Summary")

for r in rows:
    sheet_name = make_sheet_name(f'{r["sample_dir"]}__{r["sample_name"]}')
    dws = wb.create_sheet(title=sheet_name)
    dws.append(["read_number", "read_length"])
    for cell in dws[1]:
        cell.font = Font(bold=True)

    detail_tsv = r["detail_tsv"]
    if os.path.exists(detail_tsv):
        with open(detail_tsv, newline="") as f:
            detail_rows = csv.DictReader(f, delimiter="\t")
            for dr in detail_rows:
                dws.append([dr["read_number"], dr["read_length"]])

    dws.column_dimensions["A"].width = 14
    dws.column_dimensions["B"].width = 14

wb.save(out_xlsx)
PY

echo "[DONE] Wrote ${OUT_XLSX}"