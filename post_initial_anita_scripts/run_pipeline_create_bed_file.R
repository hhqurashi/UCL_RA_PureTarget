#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(data.table)
  library(argparse)
})

parser <- ArgumentParser()
parser$add_argument("--input-dir", required=TRUE, help="Directory containing motif CSVs")
parser$add_argument("--output-dir", required=TRUE, help="Output directory for BED files")
parser$add_argument("--chr", required=TRUE)
parser$add_argument("--pos-start", type="integer", required=TRUE)
parser$add_argument("--pos-end", type="integer", required=TRUE)
parser$add_argument("--id", required=TRUE)
parser$add_argument("--main-motifs", required=TRUE, help="Comma-separated list (e.g. CAG)")
parser$add_argument("--motif-table", required=TRUE, help="all_samples_motif_table.csv")
parser$add_argument("--top-n", type="integer", default=7)
args <- parser$parse_args()

main_motifs <- unlist(strsplit(args$main_motifs, ",", fixed=TRUE))
main_motifs <- main_motifs[main_motifs != ""]
if (length(main_motifs) == 0) stop("main-motifs is empty")

cat("[*] Loading motif table:", args$motif_table, "\n")
mt <- fread(args$motif_table)
stopifnot("motif" %in% colnames(mt))

# Only remove phased_ prefix; keep blood_/cornea_ etc to avoid collisions
colnames(mt) <- sub("^phased_", "", colnames(mt))

# Motif-per-sample CSVs
files <- list.files(args$input_dir, pattern="\\.csv$", full.names=TRUE, recursive=TRUE)
if (length(files) == 0) stop("No motif CSVs found under: ", args$input_dir)

sample_dirs <- basename(dirname(files))

# Extract sample name from filename (keep blood_/cornea_/imm_)
samples <- basename(files)
samples <- sub("\\.csv$", "", samples)
samples <- sub("^motifs_", "", samples)
samples <- sub("^phased_sorted_trgt_", "", samples)
samples <- sub("^phased_", "", samples)
samples <- sub("^sorted_trgt_", "", samples)

# STRUC MUST describe the repeat itself (usually just CAG), NOT interruptions
struc <- paste(sprintf("(%s)n", main_motifs), collapse=",")

get_top_motifs_for_sample <- function(sample_name) {
  if (!(sample_name %in% colnames(mt))) {
    warning(sprintf("No exact column match in motif table for sample '%s'", sample_name))
    return(data.table(motif=character(0), count=integer(0)))
  }

  v <- mt[[sample_name]]
  v[is.na(v)] <- 0

  dt <- data.table(motif=mt$motif, count=as.numeric(v))
  dt <- dt[count > 0]
  dt <- dt[!motif %in% main_motifs]     # interruptions only
  if (nrow(dt) == 0) return(data.table(motif=character(0), count=integer(0)))

  # keep top-N by count
  setorder(dt, -count, motif)
  dt <- dt[seq_len(min(args$top_n, .N))]

  # IMPORTANT: order for matching/colouring: longest first, then most frequent
  dt[, len := nchar(motif)]
  setorder(dt, -len, -count, motif)
  dt[, .(motif, count)]
}

for (i in seq_along(samples)) {
  sample_name <- samples[i]

  top_dt <- get_top_motifs_for_sample(sample_name)

  # Final motif list:
  #   - main motif(s) first
  #   - then interruptions (longest first so CAAG beats CA, CAC beats C, etc.)
  motifs_final <- unique(c(main_motifs, top_dt$motif))
  motifs_final <- motifs_final[!is.na(motifs_final) & motifs_final != ""]

  out_dir <- file.path(args$output_dir, sample_dirs[i])
  dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

  bed <- data.table(
    CHR=args$chr,
    POS_START=args$pos_start,
    POS_END=args$pos_end,
    INFO=sprintf(
      "ID=%s;MOTIFS=%s;STRUC=%s",
      args$id,
      paste(motifs_final, collapse=","),
      struc
    )
  )

  out_path <- file.path(out_dir, paste0(sample_name, "_trgt.bed"))
  fwrite(bed, out_path, sep="\t", quote=FALSE, col.names=FALSE)

  message("[BED] ", sample_name,
          " STRUC=", struc,
          " MOTIFS=", paste(motifs_final, collapse=","))
}

cat("[OK] Wrote per-sample BEDs with STRUC based only on main repeat motif(s)\n")