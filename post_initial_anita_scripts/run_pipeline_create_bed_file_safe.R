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
parser$add_argument("--main-motifs", required=TRUE, help="Comma-separated list of motifs always included")
parser$add_argument("--motif-table", required=TRUE, help="all_samples_motif_table.csv (wide table)")
parser$add_argument("--top-n", type="integer", default=5, help="Top N motifs per sample (excluding main motifs)")
args <- parser$parse_args()

# -----------------------------
# helpers
# -----------------------------
escape_regex <- function(x) {
  gsub("([][(){}.+*?^$|\\\\])", "\\\\\\1", x)
}

dedup_keep_first <- function(x) {
  x[!duplicated(x)]
}

strip_prefixes <- function(x) {
  x <- sub("\\.csv$", "", x)
  x <- sub("^motifs_", "", x)
  x <- sub("^phased_sorted_trgt_", "", x)
  x <- sub("^phased_", "", x)
  x <- sub("^sorted_trgt_", "", x)
  x
}

# -----------------------------
# load motif table
# -----------------------------
cat("[*] Loading motif table:", args$motif_table, "\n")
mt <- fread(args$motif_table)

stopifnot("motif" %in% colnames(mt))

# Only remove phased_ prefix from sample columns
colnames(mt) <- sub("^phased_", "", colnames(mt))

reserved_cols <- c("motif", "total_motif_count", "number_of_samples_with_motif")
mt_sample_cols <- setdiff(colnames(mt), reserved_cols)

# -----------------------------
# input motif-per-sample CSVs just define WHICH samples we should build BEDs for
# -----------------------------
files <- list.files(args$input_dir, pattern="\\.csv$", full.names=TRUE, recursive=TRUE)
if (length(files) == 0) stop("No motif CSVs found under: ", args$input_dir)

# Keep the directory structure that already exists under motifs_per_sample
sample_dirs <- basename(dirname(files))

# Derive sample names from filenames; KEEP blood_/cornea_/imm_ prefixes
samples <- vapply(basename(files), strip_prefixes, character(1))

main_motifs <- unlist(strsplit(args$main_motifs, ",", fixed=TRUE))
main_motifs <- main_motifs[main_motifs != ""]

# -----------------------------
# robust column resolution (exact first, then safe fallback)
# -----------------------------
resolve_column <- function(sample_name) {
  # exact match
  if (sample_name %in% mt_sample_cols) return(sample_name)

  # common suffix-strips (only used if exact match fails)
  cands <- unique(c(
    sample_name,
    sub("_PB_June$", "", sample_name),
    sub("_PB_Oct$",  "", sample_name),
    sub("_PB_Dec$",  "", sample_name),
    sub("_QIAGEN_PB_Dec$", "", sample_name),
    sub("_QIAGEN$", "", sample_name),
    sub("_pb_PB_June$", "", sample_name),
    sub("_pb_PB_Oct$",  "", sample_name),
    sub("_pb_PB_Dec$",  "", sample_name)
  ))

  for (cand in cands) {
    if (cand %in% mt_sample_cols) return(cand)
  }

  # anchored prefix match: ^cand(_|$)
  for (cand in cands) {
    pat <- paste0("^", escape_regex(cand), "(_|$)")
    hits <- grep(pat, mt_sample_cols, value=TRUE)
    hits <- unique(hits)

    if (length(hits) == 1) return(hits[1])
    if (length(hits) > 1) {
      stop(sprintf(
        "Ambiguous motif-table column for sample '%s' using key '%s': %s",
        sample_name, cand, paste(hits, collapse=", ")
      ))
    }
  }

  return(NA_character_)
}

get_top_motifs_for_sample <- function(colname) {
  v <- mt[[colname]]
  v[is.na(v)] <- 0

  dt <- data.table(motif = mt$motif, count = as.numeric(v))
  dt <- dt[count > 0]

  # Do NOT waste top-N slots on main motifs (you can remove this line if you want)
  dt <- dt[!motif %in% main_motifs]

  if (nrow(dt) == 0) return(character(0))

  setorder(dt, -count, motif)  # rank by sample abundance
  dt$motif[seq_len(min(args$top_n, nrow(dt)))]
}

# -----------------------------
# write per-sample BEDs
# -----------------------------
cat("[*] Writing per-sample BEDs...\n")

for (i in seq_along(samples)) {
  sample_name <- samples[i]
  sample_dir  <- sample_dirs[i]

  col <- resolve_column(sample_name)

  if (is.na(col)) {
    warning(sprintf("No matching motif-table column for sample '%s' -> BED will contain ONLY main motifs", sample_name))
    top_motifs <- character(0)
  } else {
    top_motifs <- get_top_motifs_for_sample(col)
  }

  # IMPORTANT: keep SAMPLE-specific order (main motifs first, then top motifs by abundance)
  motifs_final <- dedup_keep_first(c(main_motifs, top_motifs))
  motifs_final <- motifs_final[!is.na(motifs_final) & motifs_final != ""]

  out_dir <- file.path(args$output_dir, sample_dir)
  dir.create(out_dir, showWarnings=FALSE, recursive=TRUE)

  bed <- data.table(
    CHR = args$chr,
    POS_START = args$pos_start,
    POS_END = args$pos_end,
    INFO = sprintf(
      "ID=%s;MOTIFS=%s;STRUC=(%s)n",
      args$id,
      paste(motifs_final, collapse=","),
      paste(motifs_final, collapse=")n,(")
    )
  )

  out_path <- file.path(out_dir, paste0(sample_name, "_trgt.bed"))
  fwrite(bed, out_path, sep="\t", quote=FALSE, col.names=FALSE)

  message(sprintf("[BED] %s  (motif-table col: %s)  motifs: %s",
                  sample_name,
                  ifelse(is.na(col), "NONE", col),
                  paste(motifs_final, collapse=",")))
}

cat("[OK] Done: per-sample BEDs written\n")