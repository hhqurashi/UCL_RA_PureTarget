#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(argparse)
  library(data.table)
  library(stringr)
  library(tidyr)
})

parser <- ArgumentParser()
parser$add_argument("--input", required = TRUE)
parser$add_argument("--output", required = TRUE)
parser$add_argument("--bambase", required = TRUE)
parser$add_argument("--genotyper", required = TRUE)
parser$add_argument("--preset", required = TRUE)
args <- parser$parse_args()

print(args)

base_path <- args$output
dir.create(base_path, showWarnings = FALSE, recursive = TRUE)

dirs <- c("motifs", "motifs_per_sample", "motif_table", "phased_reads")
for (d in dirs) dir.create(file.path(base_path, d), showWarnings = FALSE, recursive = TRUE)

get_motifs <- function(allele) {
  if (is.na(allele) || allele == "") return(character(0))
  step1 <- str_replace_all(allele, "CAG", ":")
  step2 <- str_replace_all(step1, ":+", ":")
  motifs <- str_split(step2, ":")[[1]]
  motifs <- motifs[motifs != ""]
  motifs
}

process_allele <- function(allele) {
  if (is.na(allele) || allele == "") return(c("", ""))
  step1 <- str_replace_all(allele, "CAG", ":")
  step2 <- str_replace_all(step1, ":+", ":")
  motifs <- str_split(step2, ":")[[1]]
  motifs <- motifs[motifs != ""]
  if (length(motifs) == 0) return(c("", ""))
  motif_counts <- sort(table(motifs), decreasing = TRUE)
  interruption <- str_c(names(motif_counts), collapse = ":")
  interruption_count <- str_c(as.integer(motif_counts), collapse = ":")
  c(interruption, interruption_count)
}

alleles <- fread(
  args$input, header = FALSE,
  col.names = c("gene", "sample_name", "consensus_allele", "sequences", "counts")
)

# label allele rows per sample by row-order (same assumption as extract script)
alleles[, allele_idx := seq_len(.N), by = sample_name]
alleles[, allele := paste0("allele", allele_idx)]
alleles[, sample_allele := paste(sample_name, allele, sep = "_")]

# Compute sample_dir from sample_name tokens (same as extract script)
split_tokens <- strsplit(alleles$sample_name, "_")
alleles[, sample_dir := vapply(split_tokens, function(tok) {
  drop <- tolower(tok) %in% c("blood", "cornea", "imm", "sample", "pacbio")
  tok <- tok[!drop]
  if (length(tok) == 0) return("unknown")
  paste(tok, collapse = "_")
}, character(1))]

# Part A: per-allele "all motifs present" (full sequence)
for (i in seq_len(nrow(alleles))) {
  r <- alleles[i]
  out_dir <- file.path(base_path, "motifs", r$sample_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  allele_sequences <- unlist(strsplit(r$sequences, ",", fixed = TRUE))
  if (length(allele_sequences) == 1 && allele_sequences == "") allele_sequences <- character(0)

  allele_interruption_motif <- unique(unlist(lapply(allele_sequences, get_motifs)))
  allele_interruption_motif <- allele_interruption_motif[allele_interruption_motif != ""]
  all_motifs <- unique(allele_interruption_motif)

  write.table(
    all_motifs,
    file = file.path(out_dir, paste0(r$sample_allele, "_all_interruptions_full_sequence.txt")),
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )

  motif_table <- data.table(motif = all_motifs)
  motif_table[, motif_length := nchar(motif)]
  motif_table <- motif_table[order(-motif_length)]
  fwrite(
    motif_table,
    file = file.path(out_dir, paste0(r$sample_allele, "_all_interruptions_full_sequence_character_length.txt"))
  )
}

# Part B: phased_reads per allele-row
for (i in seq_len(nrow(alleles))) {
  r <- alleles[i]
  out_dir <- file.path(base_path, "phased_reads", r$sample_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  seqs <- unlist(strsplit(r$sequences, ",", fixed = TRUE))
  cnts <- unlist(strsplit(r$counts, ",", fixed = TRUE))

  if (length(seqs) == 1 && (is.na(seqs) || seqs == "")) {
    fwrite(data.table(), file.path(out_dir, paste0("phased_", r$sample_allele, ".csv")))
    next
  }

  if (length(cnts) == 1 && (is.na(cnts) || cnts == "")) cnts <- character(length(seqs))
  cnts_i <- suppressWarnings(as.integer(cnts))
  cnts_i[is.na(cnts_i)] <- 0L

  proc <- t(vapply(seqs, process_allele, character(2)))

  dt <- data.table(
    allele_count = cnts_i,
    allele_sequences = seqs,
    allele_CAG_count = str_count(seqs, "CAG"),
    interruption = proc[, 1],
    interruption_count = proc[, 2],
    allele = r$allele
  )

  fwrite(dt, file.path(out_dir, paste0("phased_", r$sample_allele, ".csv")))
}

# Part C: motifs_per_sample (per allele file)
location <- list.files(
  file.path(base_path, "phased_reads"),
  full.names = TRUE, recursive = TRUE,
  pattern = "^phased_.*\\.csv$"
)

dt_names <- basename(location)         # e.g. phased_blood_sample_13_allele1.csv
dt_dirs  <- basename(dirname(location))

dt_all <- lapply(location, fread, quote = "")
names(dt_all) <- dt_names

for (i in seq_along(dt_all)) {
  dt <- dt_all[[i]]

  motif_seq <- unlist(lapply(dt$allele_sequences, get_motifs))
  motif_seq <- motif_seq[motif_seq != ""]
  motif_table <- sort(table(motif_seq), decreasing = TRUE)

  out_dt <- data.table(
    motif = names(motif_table),
    motif_count = as.integer(motif_table)
  )

  out_dir <- file.path(base_path, "motifs_per_sample", dt_dirs[i])
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  # output: motifs_phased_<sample>_alleleX.csv
  fwrite(out_dt, file.path(out_dir, paste0("motifs_", dt_names[i])))
}

# Part D: wide summary (ROBUST against missing columns)
all_csv <- list.files(
  file.path(base_path, "motifs_per_sample"),
  full.names = TRUE, recursive = TRUE,
  pattern = "^motifs_.*\\.csv$"
)

# derive clean sample keys from filenames like:
#   motifs_phased_blood_sample_13_allele1.csv  -> blood_sample_13_allele1
sample_keys <- basename(all_csv)
sample_keys <- str_remove(sample_keys, "\\.csv$")
sample_keys <- str_remove(sample_keys, "^motifs_")   # removes "motifs_"
sample_keys <- str_remove(sample_keys, "^phased_")   # if now starts with phased_

dt_csv <- lapply(all_csv, function(f) {
  x <- fread(f, fill = TRUE)
  if (ncol(x) < 2 || nrow(x) == 0) {
    data.table(motif = character(0), motif_count = integer(0))
  } else {
    x <- x[, .(motif = as.character(motif), motif_count = as.integer(motif_count))]
    x[is.na(motif_count), motif_count := 0L]
    x
  }
})
names(dt_csv) <- sample_keys

summary_dt <- rbindlist(dt_csv, use.names = TRUE, idcol = "sample", fill = TRUE)

if (nrow(summary_dt) == 0) {
  wide_summary <- data.table(motif = character(0))
} else {
  wide_summary <- dcast(summary_dt, motif ~ sample, value.var = "motif_count", fill = 0)
}

# Ensure every expected sample column exists (even if that allele produced 0 rows)
missing_cols <- setdiff(sample_keys, colnames(wide_summary))
if (length(missing_cols) > 0) {
  wide_summary[, (missing_cols) := 0L]
}

# Sum across sample columns (now guaranteed present)
wide_summary[, total_motif_count := rowSums(.SD), .SDcols = sample_keys]
wide_summary[, number_of_samples_with_motif := rowSums(.SD != 0), .SDcols = sample_keys]

setcolorder(wide_summary, c("motif", "total_motif_count", "number_of_samples_with_motif"))
wide_summary <- wide_summary[order(-total_motif_count, -number_of_samples_with_motif)]

out_dir <- file.path(base_path, "motif_table")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(wide_summary, file.path(out_dir, "all_samples_motif_table.csv"))