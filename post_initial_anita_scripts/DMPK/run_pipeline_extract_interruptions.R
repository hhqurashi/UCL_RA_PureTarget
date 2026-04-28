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

# -----------------------------
# Helpers
# -----------------------------
get_motifs <- function(allele) {
  if (is.na(allele) || allele == "") return(character(0))
  step1 <- str_replace_all(allele, "CAG", ":")
  step2 <- str_replace_all(step1, ":+", ":")
  motifs <- str_split(step2, ":")[[1]]
  motifs <- motifs[motifs != ""]
  if (length(motifs) == 0) return(character(0))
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

# -----------------------------
# Load allele DB
# -----------------------------
alleles <- fread(
  args$input,
  header = FALSE,
  col.names = c("gene", "sample_name", "consensus_allele", "sequences", "counts")
)

# -----------------------------
# Create directories
# -----------------------------
dirs <- c("custom_bed", "motifs", "motifs_per_sample", "motif_table", "phased_reads")
for (dir in dirs) {
  dir_path <- file.path(base_path, dir)
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
}

# -----------------------------
# Samples + sample_dirs
# -----------------------------
samples <- unique(alleles[, sample_name])

split_tokens <- strsplit(samples, "_")
sample_dirs <- vapply(split_tokens, function(tok) {
  drop <- tolower(tok) %in% c("blood","cornea","imm","sample","pacbio")
  tok <- tok[!drop]
  if (length(tok) == 0) return("unknown")
  paste(tok, collapse = "_")
}, character(1))

# -----------------------------
# PART A: list all unique motifs per sample (combine BOTH allele rows)
# -----------------------------
for (i in seq_along(samples)) {
  sample <- samples[i]
  sample_dir <- sample_dirs[i]

  rows <- alleles[sample_name == sample]
  if (nrow(rows) == 0) next

  all_motifs <- character(0)

  for (r in seq_len(nrow(rows))) {
    allele_sequences <- unlist(strsplit(rows[r, sequences], ",", fixed = TRUE))
    allele_motifs <- unlist(lapply(allele_sequences, get_motifs), use.names = FALSE)
    if (length(allele_motifs) > 0) {
      all_motifs <- unique(c(all_motifs, allele_motifs))
    }
  }

  out_dir <- file.path(base_path, "motifs", sample_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

  write.table(
    all_motifs,
    file = file.path(out_dir, paste0(sample, "_all_interruptions_full_sequence.txt")),
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )

  motif_table <- data.table(motif = all_motifs)
  motif_table[, motif_length := nchar(motif)]
  setorder(motif_table, -motif_length)

  fwrite(
    motif_table,
    file = file.path(out_dir, paste0(sample, "_all_interruptions_full_sequence_character_length.txt"))
  )
}

# -----------------------------
# PART B: write phased_reads per sample (2 alleles if present)
# -----------------------------
for (sample in samples) {
  message("[*] phased_reads: ", sample)

  rows <- alleles[sample_name == sample]
  if (nrow(rows) == 0) next

  idx <- match(sample, samples)
  sample_dir <- sample_dirs[idx]

  make_allele_dt <- function(row_idx, allele_label) {
    if (row_idx > nrow(rows)) return(data.table())

    allele_count <- as.integer(unlist(strsplit(rows[row_idx, counts], ",", fixed = TRUE)))
    allele_sequences <- unlist(strsplit(rows[row_idx, sequences], ",", fixed = TRUE))

    n <- min(length(allele_count), length(allele_sequences))
    allele_count <- allele_count[seq_len(n)]
    allele_sequences <- allele_sequences[seq_len(n)]

    allele_CAG_count <- str_count(allele_sequences, "CAG")

    proc <- t(vapply(allele_sequences, process_allele, character(2)))
    colnames(proc) <- c("interruption", "interruption_count")

    data.table(
      allele_count = allele_count,
      allele_sequences = allele_sequences,
      allele_CAG_count = allele_CAG_count,
      interruption = proc[, "interruption"],
      interruption_count = proc[, "interruption_count"],
      allele = allele_label
    )
  }

  allele1_dt <- make_allele_dt(1, "allele1")
  allele2_dt <- make_allele_dt(2, "allele2")
  dt <- rbindlist(list(allele1_dt, allele2_dt), use.names = TRUE, fill = TRUE)

  out_dir <- file.path(base_path, "phased_reads", sample_dir)
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  fwrite(dt, file = file.path(out_dir, paste0("phased_", sample, ".csv")))
}

# -----------------------------
# PART C: motifs_per_sample (KEY: weighted by allele_count)
# -----------------------------
location <- list.files(
  file.path(base_path, "phased_reads"),
  full.names = TRUE,
  recursive = TRUE,
  pattern = "^phased_.*\\.csv$"
)

dt_names <- basename(location)
dt_dirs  <- basename(dirname(location))

dt_all <- lapply(location, fread, quote = "")
names(dt_all) <- dt_names

for (i in seq_along(dt_all)) {
  dt <- dt_all[[i]]

  if (!("allele_sequences" %in% names(dt)) || !("allele_count" %in% names(dt))) next

  dt[, allele_count := as.numeric(allele_count)]
  dt[is.na(allele_count), allele_count := 0]

  motifs_list <- lapply(dt$allele_sequences, get_motifs)
  lens <- lengths(motifs_list)

  keep <- (lens > 0) & (dt$allele_count > 0)
  if (!any(keep)) {
    out_dt <- data.table(motif = character(0), motif_count = integer(0))
  } else {
    motifs_list <- motifs_list[keep]
    counts_vec  <- dt$allele_count[keep]
    lens <- lens[keep]

    tmp <- data.table(
      motif = unlist(motifs_list, use.names = FALSE),
      w     = rep(counts_vec, times = lens)
    )

    out_dt <- tmp[, .(motif_count = as.integer(sum(w))), by = motif]
    setorder(out_dt, -motif_count, motif)
  }

  out_dir <- file.path(base_path, "motifs_per_sample", dt_dirs[i])
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  fwrite(out_dt, file = file.path(out_dir, paste0("motifs_", dt_names[i])))
}

# -----------------------------
# PART D: all_samples_motif_table.csv (wide)
# -----------------------------
all_csv <- list.files(
  file.path(base_path, "motifs_per_sample"),
  full.names = TRUE,
  recursive = TRUE,
  pattern = "^motifs_.*\\.csv$"
)

if (length(all_csv) == 0) stop("No motifs_*.csv files found under motifs_per_sample/")

sample_names <- basename(all_csv)
sample_names <- str_remove(sample_names, "\\.csv$")
sample_names <- str_remove(sample_names, "^motifs_")
sample_names <- str_remove(sample_names, "^phased_")
sample_names <- str_remove(sample_names, "^sorted_trgt_")

dt_csv <- lapply(all_csv, fread)
names(dt_csv) <- sample_names

summary <- rbindlist(dt_csv, use.names = TRUE, idcol = TRUE, fill = TRUE)
setnames(summary, old = ".id", new = "sample")

summary[, motif_count := as.integer(motif_count)]
summary[is.na(motif_count), motif_count := 0L]

wide_summary <- dcast(summary, motif ~ sample, value.var = "motif_count", fill = 0)

sample_cols <- setdiff(colnames(wide_summary), "motif")
wide_summary[, total_motif_count := rowSums(.SD), .SDcols = sample_cols]
wide_summary[, number_of_samples_with_motif := rowSums(.SD != 0), .SDcols = sample_cols]

setcolorder(wide_summary, c("motif", "total_motif_count", "number_of_samples_with_motif", sample_cols))
setorder(wide_summary, -total_motif_count, -number_of_samples_with_motif, motif)

out_dir <- file.path(base_path, "motif_table")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
fwrite(wide_summary, file = file.path(out_dir, "all_samples_motif_table.csv"))

cat("[OK] Wrote weighted motif counts per sample + motif_table/all_samples_motif_table.csv\n")