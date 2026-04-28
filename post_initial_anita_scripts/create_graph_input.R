library(data.table)
library(ggplot2)
library(ggthemes)
library(stringr)

## ------------------------------------------------------------------
## Project-specific roots
## ------------------------------------------------------------------
PRJ           <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD"
PHASING_DIR   <- file.path(PRJ, "outputs/TRGTv4.0_combinations/cluster_targeted/SNP_phased_TRGTv4.0_cluster_targeted")
GRAPH_PAD_DIR <- file.path(PRJ, "outputs/graphpad_input")
TRGT_COMB_DIR <- file.path(PRJ, "outputs/trgt/graphpad_reads")

dir.create(GRAPH_PAD_DIR, recursive = TRUE, showWarnings = FALSE)

## simple mode function (kept for completeness)
getmode <- function(v) {
  uniqv <- unique(v)
  uniqv[which.max(tabulate(match(v, uniqv)))]
}

################################################################################
# Christina's graphpad input (PHASING-BASED)
################################################################################

temp <- list.files(
  PHASING_DIR,
  full.names  = TRUE,
  pattern     = "clean_phased.*\\.csv$",
  recursive   = TRUE
)

sample_name <- basename(temp)
sample_name <- str_remove(sample_name, "^clean_phased_")
sample_name <- str_remove(sample_name, "\\.csv$")

dt_list <- lapply(temp, fread)
names(dt_list) <- sample_name

# metadata
md_path  <- file.path(PRJ, "data/updated_README_all_samples_genotypes.csv")
metadata <- fread(md_path, sep = ",", header = TRUE, check.names = FALSE, strip.white = TRUE)
names(metadata)[1] <- sub("^\ufeff", "", names(metadata)[1])  # strip BOM if present
metadata <- metadata[, .(Patient, Sample, bucket, Type)]

summary <- data.table(sample_full_name = sample_name)

summary[, sample := unlist(lapply(
  sample_full_name,
  function(x) {
    parts <- strsplit(x, "_")[[1]]
    paste(parts[4], parts[5], sep = "_")  # e.g. sample_1
  }
))]

summary[, SNP := unlist(lapply(
  sample_full_name,
  function(x) {
    parts <- strsplit(x, "_")[[1]]
    paste("chr18", parts[2], sep = "_")
  }
))]

for (i in seq_along(dt_list)) {

  if (nrow(dt_list[[i]]) == 0L) {
    summary[i, `:=`(Genotype = NA_character_, Phased = "No")]
    next
  }

  dt <- dt_list[[i]]
  dt[, Genotype := toupper(V2)]

  unique_gt <- unique(dt[, Genotype])
  genotype  <- ifelse(length(unique_gt) > 1,
                      paste0(unique_gt, collapse = ""),
                      paste0(unique_gt, unique_gt))

  summary[i, Genotype := genotype]

  n_alleles <- nrow(dt[, .N, by = Genotype])
  if (dt[Genotype %in% "*", .N] >= 1) n_alleles <- n_alleles - 1

  summary[i, Phased := ifelse(n_alleles > 1, "Yes", "No")]

  if (n_alleles > 1) {
    formatted <- data.table(repeat_number = 0:max(dt[, V4]))

    dt_grouped <- dt[, .N, by = .(Genotype, V4)][order(V4)]
    setnames(dt_grouped, c("V4", "N"), c("repeat_number", "Count"))

    dt_grouped <- dcast(dt_grouped, repeat_number + Count ~ Genotype, value.var = "Count")
    dt_grouped[, Count := NULL]

    formatted <- merge(formatted, dt_grouped, all.x = TRUE, by = "repeat_number")
    formatted <- formatted[, lapply(.SD, function(x) sum(x, na.rm = TRUE)), by = repeat_number]
    formatted <- formatted[, lapply(.SD, function(x) replace(x, which(is.na(x)), 0))]

    # per-sample GraphPad folder
    sample_id <- summary[i, sample]
    dir.create(file.path(GRAPH_PAD_DIR, sample_id), showWarnings = FALSE, recursive = TRUE)

    out <- file.path(
      GRAPH_PAD_DIR,
      sample_id,
      paste0(summary[i, sample_full_name], ".csv")
    )

    fwrite(formatted, out)
  }
}

summary_wide <- dcast(summary, sample ~ SNP, value.var = "Genotype")
fwrite(summary, file.path(GRAPH_PAD_DIR, "genotypes_summary_table.csv"))

################################################################################
# TRGT-based graphpad input (TRGT_reads-based)
################################################################################

temp <- list.files(
  TRGT_COMB_DIR,
  full.names  = TRUE,
  pattern     = "TRGT_reads.*\\.txt$",
  recursive   = TRUE
)

sample_name <- basename(temp)
sample_name <- str_remove(sample_name, "^TRGT_reads_")
sample_name <- str_remove(sample_name, "\\.txt$")
sample_name <- str_remove(sample_name, "^cornea_")  # strip only from start if present

# here "type" is the parent directory (your sample-level folder)
type <- vapply(temp, function(x) basename(dirname(x)), character(1L))

dt_list <- lapply(temp, fread)
names(dt_list) <- sample_name

summary <- data.table(sample_full_name = sample_name)

summary[, sample := unlist(lapply(
  sample_full_name,
  function(x) {
    parts <- strsplit(x, "_")[[1]]
    paste(parts[1], parts[2], sep = "_")  # e.g. sample_15 or blood_sample_15
  }
))]

summary[, method := type]

for (i in seq_along(dt_list)) {

  if (nrow(dt_list[[i]]) == 0L) next

  formatted <- dt_list[[i]][, .(CAG_repeat, phase)]
  formatted <- formatted[order(phase, CAG_repeat)]
  formatted[, row_id := seq_len(.N), by = phase]

  wide <- dcast(formatted, row_id ~ phase, value.var = "CAG_repeat")
  wide[, row_id := NULL]

  ## Always rename to allele1 / allele2 if present
  if ("0" %in% names(wide)) setnames(wide, "0", "allele1")
  if ("1" %in% names(wide)) setnames(wide, "1", "allele2")

  method_dir <- file.path(TRGT_COMB_DIR, summary[i, method], "graphpad_input")
  dir.create(method_dir, showWarnings = FALSE, recursive = TRUE)

  sample_dir <- file.path(method_dir, summary[i, sample])
  dir.create(sample_dir, showWarnings = FALSE, recursive = TRUE)

  out <- file.path(
    sample_dir,
    paste0(summary[i, sample_full_name], ".csv")
  )

  fwrite(wide, out)
}