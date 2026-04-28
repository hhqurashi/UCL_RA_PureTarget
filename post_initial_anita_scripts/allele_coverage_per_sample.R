library(data.table)
library(stringr)

PRJ <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD"

# new path: outputs/trgt/graphpad_reads
TRGT_COMB_DIR <- file.path(PRJ, "outputs/trgt/graphpad_reads")
OUT_SUMMARY   <- file.path(TRGT_COMB_DIR, "allele_coverage_size_per_sample.csv")

# All TRGT_reads files (same pattern you used for GraphPad)
files <- list.files(
  TRGT_COMB_DIR,
  full.names = TRUE,
  pattern = "TRGT_reads.*\\.txt$",
  recursive = TRUE
)

summ_list <- lapply(files, function(f) {

  dt <- fread(f)

  # Skip empty/malformed files
  if (!all(c("CAG_repeat", "phase") %in% names(dt)) || nrow(dt) == 0L) {
    return(NULL)
  }

  sample_full <- basename(f)
  sample_full <- str_remove(sample_full, "^TRGT_reads_")
  sample_full <- str_remove(sample_full, "\\.txt$")

  # cornea samples: useful label is in parent folder (e.g. "cornea_sample_15")
  if (grepl("/cornea_sample_", f)) {
    sample_full <- basename(dirname(f))
  }

  # Summarise per allele (phase)
  dt[, .(
    coverage = .N,
    min_size = min(CAG_repeat, na.rm = TRUE),
    max_size = max(CAG_repeat, na.rm = TRUE)
  ), by = phase][
    , `:=`(
      sample_full_name = sample_full,
      file_path        = f
    )
  ][]
})

summary_long <- rbindlist(summ_list, fill = TRUE)

# Use the full label (includes number, PB_Dec, etc.)
summary_long[, sample := sample_full_name]

# Save summary
fwrite(summary_long, OUT_SUMMARY)