library(data.table)
library(stringr)

TRGT_COMB_DIR <- "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/graphpad_input_TRGTv3.0_cluster_targeted"
OUT_SUMMARY   <- file.path(TRGT_COMB_DIR, "allele_coverage_size_per_sample_ANITA.csv")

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

# If it's a cornea sample, filenames are like "TRGT_reads_sample_15.txt"
# and the useful label "cornea_sample_15" is only in the parent folder.
if (grepl("/cornea_sample_", f)) {
  sample_full <- basename(dirname(f))   # e.g. "cornea_sample_15"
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