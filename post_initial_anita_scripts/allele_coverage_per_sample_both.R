library(data.table)
library(stringr)

PRJ <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD"

## 1) Read the two summary files ----
mine_path  <- file.path(
  PRJ,
  "outputs/trgt/graphpad_reads/allele_coverage_size_per_sample.csv"
)

anita_path <- "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/graphpad_input_TRGTv3.0_cluster_targeted/allele_coverage_size_per_sample_ANITA.csv"

mine  <- fread(mine_path)
anita <- fread(anita_path)

add_order_cols <- function(dt) {

  # Start from sample_full_name
  dt[, sample_canon := sample_full_name]

  # Normalise prefixes so names are comparable between you and Anita
  dt[, sample_canon := str_remove(sample_canon, "^blood_")]
  dt[, sample_canon := str_remove(sample_canon, "^imm_cornea_")]
  dt[, sample_canon := str_remove(sample_canon, "^cornea_")]

  # Group:
  dt[, group := fifelse(str_starts(sample_canon, "pacbio_"), 0L,
                 fifelse(str_starts(sample_canon, "sample_"), 1L, 2L))]

  # Sample number
  dt[, sample_num := as.integer(str_extract(sample_canon, "\\d+"))]

  # Replicate / condition code
  m <- str_match(dt$sample_canon, "(QIAGEN_)?(PB_[A-Za-z]+)")
  rep_from_pb <- m[, 1]

  base_rep <- str_replace(
    dt$sample_canon,
    "^(pacbio|sample)_\\d+_?", ""
  )

  dt[, rep_code := ifelse(!is.na(rep_from_pb), rep_from_pb, base_rep)]

  setorder(dt, group, sample_num, rep_code, phase)
  dt
}

mine_ord  <- add_order_cols(mine)
anita_ord <- add_order_cols(anita)

mine_out  <- copy(mine_ord)[,  c("sample_canon", "group", "sample_num", "rep_code") := NULL]
anita_out <- copy(anita_ord)[, c("sample_canon", "group", "sample_num", "rep_code") := NULL]

fwrite(
  mine_out,
  file.path(PRJ, "outputs/trgt/graphpad_reads/haris_sorted_alleles.csv")
)
fwrite(
  anita_out,
  file.path(PRJ, "outputs/trgt/graphpad_reads/anita_sorted_alleles.csv")
)