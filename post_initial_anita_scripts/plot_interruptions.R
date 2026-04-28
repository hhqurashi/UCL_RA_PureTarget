library(ggplot2)
library(dplyr)
library(data.table)
library(paletteer)
library(stringr)
library(tidyr)

get_sample_id <- function(x) {
  # Match 'sample_25' or 'sample25' etc.
  raw <- stringr::str_extract(x, "sample_?[0-9]+")
  num <- gsub("\\D", "", raw)  # keep only digits
  ifelse(!is.na(num) & num != "", paste0("sample_", num), NA_character_)
}

## samples to *exclude* from all plots
bad_ids <- sprintf("sample_%d", c(18, 19, 22, 23, 33, 35, 38))

PRJ <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD"
CUSTOM_OUT <- file.path(PRJ, "outputs/custom_TRGT/cluster_targeted")
TRGT_ROOT  <- file.path(PRJ, "outputs/trgt")
OUT_DIR    <- file.path(CUSTOM_OUT, "interruption_barplot")
dir.create(OUT_DIR, recursive = TRUE, showWarnings = FALSE)

## ================= METADATA =================
md_path <- file.path(PRJ, "data/updated_README_all_samples_genotypes.csv")
metadata <- data.table::fread(
  md_path, sep = ",", header = TRUE,
  check.names = FALSE, strip.white = TRUE
)
names(metadata)[1] <- sub("^\ufeff", "", names(metadata)[1])  # strip BOM

empty_cols <- names(metadata)[sapply(metadata, function(x) {
  all(is.na(x) | trimws(as.character(x)) == "")
})]
if (length(empty_cols)) metadata[, (empty_cols) := NULL]

req <- c("Patient","Sample","bucket","Type")
missing <- setdiff(req, names(metadata))
if (length(missing)) {
  stop(sprintf(
    "[FATAL] Metadata is missing required columns: %s\nPresent: %s",
    paste(missing, collapse = ", "),
    paste(names(metadata), collapse = ", ")
  ))
}
metadata <- metadata[, ..req]

## ================= MOTIF TABLE =================
motifs  <- fread(file.path(CUSTOM_OUT, "motif_table/all_samples_motif_table.csv"))
motifs0 <- fread(file.path(CUSTOM_OUT, "motif_table/all_samples_motif_table.csv"))

## collapse CGG-family
motifs[, motif_group := ifelse(grepl("^((CGG)+)$", motif), "CGG-family", motif)]
cgg_family_idx <- motifs$motif_group == "CGG-family"
cols_to_ignore <- c("motif", "motif_group",
                    "number_of_samples_with_motif", "total_motif_count")
cols_to_count  <- setdiff(names(motifs), cols_to_ignore)
motifs[, cgg_units := stringr::str_count(motif, "CGG")]

collapsed <- motifs[cgg_family_idx,
                    lapply(.SD, function(col) sum(col * cgg_units)),
                    .SDcols = cols_to_count]
n_samp <- sum(collapsed[, ..cols_to_count] > 0)

collapsed_motif <- data.table(
  motif = "CGG",
  total_motif_count = collapsed$total_motif_count,
  number_of_samples_with_motif = n_samp,
  collapsed[, ..cols_to_count],
  motif_group = "CGG-family"
)

motifs_new <- rbindlist(list(collapsed_motif, motifs[!cgg_family_idx]),
                        use.names = TRUE, fill = TRUE)
setcolorder(motifs_new, names(motifs))
motifs <- motifs_new

## ================= SELECT CORNEA/BLOOD COLUMNS =================
blood_motifs <- motifs %>% select("motif", matches("^phased_blood_"))
cec_motifs   <- motifs %>%
  select(
    "motif",
    matches("^phased_cornea_"),
    matches("^phased_imm_cornea_")
  )

## --- HARD-CODE FIX: treat sample_25 as cornea/imm_cornea, not blood --- ##
s25_cols <- grep("sample_25", names(motifs), value = TRUE)

if (length(s25_cols) > 0) {
  # 1) ensure sample_25 columns are present in cec_motifs
  for (cn in s25_cols) {
    if (!cn %in% colnames(cec_motifs)) {
      cec_motifs[[cn]] <- motifs[[cn]]
    }
  }
  
  # 2) remove sample_25 columns from blood_motifs so it doesn't show in blood plots
  common_cols <- intersect(colnames(blood_motifs), s25_cols)
  if (length(common_cols) > 0) {
    blood_motifs <- dplyr::select(blood_motifs, -dplyr::any_of(common_cols))
  }
}
## ---------------------------------------------------------------------- ##

nexp_cec <- c(
  "sample_18_CEC-946_PB_Dec",
  "sample_22_CEC-945_PB_Dec",
  "sample_19_CEC-949_PB_Dec"
)
exp_motifs <- cec_motifs %>% select(colnames(cec_motifs), -contains(nexp_cec))

blood_motifs[, occurences := rowSums(blood_motifs[, !"motif"] > 0)]
exp_motifs[,  occurences := rowSums(exp_motifs[,  !"motif"] > 0)]

sorted_cec <- exp_motifs[order(-occurences)]
top10_cec  <- head(exp_motifs, 10)

## ================= LONGEST-ALLELE CAG NORMALISATION =================
reads <- fread(file.path(TRGT_ROOT, "allele_db/FECD_alleles.txt"),
               header = FALSE, sep = "\t")
exp_reads <- reads %>%
  group_by(V2) %>%
  slice_max(nchar(V3)) %>%
  ungroup()

exp_dt <- as.data.table(exp_reads)
names(exp_dt) <- c("gene", "sample", "consensus", "seqs", "num")
exp_dt$sample <- gsub("sorted_trgt_cornea_|sorted_trgt_", "", exp_dt$sample)

process_row <- function(reps, num) {
  cags <- unlist(strsplit(reps, ","))
  nums <- as.numeric(unlist(strsplit(num, ",")))
  if (length(cags) == length(nums)) {
    cag_counts <- sapply(cags, function(x) stringr::str_count(x, "CAG"))
    sum(nums * cag_counts)
  } else NA
}
exp_dt$num_cag <- apply(exp_dt, 1, function(x) process_row(x["seqs"], x["num"]))

## ================= BUILD cornea / blood PERCENT TABLES =================
cecPct <- melt(top10_cec[, !"occurences"], id.vars = "motif")
names(cecPct) <- c("motif", "sample", "mCounts")
cecPct$sample <- sub("^phased_", "", cecPct$sample)

cecPct <- left_join(cecPct, exp_dt[, c("sample", "num_cag")], by = "sample")
cecPct$prop <- cecPct$mCounts / cecPct$num_cag * 100

## sample_id from the column name (sample_15, sample25, etc.)
cecPct$sample_id <- get_sample_id(cecPct$sample)

## IMPORTANT: distinguish cornea vs immortalised cornea
## - any column starting imm_cornea_* is imm_cornea
## - sample_25 is manually forced to imm_cornea
cecPct$source <- dplyr::case_when(
  cecPct$sample_id == "sample_25" ~ "imm_cornea",
  grepl("^imm_cornea", cecPct$sample) ~ "imm_cornea",
  TRUE ~ "cornea"
)


## keep ALL EXP+ CECs (for later PNG)
cecPct_all <- data.table::copy(cecPct)

## label for x-axis: cornea vs imm_cornea (respect the forced source)
cecPct_all$bar_label <- ifelse(cecPct_all$source == "imm_cornea",
                               "imm_cornea", "cornea")


## fallback label for faceting: use sample_id if available, otherwise raw sample string
cecPct_all$cec_label <- ifelse(
  is.na(cecPct_all$sample_id),
  cecPct_all$sample,
  cecPct_all$sample_id
)

## drop controls / EXP– from CEC tables
cecPct     <- cecPct[!sample_id %in% bad_ids]
cecPct_all <- cecPct_all[!sample_id %in% bad_ids]

## matched EXP+ samples (as before)
matched_samples <- c(
  "sample_15","sample_16","sample_17","sample_20",
  "sample_21","sample_24","sample_33","sample_34",
  "sample_35","sample_36","sample_37","sample_38","sample_40"
)

cecPct <- cecPct[grepl(paste(matched_samples, collapse = "|"), sample), ]
cecPct$sample_id <- get_sample_id(cecPct$sample)

## matched bloods (as before)
bloods <- blood_motifs %>% select("motif", contains(matched_samples))
bloods <- bloods[motif %in% top10_cec$motif]

bloodsPct <- melt(bloods, id.vars = "motif")
names(bloodsPct) <- c("motif", "sample", "mCounts")
bloodsPct$sample <- sub("^phased_", "", bloodsPct$sample)

bloodsPct <- left_join(bloodsPct, exp_dt[, c("sample", "num_cag")], by = "sample")
bloodsPct$prop   <- bloodsPct$mCounts / bloodsPct$num_cag * 100
bloodsPct$source <- "blood"

## ALL bloods (NOT restricted to matched) using top10 CEC motifs
bloods_all <- blood_motifs[motif %in% top10_cec$motif]
bloods_allPct <- melt(bloods_all, id.vars = "motif")
names(bloods_allPct) <- c("motif", "sample", "mCounts")
bloods_allPct$sample <- sub("^phased_", "", bloods_allPct$sample)

bloods_allPct <- left_join(bloods_allPct, exp_dt[, c("sample", "num_cag")], by = "sample")
bloods_allPct$prop   <- bloods_allPct$mCounts / bloods_allPct$num_cag * 100
bloods_allPct$source <- "blood"
bloods_allPct$sample_id <- get_sample_id(bloods_allPct$sample)

## drop controls / EXP– from ALL bloods
bloods_allPct <- bloods_allPct[!sample_id %in% bad_ids]

## numeric ordering + drop NA sample_id for ALL bloods (removes pacbio_* -> no NA facet)
bloods_allPct$sample_num <- as.integer(gsub("\\D", "", bloods_allPct$sample_id))

bloods_allPct <- bloods_allPct[!is.na(sample_num)]
bloods_allPct$sample_id <- factor(
  bloods_allPct$sample_id,
  levels = paste0("sample_", sort(unique(bloods_allPct$sample_num)))
)

## ================= KEEP ONLY TRUE CORNEA–BLOOD PAIRS (for matched plots) =================
## sample_id already set for cecPct; just set it for bloodsPct
bloodsPct$sample_id <- get_sample_id(bloodsPct$sample)
## drop controls / EXP– from matched bloods
bloodsPct <- bloodsPct[!sample_id %in% bad_ids]

allPct <- rbind(cecPct, bloodsPct, fill = TRUE)

# find sample_ids with BOTH cornea and blood
pair_counts <- allPct[, .N, by = .(sample_id, source)]
paired_ids  <- pair_counts[, .N, by = sample_id][N == 2, sample_id]

allPct    <- allPct[sample_id %in% paired_ids]
bloodsPct <- bloodsPct[sample_id %in% paired_ids]

# x labels like "sample_15_cornea" / "sample_15_blood"
allPct$x_label    <- paste0(allPct$sample_id, "_", allPct$source)
bloodsPct$x_label <- paste0(bloodsPct$sample_id, "_", bloodsPct$source)

ordered_ids    <- unique(allPct$sample_id)
ordered_labels <- as.vector(t(outer(ordered_ids, c("cornea","blood"), paste, sep = "_")))
allPct$x_label    <- factor(allPct$x_label, levels = ordered_labels)
bloodsPct$x_label <- factor(bloodsPct$x_label, levels = ordered_labels)

## ================= REVERSE-COMPLEMENT MOTIF ORDER =================
revcomp <- function(seq) {
  complement <- function(base) chartr("ACGT", "TGCA", base)
  paste(rev(sapply(strsplit(seq, "")[[1]], complement)), collapse = "")
}
allPct[, motif_revcomp := sapply(motif, revcomp)]

freq_table   <- allPct[, .(total = sum(mCounts, na.rm = TRUE)), by = motif_revcomp]
ordered_lvls <- freq_table[order(-total)][["motif_revcomp"]]
allPct[, motif_revcomp := factor(motif_revcomp, levels = ordered_lvls)]

## apply same ordering to ALL CECs + ALL bloods
cecPct_all[, motif_revcomp := sapply(motif, revcomp)]
cecPct_all[, motif_revcomp := factor(motif_revcomp, levels = ordered_lvls)]

bloods_allPct[, motif_revcomp := sapply(motif, revcomp)]
bloods_allPct[, motif_revcomp := factor(motif_revcomp, levels = ordered_lvls)]

## and to matched-only data frames
cecPct[, motif_revcomp := factor(sapply(motif, revcomp), levels = ordered_lvls)]
bloodsPct[, motif_revcomp := factor(sapply(motif, revcomp), levels = ordered_lvls)]

## ================= PLOTS =================

# 1) Matched cornea/imm_cornea vs blood per sample
ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_matched_grouped_per_samples.png"),
  plot = ggplot(allPct, aes(x = source, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ sample_id, space = "free_x", scales = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.x  = element_text(size = 13),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "", 
      y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ cornea / immortalised cornea and blood (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 20, height = 6, dpi = 600
)

# 1b) Matched EXP+ CECs only, facetted by sample_id
ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_cec_samples_matched.png"),
  plot = ggplot(allPct[source != "blood"],
                aes(x = source, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ sample_id, space = "free_x", scales = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.x  = element_text(size = 13),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "", 
      y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ cornea / immortalised cornea (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 10, height = 6, dpi = 600
)

# 2) Matched EXP+ bloods only, facetted by sample_id
ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_blood_samples_combined_blood_and_QIAGEN.png"),
  plot = ggplot(allPct[source == "blood"],
                aes(x = source, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ sample_id, space = "free_x", scales = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.x  = element_text(size = 13),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "", y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ bloods (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 10, height = 6, dpi = 600
)

# 3) Matched EXP+ bloods together, with QIAGEN vs other
bloods <- allPct[source == "blood"]
bloods[, bar_label := ifelse(grepl("QIAGEN", sample), "blood_QIAGEN", "blood")]

ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_all_blood_samples.png"),
  plot = ggplot(bloods, aes(x = bar_label, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ sample_id, scales = "free_x", space = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.x  = element_text(size = 13),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "", y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ bloods (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 18, height = 6, dpi = 600
)

# 4) ALL EXP+ bloods (not restricted to matched)
bloods_all <- data.table::copy(bloods_allPct)
bloods_all[, bar_label := ifelse(grepl("QIAGEN", sample), "blood_QIAGEN", "blood")]

ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_all_blood_samples_unmatched.png"),
  plot = ggplot(bloods_all, aes(x = bar_label, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ sample_id, scales = "free_x", space = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.x  = element_text(size = 13),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "", y = "Percentage of motifs against total CTG counts",
      title = "All EXP+ bloods (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 40, height = 6, dpi = 600
)

# 5) ALL EXP+ CECs (not restricted to matched)
ggsave(
  file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_all_cec_samples.png"),
  plot = ggplot(cecPct_all,
                aes(x = bar_label, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ cec_label, scales = "free_x", space = "free_x") +
    paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x   = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      axis.title.x  = element_text(size = 13),
      strip.text.x  = element_text(size = 13, angle = 90),
      axis.title.y  = element_text(size = 13),
      legend.text   = element_text(size = 12),
      legend.title  = element_text(size = 14),
      panel.spacing.x = grid::unit(0.8, "lines")
    ) +
    labs(
      x = "",  # sample IDs in strip; bottom shows "cornea"/"imm_cornea"
      y = "Percentage of motifs against total CTG counts",
      title = "All EXP+ CECs (top 10 CEC interruption motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 14, height = 6, dpi = 600
)

## ================= PDF (optional: left largely as before) =================
pdf(file.path(OUT_DIR, "pct_interruption_motifs_CAG_normed_matched_same_plot2.pdf"))

# Page 1: matched EXP+ CECs
ggplot(cecPct, aes(fill = motif, y = prop, x = sample)) +
  geom_bar(position = "stack", stat = "identity") +
  paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1)) +
  ggtitle("Matched EXP+ CECs (top 10 CEC interruption motifs)") +
  labs(
    x = "\nSample Names",
    y = "Percentage of motifs against total CAG counts\n"
  ) +
  guides(fill = guide_legend(title = "Motif"))

# Page 2: matched cornea + blood
ggplot(allPct, aes(x = x_label, y = prop, fill = motif)) +
  geom_bar(stat = "identity", position = "stack") +
  paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1)) +
  labs(
    x = "Sample (cornea/blood paired)",
    y = "Percentage of motifs against total CAG counts",
    title = "Matched EXP+ cornea and blood samples (top 10 CEC interruption motifs)"
  ) +
  guides(fill = guide_legend(title = "Motif"))

# Page 3: matched EXP+ bloods
ggplot(bloodsPct, aes(fill = motif, y = prop, x = x_label)) +
  geom_bar(position = "stack", stat = "identity") +
  paletteer::scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1)) +
  ggtitle("Matched EXP+ bloods (top 10 CEC interruption motifs)") +
  labs(
    x = "\nSample Names",
    y = "Percentage of motifs against total CAG counts\n"
  ) +
  guides(fill = guide_legend(title = "Motif"))

dev.off()

## ================= OUTPUT TABLES =================
fwrite(exp_dt[, c("sample", "num_cag")],
       file.path(OUT_DIR, "numCAGs_in_longerAlleles.csv"))
fwrite(bloodsPct,
       file.path(OUT_DIR, "percent_interruption_exp_matched_bloods.csv"))
fwrite(cecPct,
       file.path(OUT_DIR, "percent_interruption_exp_matched_cec.csv"))