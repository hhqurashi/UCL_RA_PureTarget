library(data.table)
library(stringr)
library(tidyr)
library(dplyr)
library(purrr)
library(ggplot2)
library(ggrepel)
library(ggfortify)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 3) {
  stop("Usage: Rscript 03_within_repeat_plot_methylation.R <manifest.csv> <TISSUE> <project_root>")
}

manifest_csv <- args[1]
TISSUE <- args[2]
PRJ <- args[3]

tissue_lc <- tolower(TISSUE)

###########################################
# line graph equivalent of waterfall plot #
###########################################

## get the correct fiberseq files (with supp. alignment)
files <- list.files(
  file.path(PRJ, "data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq"),
  pattern = ".tsv.gz",
  recursive = FALSE,
  full.names = TRUE
)

## read in TRGT phasing
a0 <- fread(
  file.path(PRJ, "data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing",
            tissue_lc, paste0("merged_hifi_exp", TISSUE, "_reads_0.txt")),
  header = FALSE
)

a1 <- fread(
  file.path(PRJ, "data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing",
            tissue_lc, paste0("merged_hifi_exp", TISSUE, "_reads_1.txt")),
  header = FALSE
)

aInt_path <- file.path(
  PRJ,
  paste0("data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_exp", TISSUE, "/interrupted_read_ids.txt")
)

if (file.exists(aInt_path) && file.info(aInt_path)$size > 0) {
  aInt <- fread(aInt_path, header = FALSE)
} else {
  aInt <- data.table(V1 = character())
}

## select only the samples in the manifest
manifest <- fread(manifest_csv, header = FALSE, strip.white = TRUE)
sample_labels <- trimws(manifest$V1)

selected_files <- files[vapply(files, function(x) {
  any(vapply(sample_labels, function(lbl) grepl(lbl, basename(x), fixed = TRUE), logical(1)))
}, logical(1))]

if (length(selected_files) == 0) {
  stop("No fiberseq files matched the sample labels in the manifest.")
}

exp <- lapply(selected_files, function(x) {
  a <- fread(x, select = c("st", "en", "fiber", "ref_5mC", "5mC"))
  b <- a[ref_5mC != "."]
  return(b)
})

## merge together into one file
merged <- rbindlist(exp)

makebed <- function(x) {
  bed <- data.table(read = x$fiber, start = as.numeric(x$st), cg_base = x$"5mC")

  bed_split <- bed %>%
    separate_longer_delim(cg_base, delim = ",") %>%
    mutate(cg_base = as.numeric(cg_base))

  rmNA <- na.omit(bed_split)

  return(as.data.table(rmNA))
}

bed <- makebed(merged)

## add phasing column based on TRGT
bed_phased <- bed %>% mutate(phase = case_when(
  read %in% a0$V1 ~ "nEXP",
  read %in% aInt$V1 ~ "Int",
  .default = "exp"
))

## select columns to count 5mC CpG sites
pos <- bed_phased[, c("read", "cg_base", "phase")]
pos_subset <- pos[phase %in% c("nEXP", "Int")]
pos_subset2 <- pos[phase %in% c("exp", "Int")]

## Cannot get percentage methylation for each CpG site since it's read level data and there are lots of unique 5mC sites - so bin them by 1000bp and count that way
pos_count <- pos %>%
  mutate(
    bin = cut(
      cg_base,
      breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000),
      right = FALSE,
      include.lowest = TRUE,
      dig.lab = 8
    )
  ) %>%
  count(read, bin, phase)

pos_sub_count <- pos_subset %>%
  mutate(
    bin = cut(
      cg_base,
      breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000),
      right = FALSE,
      include.lowest = TRUE,
      dig.lab = 8
    )
  ) %>%
  count(read, bin, phase)

pos_sub_count2 <- pos_subset2 %>%
  mutate(
    bin = cut(
      cg_base,
      breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000),
      right = FALSE,
      include.lowest = TRUE,
      dig.lab = 8
    )
  ) %>%
  count(read, bin, phase)

out_dir <- file.path(PRJ, "outputs/methylation_plots/line_graphs/within_repeat")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pdf(file.path(out_dir, paste0("within_repeat_", TISSUE, ".pdf")), width = 12, height = 6)

ggplot(pos_count, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust = 1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position")

ggplot(pos_sub_count, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust = 1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position")

ggplot(pos_sub_count2, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust = 1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position")

dev.off()