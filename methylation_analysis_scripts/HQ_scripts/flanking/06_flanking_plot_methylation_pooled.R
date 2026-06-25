#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 06_flanking_plot_methylation_pooled.R <tissue: cec|blood> <project_root>")
}

tissue <- args[1]
PRJ    <- args[2]

if (!(tissue %in% c("cec", "blood"))) {
  stop("tissue must be 'cec' or 'blood'")
}

cpg_root <- file.path(PRJ, "data/methylation_pipeline/4_cpgtools/ref_sites_only", tissue)
out_root <- file.path(PRJ, "outputs", "methylation_plots", "line_graphs")
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

# CTG18.1 repeat interval used as a visual guide within the highlighted DMR.
repeat_start <- 55586153
repeat_end   <- 55586229
dmr_start    <- 55586065
dmr_end      <- 55586445

legend_colours_cec <- c(
  non_expanded = "#43CD80",
  all_expanded = "#836FFF",
  expanded_w_interruptions = "#FF6347"
)

legend_colours_blood <- c(
  non_expanded = "#43CD80",
  all_expanded = "#836FFF"
)

legend_labels <- c(
  non_expanded = "Non-expanded",
  all_expanded = "Expanded",
  expanded_w_interruptions = "Expanded with interruptions"
)

read_cpg_bed <- function(path, value_name) {
  if (!file.exists(path) || file.info(path)$size == 0) {
    return(NULL)
  }

  dt <- fread(
    path,
    header = FALSE,
    select = c(2, 4),
    col.names = c("begin", value_name),
    sep = "\t"
  )

  if (is.null(dt) || nrow(dt) == 0) {
    return(NULL)
  }

  dt
}

if (tissue == "cec") {
  nexp_path   <- file.path(cpg_root, "merged_hifi_expCEC_trgt_jasmine_0", "merged_hifi_expCEC_trgt_jasmine_0_cpg.combined.bed")
  exp_path    <- file.path(cpg_root, "merged_hifi_expCEC_trgt_jasmine_1", "merged_hifi_expCEC_trgt_jasmine_1_cpg.combined.bed")
  expInt_path <- file.path(cpg_root, "merged_hifi_expCEC_trgt_jasmine_interrupted", "merged_hifi_expCEC_trgt_jasmine_interrupted_cpg.combined.bed")

  nexp   <- read_cpg_bed(nexp_path, "non_expanded")
  exp    <- read_cpg_bed(exp_path, "all_expanded")
  expInt <- read_cpg_bed(expInt_path, "expanded_w_interruptions")

  if (is.null(nexp) || is.null(exp)) {
    stop("Missing pooled CEC _0 or _1 CpG BED files")
  }

  setkey(nexp, begin)
  setkey(exp, begin)
  dt <- nexp[exp]

  if (!is.null(expInt)) {
    setkey(expInt, begin)
    dt <- dt[expInt]
  }

  dt_long <- data.table::melt(
    dt,
    id.vars = "begin",
    measure.vars = intersect(c("non_expanded", "all_expanded", "expanded_w_interruptions"), names(dt))
  )

  pdf(file.path(out_root, "merged_HiFi_expCEC_methylation_trends_ref_sites.pdf"), width = 12, height = 6)
  p <- ggplot(dt_long, aes(x = begin, y = value, colour = variable)) +
    geom_rect(
      aes(xmin = dmr_start, xmax = dmr_end, ymin = 0, ymax = 100),
      fill = "#FFE7BA",
      color = "transparent"
    ) +
    geom_vline(
      xintercept = c(repeat_start, repeat_end),
      colour = "#4D4D4D",
      linetype = "dashed",
      linewidth = 0.45,
      alpha = 0.75
    ) +
    geom_line() +
    ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ CEC") +
    xlab("start CpG site (-ve strand)") +
    ylab("Percent methylation") +
    ylim(0, 100) +
    scale_x_reverse() +
    scale_color_manual(
      name = NULL,
      values = legend_colours_cec,
      breaks = names(legend_colours_cec),
      labels = legend_labels[names(legend_colours_cec)]
    ) +
    theme_bw()
  print(p)
  dev.off()

} else if (tissue == "blood") {
  nexp_path <- file.path(cpg_root, "merged_hifi_expBlood_trgt_jasmine_0", "merged_hifi_expBlood_trgt_jasmine_0_cpg.combined.bed")
  exp_path  <- file.path(cpg_root, "merged_hifi_expBlood_trgt_jasmine_1", "merged_hifi_expBlood_trgt_jasmine_1_cpg.combined.bed")

  nexp <- read_cpg_bed(nexp_path, "non_expanded")
  exp  <- read_cpg_bed(exp_path, "all_expanded")

  if (is.null(nexp) || is.null(exp)) {
    stop("Missing pooled Blood _0 or _1 CpG BED files")
  }

  setkey(nexp, begin)
  setkey(exp, begin)
  dt <- nexp[exp]

  dt_long <- data.table::melt(
    dt,
    id.vars = "begin",
    measure.vars = c("non_expanded", "all_expanded")
  )

  pdf(file.path(out_root, "merged_HiFi_expBlood_methylation_trends_ref_sites.pdf"), width = 12, height = 6)
  p <- ggplot(dt_long, aes(x = begin, y = value, colour = variable)) +
    geom_rect(
      aes(xmin = dmr_start, xmax = dmr_end, ymin = 0, ymax = 100),
      fill = "#FFE7BA",
      color = "transparent"
    ) +
    geom_vline(
      xintercept = c(repeat_start, repeat_end),
      colour = "#4D4D4D",
      linetype = "dashed",
      linewidth = 0.45,
      alpha = 0.75
    ) +
    geom_line() +
    ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ Bloods") +
    xlab("start CpG site (-ve strand)") +
    ylab("Percent methylation") +
    ylim(0, 100) +
    scale_x_reverse() +
    scale_color_manual(
      name = NULL,
      values = legend_colours_blood,
      breaks = names(legend_colours_blood),
      labels = legend_labels[names(legend_colours_blood)]
    ) +
    theme_bw()
  print(p)
  dev.off()
}

message("[DONE] Pooled flanking methylation plot written to: ", out_root)