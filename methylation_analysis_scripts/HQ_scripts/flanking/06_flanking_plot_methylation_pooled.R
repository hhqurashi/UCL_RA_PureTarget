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
    geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100),
              fill = "#EBEBEB", color = "transparent") +
    geom_rect(aes(xmin = 55586065, xmax = 55586445, ymin = 0, ymax = 100),
              fill = "#FFE7BA", color = "transparent") +
    geom_line() +
    ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ CEC") +
    xlab("start CpG site (-ve strand)") +
    ylab("Percent methylation") +
    ylim(0, 100) +
    scale_x_reverse() +
    scale_color_manual(values = c("#43CD80", "#836FFF", "#FF6347")) +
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
    geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100),
              fill = "#EBEBEB", color = "transparent") +
    geom_rect(aes(xmin = 55586065, xmax = 55586445, ymin = 0, ymax = 100),
              fill = "#FFE7BA", color = "transparent") +
    geom_line() +
    ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ Bloods") +
    xlab("start CpG site (-ve strand)") +
    ylab("Percent methylation") +
    ylim(0, 100) +
    scale_x_reverse() +
    scale_color_manual(values = c("#43CD80", "#836FFF")) +
    theme_bw()
  print(p)
  dev.off()
}

message("[DONE] Pooled flanking methylation plot written to: ", out_root)