#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  stop("Usage: Rscript 07_flanking_within_sample_diff.R <tissue: cec|blood> <project_root>")
}

tissue <- args[1]
PRJ    <- args[2]

if (!(tissue %in% c("cec", "blood"))) {
  stop("tissue must be 'cec' or 'blood'")
}

cpg_root <- file.path(PRJ, "data/methylation_pipeline/4_cpgtools/ref_sites_only", tissue)
out_root <- file.path(PRJ, "outputs", "methylation_plots", "within_sample_diff", tissue)
dir.create(out_root, recursive = TRUE, showWarnings = FALSE)

cpgtools <- list.files(cpg_root, pattern = "combined.bed$", recursive = TRUE, full.names = TRUE)

if (length(cpgtools) == 0) {
  stop("No combined.bed files found under: ", cpg_root)
}

exp    <- cpgtools[grep("_1_cpg.*combined.bed$", cpgtools)]
nexp   <- cpgtools[grep("_0_cpg.*combined.bed$", cpgtools)]
expInt <- cpgtools[grep("_expInt_cpg.*combined.bed$", cpgtools)]

if (length(nexp) == 0 || length(exp) == 0) {
  stop("Need at least _0 and _1 CpGtools outputs under: ", cpg_root)
}

sample_labels <- basename(dirname(nexp))
sample_labels <- sub("_0$", "", sample_labels)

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

for (i in seq_along(sample_labels)) {
  label <- sample_labels[i]
  message("[INFO] ", label)

  r0_path   <- nexp[grep(paste0("^", label, "_0$"), basename(dirname(nexp)))]
  r1_path   <- exp[grep(paste0("^", label, "_1$"), basename(dirname(exp)))]
  rInt_path <- expInt[grep(paste0("^", label, "_expInt$"), basename(dirname(expInt)))]

  if (length(r0_path) == 0 || length(r1_path) == 0) {
    message("[WARN] Missing _0 or _1 for ", label, " -- skipping")
    next
  }

  r0 <- read_cpg_bed(r0_path, "non_expanded")
  r1 <- read_cpg_bed(r1_path, "all_expanded")

  if (is.null(r0) || is.null(r1)) {
    message("[WARN] Empty _0 or _1 CpG BED for ", label, " -- skipping")
    next
  }

  dt <- left_join(r0, r1, by = "begin")

  if (length(rInt_path) > 0) {
    rInt <- read_cpg_bed(rInt_path, "expanded_w_interruptions")
    if (!is.null(rInt) && nrow(rInt) > 0) {
      dt <- left_join(dt, rInt, by = "begin")
    }
  }

  dt <- dt %>% mutate(across(everything(), as.double))

  # absolute differences
  dt$exp_nexp <- abs(dt$all_expanded - dt$non_expanded)

  if ("expanded_w_interruptions" %in% names(dt)) {
    dt$exp_expInt  <- abs(dt$all_expanded - dt$expanded_w_interruptions)
    dt$expInt_nexp <- abs(dt$expanded_w_interruptions - dt$non_expanded)
  }

  # Main NZ-style plot: expanded vs non-expanded
  pdf(file.path(out_root, paste0(label, ".pdf")), width = 12, height = 6)

  p_main <- ggplot(dt, aes(x = begin, y = exp_nexp)) +
    geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = Inf),
              fill = "#EBEBEB", color = "transparent") +
    geom_rect(aes(xmin = 55586251, xmax = 55586469, ymin = 0, ymax = Inf),
              fill = "#FFE7BA", color = "transparent") +
    geom_line(color = "black") +
    ggtitle(paste("Absolute methylation difference between expanded and non-expanded reads -", label)) +
    xlab("start CpG site (-ve strand)") +
    ylab("Absolute methylation difference") +
    scale_x_reverse() +
    theme_bw()

  print(p_main)

  # Optional extra pages for CEC when expInt exists
  if ("exp_expInt" %in% names(dt)) {
    p2 <- ggplot(dt, aes(x = begin, y = exp_expInt)) +
      geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = Inf),
                fill = "#EBEBEB", color = "transparent") +
      geom_rect(aes(xmin = 55586251, xmax = 55586469, ymin = 0, ymax = Inf),
                fill = "#FFE7BA", color = "transparent") +
      geom_line(color = "black") +
      ggtitle(paste("Absolute methylation difference between expanded and expanded-with-interruptions reads -", label)) +
      xlab("start CpG site (-ve strand)") +
      ylab("Absolute methylation difference") +
      scale_x_reverse() +
      theme_bw()

    print(p2)

    p3 <- ggplot(dt, aes(x = begin, y = expInt_nexp)) +
      geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = Inf),
                fill = "#EBEBEB", color = "transparent") +
      geom_rect(aes(xmin = 55586251, xmax = 55586469, ymin = 0, ymax = Inf),
                fill = "#FFE7BA", color = "transparent") +
      geom_line(color = "black") +
      ggtitle(paste("Absolute methylation difference between expanded-with-interruptions and non-expanded reads -", label)) +
      xlab("start CpG site (-ve strand)") +
      ylab("Absolute methylation difference") +
      scale_x_reverse() +
      theme_bw()

    print(p3)
  }

  dev.off()
}

message("[DONE] Within-sample difference plots written to: ", out_root)