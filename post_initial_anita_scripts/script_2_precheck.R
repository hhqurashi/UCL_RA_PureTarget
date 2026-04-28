## ==== Script 2 preflight: sanity checks ====

options(warn = 1)  # show warnings as they happen

## ---- 0) Packages -------------------------------------------------------------
pkgs <- c("data.table","stringr","ggplot2","ggthemes","paletteer","dplyr","tidyr")
missing <- pkgs[!sapply(pkgs, requireNamespace, quietly = TRUE)]
if (length(missing)) {
  cat("[WARN] Missing R packages:", paste(missing, collapse=", "),
      "\n      Install with:\n      install.packages(c(",
      paste(sprintf('"%s"', missing), collapse=", "), "))\n\n", sep="")
} else {
  cat("[OK] All required packages are installed.\n")
}

suppressMessages(library(data.table))
suppressMessages(library(stringr))

## ---- 1) Paths ---------------------------------------------------------------
PRJ        <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD"
CUSTOM_OUT <- file.path(PRJ, "results/custom_TRGT/size_wgs")
TRGT_ROOT  <- file.path(PRJ, "results/trgt")
SPANNING   <- file.path(TRGT_ROOT, "spanning")
VCF_SORTED <- file.path(TRGT_ROOT, "vcf_sorted")
ALLELES_TXT<- file.path(TRGT_ROOT, "allele_db/FECD_alleles.txt")
METADATA   <- "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/updated_README_all_samples.csv"

motif_csv_primary   <- file.path(CUSTOM_OUT, "motif_table/all_samples_motif_table.csv")
motif_csv_fallback  <- file.path(CUSTOM_OUT, "per_allele/motif_table/all_samples_motif_table.csv")

for (p in c(PRJ,CUSTOM_OUT,TRGT_ROOT,SPANNING,VCF_SORTED,dirname(ALLELES_TXT))) {
  if (!dir.exists(p)) cat("[WARN] Missing dir:", p, "\n") else cat("[OK] Dir exists:", p, "\n")
}
for (f in c(motif_csv_primary,motif_csv_fallback,ALLELES_TXT,METADATA)) {
  if (!file.exists(f)) cat("[WARN] Missing file:", f, "\n") else cat("[OK] File exists:", f, "\n")
}

## Choose motif table (prefer primary, else fallback)
motif_csv <- if (file.exists(motif_csv_primary)) motif_csv_primary else motif_csv_fallback
if (!file.exists(motif_csv)) stop("[ERROR] No motif table found at expected paths.")

## ---- 2) Load key inputs ------------------------------------------------------
motifs   <- fread(motif_csv)
cat("\n[INFO] Motif table:", motif_csv, "\n",
    "       Rows:", nrow(motifs), " Cols:", ncol(motifs), "\n", sep="")
if (!"motif" %in% names(motifs)) stop("[ERROR] 'motif' column not found in motif table.")

## Columns used later vs. sample columns
reserved_cols <- c("motif","motif_group","number_of_samples_with_motif","total_motif_count")
sample_cols   <- setdiff(names(motifs), reserved_cols)
cat("[INFO] Detected", length(sample_cols), "sample-like columns in motifs table.\n")
cat("       First 8:", paste(head(sample_cols, 8), collapse=", "), "\n")

## Quick look at naming pattern
has_cornea <- any(grepl("^cornea_", sample_cols))
has_blood  <- any(grepl("^blood_", sample_cols))
has_sample_tag <- any(grepl("sample_[0-9]+", sample_cols))
cat("[INFO] Name hints:",
    "cornea_prefix=", has_cornea, "; blood_prefix=", has_blood,
    "; contains 'sample_XX'=", has_sample_tag, "\n")

## Metadata
if (!file.exists(METADATA)) {
  cat("[WARN] Metadata file not found; skipping metadata consistency checks.\n")
  md <- NULL
} else {
  md <- fread(METADATA, select = c("Patient","Sample","bucket","Type"))
  md[, id := paste(Patient, Sample, bucket, sep = "_")]
  cat("[INFO] Metadata rows:", nrow(md), " (unique ids:", uniqueN(md$id), ")\n")
  cat("       Types:", paste(unique(md$Type), collapse=", "), "\n")
}

## ---- 3) Column overlap checks ------------------------------------------------
if (!is.null(md)) {
  ## direct overlap (expect usually none, since your motif cols look like 'cornea_sample_XX')
  direct_overlap <- intersect(sample_cols, md$id)
  cat("[INFO] Direct overlap of motifs columns vs metadata id:", length(direct_overlap), "\n")

  ## compare by extracted sample number (sample_XX) on both sides
  motif_sample_num <- unique(str_extract(sample_cols, "sample_[0-9]+"))
  motif_sample_num <- motif_sample_num[!is.na(motif_sample_num)]

  md_sample_num <- unique(str_extract(md$id, "sample_[0-9]+"))
  md_sample_num <- md_sample_num[!is.na(md_sample_num)]

  inter_nums <- intersect(motif_sample_num, md_sample_num)
  cat("[INFO] Overlap by 'sample_XX': motifs=", length(motif_sample_num),
      " metadata=", length(md_sample_num),
      " intersect=", length(inter_nums), "\n", sep="")

  if (length(inter_nums) == 0) {
    cat("[WARN] No overlap even by sample_XX; check that motif columns really encode sample numbers.\n")
  } else {
    cat("[OK] Sample-number overlap looks sane. Example:",
        paste(head(inter_nums,5), collapse=", "), "\n")
  }

  ## Split motifs columns into blood vs cornea by prefix
  motif_is_blood  <- grepl("^blood_",  sample_cols)
  motif_is_cornea <- grepl("^cornea_", sample_cols)
  cat("[INFO] Motif columns classified as blood:",  sum(motif_is_blood),
      " cornea:", sum(motif_is_cornea),
      " unclassified:", sum(!(motif_is_blood | motif_is_cornea)), "\n")

  ## Metadata counts by Type
  if ("Type" %in% names(md)) {
    cat("[INFO] Metadata Type counts:\n")
    print(table(md$Type, useNA="ifany"))
  }
}

## ---- 4) FECD_alleles and normalization base ---------------------------------
if (!file.exists(ALLELES_TXT)) {
  cat("[WARN] FECD_alleles file not found at", ALLELES_TXT, "\n")
} else {
  alle <- fread(ALLELES_TXT, header = FALSE, sep = "\t",
                col.names = c("gene","sample","consensus","seqs","num"))
  cat("[INFO] FECD_alleles rows:", nrow(alle), " unique samples:", uniqueN(alle$sample), "\n")
  ## Extract 'sample_XX' from FECD table (after stripping any 'sorted_trgt_' prefixes)
  alle$sample_clean <- gsub("^sorted_trgt_cornea_|^sorted_trgt_", "", alle$sample)
  alle$sample_num   <- str_extract(alle$sample_clean, "sample_[0-9]+")
  cat("[INFO] FECD_alleles contains sample_XX count:", uniqueN(alle$sample_num), "\n")

  ## Compute num_cag for a small random subset to catch parsing issues
  parse_num_cag <- function(reps, num) {
    cags <- unlist(strsplit(reps, ","))
    nums <- suppressWarnings(as.numeric(unlist(strsplit(num, ","))))
    if (length(cags) != length(nums)) return(NA_real_)
    cag_counts <- vapply(cags, function(x) stringr::str_count(x, "CAG"), numeric(1))
    sum(nums * cag_counts)
  }
  idx <- sample(seq_len(nrow(alle)), min(10, nrow(alle)))
  test_vals <- mapply(parse_num_cag, alle$seqs[idx], alle$num[idx])
  if (any(is.na(test_vals))) {
    cat("[WARN] num_cag parsing produced NA for some rows in FECD_alleles subset.\n")
  } else {
    cat("[OK] num_cag parsing looks fine on subset.\n")
  }
}

## ---- 5) Check presence of spanning BAMs and VCFs ----------------------------
## For each motifs sample column, try to locate a matching TRGT spanning BAM:
## pattern: */sorted_trgt_<sample>.spanning.bam
if (dir.exists(SPANNING)) {
  bam_files <- list.files(SPANNING, pattern="\\.spanning\\.bam$", recursive=TRUE, full.names=TRUE)
  bam_basen <- sub("\\.spanning\\.bam$","", basename(bam_files))
  bam_names <- sub("^sorted_trgt_", "", bam_basen)

  motif_samples <- sample_cols
  motif_samples_simplified <- sub("^sorted_trgt_", "", motif_samples) # harmless if absent

  found_bam <- motif_samples_simplified %in% bam_names
  cat("[INFO] BAM mapping: matched", sum(found_bam), "of", length(motif_samples_simplified), "motif columns.\n")
  if (sum(found_bam) == 0) {
    cat("[WARN] Could not match any motif columns to TRGT spanning BAMs by name.\n")
    cat("       Example motif columns:", paste(head(motif_samples_simplified,5), collapse=", "), "\n")
    cat("       Example BAM names    :", paste(head(bam_names,5), collapse=", "), "\n")
  }
} else {
  cat("[WARN] Spanning dir not found; skipping BAM matching.\n")
}

## For VCF presence (best-effort): base name without ".spanning.bam" under vcf_sorted/<sample_dir>/
if (dir.exists(VCF_SORTED)) {
  vcf_files <- list.files(VCF_SORTED, pattern="\\.vcf\\.gz$", recursive=TRUE, full.names=TRUE)
  vcf_basen <- sub("\\.vcf\\.gz$","", basename(vcf_files))
  vcf_names <- vcf_basen
  ## TRGT v4 naming usually mirrors the BAM basename
  approx_match <- 0
  if (exists("bam_basen")) {
    approx_match <- sum(bam_basen %in% vcf_names)
    cat("[INFO] VCF mapping (via BAM basenames): matched", approx_match, "BAM <-> VCF pairs.\n")
  } else {
    cat("[INFO] Skipped VCF mapping because BAM listing was unavailable.\n")
  }
} else {
  cat("[WARN] VCF dir not found; skipping VCF matching.\n")
}

## ---- 6) CGG-family collapse pre-check ---------------------------------------
cgg_count <- sum(grepl("^((CGG)+)$", motifs$motif))
if (cgg_count == 0) {
  cat("[WARN] No exact CGG-family motifs detected (e.g., 'CGG','CGGCGG'). Collapse step will do nothing.\n")
} else {
  cat("[OK] CGG-family motifs detected:", cgg_count, "\n")
}

## ---- 7) Palette availability -------------------------------------------------
if (!"paletteer" %in% missing) {
  ok_pal <- TRUE
  tryCatch({
    suppressWarnings(paletteer::paletteer_d("ggthemes::Superfishel_Stone"))
  }, error=function(e){ ok_pal <<- FALSE })
  if (ok_pal) cat("[OK] Palette 'ggthemes::Superfishel_Stone' available via paletteer.\n")
  else       cat("[WARN] Palette 'ggthemes::Superfishel_Stone' not found. Check ggthemes/paletteer versions.\n")
}

## ---- 8) Matched samples used in plots ---------------------------------------
matched_samples <- c("sample_15","sample_16","sample_17","sample_20","sample_21","sample_24")
present_matched <- matched_samples %in% unique(str_extract(sample_cols, "sample_[0-9]+"))
cat("[INFO] Matched-sample presence in motif columns:\n")
print(data.table(sample=matched_samples, present=present_matched))

## ---- 9) Final summary --------------------------------------------------------
cat("\n===== SUMMARY =====\n")
if (length(missing)) cat("- Missing packages:", paste(missing, collapse=", "), "\n")
cat("- Motif table columns (sample-like):", length(sample_cols), "\n")
if (!is.null(md)) {
  cat("- Direct motifs-vs-metadata id overlap:", length(direct_overlap), "\n")
  cat("- Overlap by sample_XX:", length(inter_nums), "\n")
}
if (file.exists(ALLELES_TXT)) {
  cat("- FECD_alleles rows:", nrow(alle), " unique samples:", uniqueN(alle$sample_clean), "\n")
}
cat("===================\n")