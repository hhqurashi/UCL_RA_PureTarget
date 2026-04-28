#!/usr/bin/env Rscript
suppressWarnings(suppressMessages({
  library(data.table)
}))

args <- commandArgs(trailingOnly = TRUE)
md_path <- if (length(args) >= 1) args[1] else {
  stop("Usage: Rscript diagnose_metadata.R /path/to/updated_README_all_samples_genotypes.csv")
}

if (!file.exists(md_path)) stop("File not found: ", md_path)
cat("[FILE]", md_path, "\n")
cat("[SIZE]", file.info(md_path)$size, "bytes\n\n")

# --- show raw first line (header) + delimiter counts
con <- file(md_path, open = "rb")
raw_blob <- readBin(con, what = "raw", n = 4096)
close(con)
nl <- which(raw_blob %in% as.raw(10))[1]
header_raw <- if (!is.na(nl)) raw_blob[1:(nl - 1)] else raw_blob

has_bom <- length(header_raw) >= 3 && all(header_raw[1:3] == as.raw(c(0xEF, 0xBB, 0xBF)))
cat("[BOM]", has_bom, "\n")
hex <- paste0(toupper(format(header_raw)), collapse = " ")
hdr <- rawToChar(header_raw)
cat("[RAW HEADER HEX]\n", hex, "\n", sep = "")
cat("[RAW HEADER CHARS]\n", hdr, "\n\n", sep = "")

count_char <- function(s, ch) length(gregexpr(ch, s, fixed = TRUE)[[1]][gregexpr(ch, s, fixed = TRUE)[[1]] > 0])
cat("[DELIMS IN HEADER] commas=", count_char(hdr, ","), " tabs=", count_char(hdr, "\t"),
    " semicolons=", count_char(hdr, ";"), "\n\n", sep="")

# --- try three modes
modes <- list(
  auto = list(sep = NULL),
  csv  = list(sep = ","),
  tsv  = list(sep = "\t")
)

canon <- function(x) tolower(gsub("[^a-z0-9]+", "_", trimws(x)))
req   <- c("patient","sample","bucket","type")

for (m in names(modes)) {
  cat("===== TRY:", m, "=====\n")
  dt <- tryCatch(
    fread(md_path, sep = modes[[m]]$sep, header = TRUE,
          check.names = FALSE, strip.white = FALSE,
          na.strings = c("", "NA", "NaN")),
    error = function(e) e
  )
  if (inherits(dt, "error")) {
    cat("[ERR]", dt$message, "\n\n"); next
  }
  nm <- names(dt)
  cat("[OK] nrow=", nrow(dt), " ncol=", ncol(dt), "\n", sep = "")
  show <- data.table(
    idx = seq_along(nm),
    raw = nm,
    trimmed = trimws(nm),
    canon = canon(nm),
    non_ascii = sapply(nm, function(x) any(charToRaw(x) > as.raw(127)))
  )
  print(show)
  present <- req %in% show$canon
  cat("required:", paste(req, present, sep="=", collapse=", "), "\n")
  if (all(present)) {
    idx <- match(req, show$canon)
    setnames(dt, old = nm[idx], new = c("Patient","Sample","bucket","Type"))
    cat("[Type table]\n"); print(table(dt$Type, useNA = "ifany"))
    cat("[Example rows]\n"); print(head(dt[, .(Patient, Sample, bucket, Type)]))
  }
  cat("\n")
}