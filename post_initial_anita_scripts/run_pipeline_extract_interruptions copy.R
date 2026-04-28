#!/usr/bin/env Rscript
library(argparse)

parser <- ArgumentParser()
parser$add_argument("--input", required = TRUE)
parser$add_argument("--output", required = TRUE)
parser$add_argument("--bambase", required = TRUE)
parser$add_argument("--genotyper", required = TRUE)
parser$add_argument("--preset", required = TRUE)
args <- parser$parse_args()

print(args)


# Replace all hardcoded paths with args$input and args$output
base_path <- args$output

library(data.table)
# library(httpgd)
library(ggplot2)
library(ggthemes)
library(stringr)
library(tidyr)


get_motifs <- function(allele) {
    # Step 1: Replace 'CAG' with ':'
    step1 <- str_replace_all(allele, "CAG", ":")

    # Step 2: Replace multiple ':' with a single ':'
    step2 <- str_replace_all(step1, ":+", ":")

    # Check if the resulting string is empty
    if (step2 == "") {
        return(c(""))
    }

    # Split the string by ':' to get individual motifs
    motifs <- str_split(step2, ":")[[1]]
    motifs <- motifs[motifs != ""]


    return(motifs)
}

alleles <- fread(args$input, header = FALSE, col.names = c("gene", "sample_name", "consensus_allele", "sequences", "counts"))


# # List of directories to create
dirs <- c("custom_bed", "motifs", "motifs_per_sample", "motif_table", "phased_reads")

# Create directories if they don't exist
for (dir in dirs) {
    dir_path <- file.path(base_path, dir)
    if (!dir.exists(dir_path)) {
        dir.create(dir_path, recursive = TRUE)
        cat(paste("Created directory:", dir_path, "\n"))
    } else {
        cat(paste("Directory already exists:", dir_path, "\n"))
    }
}




# # create csv file with phasing input

samples <- unique(alleles[, sample_name])
print(samples)


# original method with dir system
# sample_dirs_location <- list.files(args$bambase, full.names = TRUE, recursive = TRUE, pattern = "*.bam.bai")
# sample_dirs <- unlist(lapply(sample_dirs_location, function(x) unlist(strsplit(x, "/")[[1]][11])))
# print(sample_dirs)

# samples <- unlist(lapply(sample_dirs_location, function(x) unlist(strsplit(x, "/")[[1]][12])))


# print(samples)



# there are no sample dirs for the soirted output -> extract h fi is processed here differntly
## Your vector of bam filenames

# print(samples)

## build one folder name per sample, robust to variable token counts
split_tokens <- strsplit(samples, "_")

sample_dirs <- vapply(split_tokens, function(tok) {
  # drop any leading "blood"/"cornea"/"imm" + "sample"/"pacbio"
  drop <- tolower(tok) %in% c("blood","cornea","imm","sample","pacbio")
  tok <- tok[!drop]
  if (length(tok) == 0) return("unknown")
  # keep the rest joined with "_"
  paste(tok, collapse = "_")
}, character(1))

# all_motifs <- c()


for (i in 1:length(samples)) {
    all_motifs <- c()

    mainDir2 <- paste0(base_path, "/motifs")
    subDir2 <- sample_dirs[i]

    if (file.exists(paste(mainDir2, subDir2, sep = "/"))) {
        setwd(file.path(mainDir2, subDir2))
    } else {
        dir.create(file.path(mainDir2, subDir2))
        setwd(file.path(mainDir2, subDir2))
    }

    print(i)
    allele_sequences <- unlist(strsplit(alleles[i, sequences], ","))
    allele_interruption_motif <- unique(unlist(lapply(allele_sequences, get_motifs)))
    all_motifs <- unique(c(all_motifs, allele_interruption_motif))

    write.table(all_motifs, paste0(samples[i], "_all_interruptions_full_sequence.txt"), row.names = FALSE, col.names = FALSE, quote = FALSE)


    motif_table <- data.table(motif = all_motifs)
    motif_table[, motif_length := nchar(motif)]

    motif_table <- motif_table[order(-motif_length)]

    fwrite(motif_table, paste0(samples[i], "_all_interruptions_full_sequence_character_length.txt"))
}

# ADDING PART 2

# find interruptions
process_allele <- function(allele) {
    # Step 1: Replace 'CAG' with ':'
    step1 <- str_replace_all(allele, "CAG", ":")

    # Step 2: Replace multiple ':' with a single ':'
    step2 <- str_replace_all(step1, ":+", ":")

    # Check if the resulting string is empty
    if (step2 == "") {
        return(c("", ""))
    }

    # Split the string by ':' to get individual motifs
    motifs <- str_split(step2, ":")[[1]]
    motifs <- motifs[motifs != ""]

    # Count motifs
    motif_counts <- table(motifs)

    # Order by count (descending)
    motif_counts <- sort(motif_counts, decreasing = TRUE)

    # Create interruption and interruption_count strings
    interruption <- str_c(names(motif_counts), collapse = ":")
    interruption_count <- str_c(motif_counts, collapse = ":")

    return(c(interruption, interruption_count))
}





for (sample in samples) {
    print(sample)
    allele1_count <- as.integer(unlist(strsplit(alleles[sample_name == sample, counts][1], ",")))
    allele1_sequences <- unlist(strsplit(alleles[sample_name == sample, sequences][1], ","))
    allele1_CAG_count <- str_count(allele1_sequences, "CAG")
    # allele1_TRGT_CAG_count <- as.integer(unlist(lapply(allele1_sequences, function(x) nchar(x) / 3)))
    allele1_interruption_motif <- lapply(allele1_sequences, process_allele)

    allele1_dt <- data.table(allele_count = allele1_count, allele_sequences = allele1_sequences, allele_CAG_count = allele1_CAG_count, interruption = allele1_interruption_motif)
    allele1_dt[, allele := "allele1"]


    allele2_count <- as.integer(unlist(strsplit(alleles[sample_name == sample, counts][2], ",")))
    allele2_sequences <- unlist(strsplit(alleles[sample_name == sample, sequences][2], ","))
    allele2_CAG_count <- str_count(allele2_sequences, "CAG")
    # allele2_TRGT_CAG_count <- as.integer(unlist(lapply(allele2_sequences, function(x) nchar(x) / 3)))
    allele2_interruption_motif <- lapply(allele2_sequences, process_allele)

    allele2_dt <- data.table(allele_count = allele2_count, allele_sequences = allele2_sequences, allele_CAG_count = allele2_CAG_count, interruption = allele2_interruption_motif)
    allele2_dt[, allele := "allele2"]

    dt <- rbindlist(list(allele1_dt, allele2_dt))

    idx <- match(sample, samples)               # exact, length 1
    sample_dir <- sample_dirs[idx]

    mainDir <- file.path(base_path, "phased_reads")
    dir.create(file.path(mainDir, sample_dir), showWarnings = FALSE, recursive = TRUE)
    setwd(file.path(mainDir, sample_dir))


    fwrite(dt, paste0("phased_", sample, ".csv"))
}



# # create csv file based on Christina's format
# # have a consistent output per sample




# phased csvs written earlier
location <- list.files(file.path(base_path, "phased_reads"),
                       full.names = TRUE, recursive = TRUE, pattern = "^phased_")

# original
# dt_names <- unlist(lapply(location, function(x) {
#     strsplit(x, "/")[[1]][13]
# }))
# dt_dirs <- unlist(lapply(location, function(x) {
#     strsplit(x, "/")[[1]][12]
# }))


# extracthifi

# Replace the two blocks that use [[1]][14]/[[1]][13] with:
dt_names <- basename(location)                    # e.g. "phased_cornea_sample_15.csv"
dt_dirs  <- basename(dirname(location))           # e.g. "sample_15_FOO"

dt_all <- lapply(location, fread, quote = "")
names(dt_all) <- dt_names

interruption_dt <- data.table(sample = dt_names, motif_list = as.character(NA), count = as.character(NA))


# creating all unique motifs + count per sample -> this can be used for TRGT plot

for (i in 1:length(dt_all)) {
    motif_seq <- dt_all[[i]][interruption != "\"\"|\"\""][, unlist(lapply(allele_sequences, get_motifs))]
    motif_table <- sort(table(motif_seq), decreasing = TRUE)

    # Create interruption and interruption_count strings
    interruption <- names(motif_table)
    interruption_count <- as.integer((motif_table))
    out_dt <- data.table(motif = interruption, motif_count = interruption_count)

    mainDir2 <- paste0(base_path, "/motifs_per_sample")
    subDir2 <- dt_dirs[i]

    if (file.exists(paste(mainDir2, subDir2, sep = "/"))) {
        setwd(file.path(mainDir2, subDir2))
    } else {
        dir.create(file.path(mainDir2, subDir2))
        setwd(file.path(mainDir2, subDir2))
    }

    fwrite(out_dt, paste0("motifs_", dt_names[i]))
}




# now creating a main csv file listing all motifs across the samples

all_csv <- list.files(file.path(base_path, "motifs_per_sample"),
                      full.names = TRUE, recursive = TRUE, pattern = "^motifs_")

sample_names <- basename(all_csv)
sample_names <- stringr::str_remove(sample_names, "\\.csv$")
sample_names <- stringr::str_remove(sample_names, "^motifs_")
sample_names <- stringr::str_remove(sample_names, "^motifs_phased_")

dt_csv <- lapply(all_csv, fread)

names(dt_csv) <- sample_names

summary <- rbindlist(dt_csv, use.names = TRUE, idcol = TRUE)

wide_summary <- dcast(summary, motif ~ .id, value.var = "motif_count", fill = 0)


wide_summary[, total_motif_count := rowSums(.SD), .SDcols = sample_names]

wide_summary <- wide_summary[order(-total_motif_count)]

wide_summary[, number_of_samples_with_motif := rowSums(.SD != 0), .SDcols = sample_names]

setcolorder(wide_summary, c("motif", "total_motif_count", "number_of_samples_with_motif"))

wide_summary <- wide_summary[order(-total_motif_count, number_of_samples_with_motif)]

mainDir2 <- base_path
subDir2 <- "motif_table"

if (file.exists(paste(mainDir2, subDir2, sep = "/"))) {
    setwd(file.path(mainDir2, subDir2))
} else {
    dir.create(file.path(mainDir2, subDir2))
    setwd(file.path(mainDir2, subDir2))
}

fwrite(wide_summary, "all_samples_motif_table.csv")

# print(warnings())
