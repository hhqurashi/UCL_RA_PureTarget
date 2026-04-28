library(data.table)
library(seqinr)

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 2) {
  stop("Usage: Rscript 02c_within_repeat_make_fasta.R <input_csv> <output_fasta>")
}

input_csv <- args[1]
output_fasta <- args[2]

csv <- fread(input_csv, header = FALSE)
write.fasta(as.list(csv$V2), names = csv$V1, file.out = output_fasta)