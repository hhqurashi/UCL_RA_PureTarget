library(data.table)
library(seqinr)

## to make one fasta per sample
read_paths <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/expReads", pattern = ".csv", full.names = TRUE)

reads <- lapply(read_paths, function(x) {
            a <- fread(x, header = FALSE)
            a$sample <- strsplit(basename(x), "[.]")[[1]][1]
            a$readName <- paste(a$V1, a$sample, sep = "-")
            return(a)
        }
    )

all_reads <- rbindlist(reads)



## or to make one fasta file from one csv
csv <- fread("~/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/merged_hifi_expCEC_trgt.csv", header = FALSE)
write.fasta(as.list(csv$V2), names = csv$V1, file.out = "~/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/merged_hifi_expCEC_trgt.fasta")