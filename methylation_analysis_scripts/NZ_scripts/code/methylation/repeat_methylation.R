library(data.table)
library(stringr)
library(dplyr)
library(purrr)
library(ggplot2)
library(tidyr)
library(ggrepel)
library(Biostrings)

tsv <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq/merged_hifi_expCEC_trgt_jasmine_notSimplified_noSupp.tcf4.cpg.tsv", select = c("fiber", "ref_5mC")) #, select = c("fiber", "total_5mC_bp")

reads <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/merged_hifi_expCEC_trgt.csv", header = FALSE, col.names = c("fiber", "fiber_sequence"))

int_reads <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/interrupted_read_ids.txt", header = FALSE, col.names = "fiber")

tsv <- left_join(tsv, reads, by = "fiber")
tsv$read_length <- nchar(tsv$fiber_sequence) # get TRGT read length

int_exp <- tsv[fiber %in% int_reads$fiber] # get interrupted reads only

# manually count the number of CpG sites, just in case the fiberseq output includes CpG sites in flanking region as well
cpg_sites <- int_exp[, c("fiber", "ref_5mC")] %>% separate_longer_delim(ref_5mC, delim = ",") 
cpg_sites$ref_5mC <- as.numeric(cpg_sites$ref_5mC)
repeat_cpg <- cpg_sites %>% filter(ref_5mC == -1) # chr18	55584812	55589725	TCF4 repeat reference coordinates (some CpG sites might fall in here) | (ref_5mC >= 55584812 & ref_5mC <= 55589725)
numCpG <- as.data.table(table(repeat_cpg$fiber))
names(numCpG) <- c("fiber", "numCpG")


# can use Biostrings::longestConsecutive() to get longest consecutive sequence, but it can only count one letter so convert the motifs of interest to a single letter:
# CGG = X
# CAGCGG = Y
# CAG = Z

int_exp$motifs <- gsub("CAGCGG", "Y", int_exp$fiber_sequence) # do the CAGCGG first, otherwise the CGG in CAGCGG will also get converted and we would lose all the CAGCGG motifs
int_exp$motifs <- gsub("CGG", "X", int_exp$motifs)
int_exp$motifs <- gsub("CAG", "Z", int_exp$motifs) 

int_exp$longest_CGG <- longestConsecutive(int_exp$motifs, "X") # CGG
int_exp$longest_CAGCGG <- longestConsecutive(int_exp$motifs, "Y") # CAGCGG
int_exp$longest_CAG <- longestConsecutive(int_exp$motifs, "Z") # CAG

uniq_reads <- unique(int_exp[,c("fiber", "longest_CGG", "read_length", "longest_CAGCGG", "longest_CAG")])
uniq_reads <- left_join(uniq_reads, numCpG, by = "fiber")

uniq_reads$longest_CAGCGG_2 <- uniq_reads$longest_CAGCGG^2

uniq_reads$avg_meth <- uniq_reads$numCpG / uniq_reads$read_length


j <- order(uniq_reads$longest_CAGCGG)

a <- lm(numCpG ~ longest_CAGCGG + read_length, data = uniq_reads)

# b <- lm(avg_meth ~ longest_CAGCGG, data = uniq_reads) # this seems worse

d <- lm(log(numCpG) ~ log(longest_CAGCGG) + log(read_length), data = uniq_reads) 
c <- loess(numCpG ~ longest_CAGCGG, data = uniq_reads)

pdf("/home/nchai/NiuzhengChai/within_repeat_scatterplots.pdf")
plot(uniq_reads$longest_CAGCGG, uniq_reads$numCpG)
plot(uniq_reads$longest_CGG, uniq_reads$numCpG)
plot(uniq_reads$read_length, uniq_reads$numCpG)
plot(uniq_reads$longest_CAGCGG, uniq_reads$read_length)
# plot(uniq_reads$longest_CAGCGG, uniq_reads$avg_meth)
# abline(a)
# # plot(uniq_reads$longest_CAGCGG, uniq_reads$avg_meth)
# # lines(uniq_reads$longest_CAGCGG[j], b$fitted[j], col = "blue")
# # hist((uniq_reads$numCpG))
# par(mfrow=c(2,2))
# plot(a)
# plot(d)
# # plot(b)
# par(mfrow=c(1,1))
dev.off()


cor(uniq_reads$longest_CAGCGG, uniq_reads$numCpG, method = "spearman")
