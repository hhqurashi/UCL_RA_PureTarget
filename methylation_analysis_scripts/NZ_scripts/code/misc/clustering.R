library(data.table)
library(stringr)
library(tidyr)
library(dplyr)
library(purrr)
library(ggplot2)
library(seqinr)
library(mclust)
library(DECIPHER)


################################################
# Make FASTA files of CEC reads for clustering #
################################################

read_paths <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/expReads", pattern = ".csv", full.names = TRUE)

reads <- lapply(read_paths, function(x) {
            a <- fread(x, header = FALSE)
            a$sample <- strsplit(basename(x), "[.]")[[1]][1]
            a$readName <- paste(a$V1, a$sample, sep = "-")
            return(a)
        }
    )

all_reads <- rbindlist(reads)

csv <- fread("~/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/merged_hifi_expCEC_trgt.csv", header = FALSE)


write.fasta(as.list(csv$V2), names = csv$V1, file.out = "~/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/merged_hifi_expCEC_trgt.fasta")


#########################
# Clusterize (DECIPHER) #
#########################

# specify the path to the FASTA file (in quotes)
fas <- "/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/hifi_all_cecEXP_reads.fasta"
# load the sequences from the file# change "DNA" to "RNA" or "AA" as needed
seqs <- readDNAStringSet(fas)
# look at some of the sequences (optional)
seqs
# cluster the sequences
clusters <- Clusterize(seqs,
    cutoff=0.98, # < 50% distant
    singleLinkage=FALSE,
    maskRepeats = FALSE,
    minCoverage=0.65, # > 50% coverage
    processors=24,
    penalizeGapLetterMatches = TRUE) # use all CPUs

t <- table(clusters)
t

clustdt <- data.table(read = rownames(clusters), cluster = clusters$cluster)
fwrite(clustdt, "/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/hifi_all_cecEXP_reads_clusters.csv")

# c1 <- clustdt[cluster == 5]
# c2 <- clustdt[cluster == 2]
# c3 <- clustdt[cluster == 3]
c4 <- clustdt[cluster == 17]

# c1_reads <- str_split_i(c1$read, "-", 1)
# c2_reads <- str_split_i(c2$read, "-", 1)
# c3_reads <- str_split_i(c3$read, "-", 1)
c4_reads <- str_split_i(c4$read, "-", 1)

fwrite(as.data.frame(c4_reads), "/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/subset_jasmine_bams/c4_reads.txt", col.names = FALSE)



#########################
# Plot mmseqs2 clusters #
#########################

tsv <- fread("~/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/mmseqs2/expReads_cluster.tsv", header = FALSE, sep = "\t")

uniq <- as.data.frame(unique(tsv$V1))

# seeds <- uniq[sample(nrow(uniq), 1000), ]

# fwrite(as.data.frame(seeds), "~/NiuzhengChai/pure-target/data/methylation_pipeline/cluster_by_sequence/mmseqs2/seed_reads.txt")

tsv <- transform(tsv,id=as.numeric(factor(V1)))

pdf("/home/nchai/projects/pure-target/mmseq.pdf")
hist(tsv$id, breaks = 57)
dev.off()



###########################
# Hierarchical clustering #
###########################

bed_all <- fread(paste0(outdir, "/nz_methylation_matrix/beds/", sample, "_relative_CG_pos.csv"))

# bed <- bed_all[start >= 55586153 & start <= 55586229]
trgt <- fread("/home/nchai/projects/pure-target/trgt_phasing.csv")
names(trgt) <- c("read", "phase")
trgt <- trgt[phase == 1]

bed <- inner_join(trgt, bed_all, by = c("read"))

pos <- bed[,c("read", "cg_pos")]

mat <- table(pos$read, pos$cg_pos)

matdf <- as.data.frame.matrix(mat)
# rownames(matdf) <- mat$fiber

dists <- dist(matdf, method = "binary") # calculate jaccard distance, better for binary data
hc <- hclust(dists, method = "single") # single-linkage clustering

# dendrogram
pdf("/home/nchai/projects/pure-target/dendrogram.pdf")
plot(hc, labels = FALSE)
rect.hclust(hc, k = 3)
dev.off()

clusters <- as.data.frame(cutree(hc, k = 2)) # see which read is which cluster
names(clusters) <- "cluster"
table(clusters) # tabulate number of reads per cluster
clusters$read <- rownames(clusters)

# fwrite(clusters, "/home/nchai/projects/pure-target/c15_clust.txt", row.names = TRUE)

# scatterplot
mds <- cmdscale(dists, k = 2) # multidimensional scaling to make 2D plotting possible
mds_df <- as.data.frame(mds)
mds_df$read <- rownames(mds_df)

mds_df <- left_join(mds_df, clusters, by = "read")
mds_df$cluster <- as.factor(mds_df$cluster)

fwrite(mds_df, "/home/nchai/projects/pure-target/c15_clust.txt")

pdf("/home/nchai/projects/pure-target/cluster.pdf")
ggplot(mds_df, aes(x = V1, y = V2)) +
    geom_jitter(aes(colour = cluster), width = 0.05, height = 0.05) +
    theme_minimal() +
    theme(plot.margin = unit(c(0.5, 0.5, 0.5, 0.5), "cm")) +
    labs(x = "\nMDS1", y = "MDS2\n", title = "MDS plot from binary distance, cornea 15\n") 
dev.off()



####################################
# cvlr clusters vs haplotype stats #
####################################

is.nan.data.frame <- function(x)
do.call(cbind, lapply(x, is.nan))


clust <- fread(paste0(outdir, "/3_clustering/subset_trgt/clust_matrix_plot.txt"))
# clust <- clust[clust1 != "NaN" & clust2 != "NaN"]
# clust[is.nan(clust)] <- 0
long_clust <- melt(clust, id.vars = "V1")

hap <- fread(paste0(outdir, "/3_clustering/subset_trgt/hap_matrix_plot.txt"))
# hap <- hap[allele1 != "NaN" & allele2 != "NaN"]
# hap[is.nan(hap)] <- 0
long_hap <- melt(hap, id.vars = "V1")

pdf(paste0(outdir, "/3_clustering/subset_trgt/loess_plot_NaN_as_null.pdf"))
ggplot(long_clust, aes(x = V1, y = value, colour = variable)) +
  geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 0.65),
               fill = "#CAE1FF", color = "transparent") +
  geom_point(size = 0.5) + 
  stat_smooth(method = loess, formula = y ~ x, se = FALSE) +
  scale_color_manual(values=c("#FFA500", "#9999CC")) +
  ylim(0.0, 0.65) + 
  theme_minimal() +
  ylab("Average methylation\n") +
  xlab("\nReference CpG coordinates")

ggplot(long_hap, aes(x = V1, y = value, colour = variable)) +
  geom_point(size = 0.5) + 
  geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 0.65),
               fill = "#CAE1FF", color = "transparent") +
  stat_smooth(method = loess, formula = y ~ x, se = FALSE) + 
  scale_color_manual(values=c("#8FBC8F", "#FF69B4")) +
  ylim(0.0, 0.65) + 
  theme_minimal() +
  ylab("Average methylation\n") +
  xlab("\nReference CpG coordinates")
dev.off()


# check against HiPhase haplotag 

trgt <- fread("/home/nchai/projects/pure-target/trgt_phasing.csv")
names(trgt) <- c("read_name", "allele")

cvlr <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/3_clustering/subset_trgt/spanning-cluster_minimised.txt", select = c("V1", "V2"))
names(cvlr) <- c("read_name", "cluster")

# haptag <- fread(paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3_hiphase/", sample, "/", sample, "_haplotag_gq20.csv"), select = c("read_name", "haplotag"))
# haptag <- fread("/home/nchai/NiuzhengChai/pure-target/data/phaseChr18/c15_phase.haplotag_gq20.csv", select = c("read_name", "haplotag"))

merged <- inner_join(trgt, cvlr, by = "read_name")
table(merged$allele, merged$cluster)
fwrite(merged, "/home/nchai/projects/pure-target/merged.csv")

adjustedRandIndex(merged$allele, merged$cluster)

reads <- fread("/home/nchai/NiuzhengChai/pure-target/output/trgt/spanning_reads.txt", header = FALSE)

hap2 <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3_hiphase/mapped_cornea_sample_24_CEC-933_PB_Dec/hap1.csv", header = FALSE)
hap2_retrgt <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/3_hiphase/hap2.csv", header = FALSE)


hap2 <- hap2[V1 %in% reads$V1]
hap2_retrgt <- hap2_retrgt[V1 %in% reads$V1]


hap2$nchar <- str_count(hap2$V2, "CAG")
hap2_retrgt$nchar <- str_count(hap2_retrgt$V2, "CAG")


