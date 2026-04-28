library(ggplot2)
library(dplyr)
library(data.table)
library(paletteer)
library(stringr)
library(tidyr)

## list of all motifs
# motifs <- fread("/home/nchai/NiuzhengChai/pure-target/data/interruptions_plot/all_samples_motif_table.csv") # phased, but not fully correct

# using the extract hifi input
motifs <- fread("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/custom_TRGTv3.0_cluster_targeted_plots/motif_table/all_samples_motif_table.csv") 

## sample metadata
metadata <- fread("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/updated_README_all_samples.csv", select = c("Patient", "Sample", "bucket", "Type"))

metadata$id <- paste(metadata$Patient, metadata$Sample, metadata$bucket, sep = "_")

## subset into blood and cornea - is f35t cornea?
bloods <- metadata[Type == "blood"]
cecs <- metadata[Type == "cornea"]

blood_motifs <- motifs %>% select("motif", contains(bloods$id))
cec_motifs <- motifs %>% select("motif", contains(cecs$id))

nexp_cec <- c("sample_18_CEC-946_PB_Dec", "sample_22_CEC-945_PB_Dec", "sample_19_CEC-949_PB_Dec") # exclude all the non-expanded CECs

exp_motifs <- cec_motifs %>% select(colnames(cec_motifs), -contains(nexp_cec))

## count number of occurences of each motif (occurence means if more than 0)
blood_motifs[, occurences := rowSums(blood_motifs[,!"motif"] > 0)]
exp_motifs[, occurences := rowSums(exp_motifs[,!"motif"] > 0)]

## get top 10 motif from CEC (not include F35T and the 3 EXP- CECs)
sorted_cec <- exp_motifs[order(-occurences)]
top10_cec <- head(exp_motifs, 10)

## get read depth for normalisation
# reads <- fread("/home/nchai/NiuzhengChai/pure-target/data/FECD_alleles.txt", header = FALSE, sep = "\t") # phasing probably not correct?
# using extract hifi input - cluster targeted
reads <- fread("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/allele_db_TRGTv3.0_cluster_targeted/FECD_alleles.txt", header = FALSE, sep = "\t")

exp_reads <- reads %>%
                group_by(V2) %>%
                slice_max(nchar(V3)) %>%
                ungroup()

exp_dt <- as.data.table(exp_reads)
names(exp_dt) <- c("gene", "sample", "consensus", "seqs", "num")
exp_dt$sample <- gsub("sorted_trgt_cornea_|sorted_trgt_","", exp_dt$sample)

process_row <- function(reps, num) {
  cags <- unlist(strsplit(reps, ","))  # Split into individual reads
  nums <- as.numeric(unlist(strsplit(num, ",")))  # Split numbers and convert to numeric
  
  if (length(cags) == length(nums)) {
    cag_counts <- sapply(cags, function(x) {str_count(x, "CAG")}) # count number of CAGs per read
    sum(nums * cag_counts)  # multiply number of CAGs by number of reads, then sum across all the different reads
  } else {
    NA  
  }
}

exp_dt$num_cag <- apply(exp_dt, 1, function (x) {process_row(x["seqs"], x["num"])})

# sanity check
a <- exp_dt[1,]
process_row(a$seqs, a$num)

# calculate percentage in cec
cecPct <- melt(top10_cec[,!"occurences"], id.vars = "motif")
names(cecPct) <- c("motif", "sample", "mCounts")

cecPct <- left_join(cecPct, exp_dt[,c("sample", "num_cag")], by = "sample")

cecPct$prop <- cecPct$mCounts/cecPct$num_cag * 100

matched_samples <- c("sample_15", "sample_16", "sample_17", "sample_20", "sample_21", "sample_24")

cecPct <- cecPct[grepl(paste(matched_samples, collapse="|"), sample)]


# calculate percentage in blood
bloods <- blood_motifs %>% select("motif", contains(matched_samples))
bloods <- bloods[motif %in% top10_cec$motif]

bloodsPct <- melt(bloods, id.vars = "motif")
names(bloodsPct) <- c("motif", "sample", "mCounts")

bloodsPct <- left_join(bloodsPct, exp_dt[,c("sample", "num_cag")], by = "sample")

bloodsPct$prop <- bloodsPct$mCounts/bloodsPct$num_cag * 100


cecPct$source <- "cornea"
bloodsPct$source <- "blood"
allPct <- rbind(cecPct, bloodsPct)


# original
pdf("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/pct_interruption_motifs_CAG_normed_matched.pdf")
# ggplot(cecPct, aes(fill = motif, y = prop, x = sample)) + 
#     geom_bar(position = "stack", stat = "identity") + 
#     scale_fill_paletteer_d("ggthemes::Superfishel_Stone") + 
#     theme_bw() + 
#     theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + 
#     ggtitle("EXP+ CECs") +
#     labs(x = "\nSample Names", y = "Percentage of motifs against total CAG counts\n")
ggplot(plotDf, aes(x = sample_clean, y = prop, fill = motif, group = source)) +
    geom_bar(stat = "identity", position = position_dodge(width = 0.95)) +
    scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) +
    labs(
      x = "Sample",
      y = "Percentage of motifs against total CAG counts",
      title = "Matched Interruption Profiles: Cornea vs Blood (QIAGEN removed if duplicate)"
    ) +
    guides(fill = guide_legend(title = "Motif"))

ggplot(bloodsPct, aes(fill = motif, y = prop, x = sample)) + 
    geom_bar(position = "stack", stat = "identity") + 
    scale_fill_paletteer_d("ggthemes::Superfishel_Stone") + 
    theme_bw() + 
    theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + 
    ggtitle("Matched EXP+ bloods (showing the top 10 CEC motifs)") +
    labs(x = "\nSample Names", y = "Percentage of motifs against total CAG counts\n")
dev.off()


fwrite(exp_dt[,c("sample", "num_cag")], "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/numCAGs_in_longerAlleles.csv")

fwrite(bloodsPct, "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/percent_interruption_exp_matched_bloods.csv")

fwrite(cecPct, "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/percent_interruption_exp_matched_cec.csv")
