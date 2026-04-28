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
motifs0 <- fread("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/custom_TRGTv3.0_cluster_targeted_plots/motif_table/all_samples_motif_table.csv") 

## sample metadata
metadata <- fread("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/input_data/updated_README_all_samples.csv", select = c("Patient", "Sample", "bucket", "Type"))


# redefining the motifs:
# CGG and CGGCGG , .... should belong to the same category
motifs[, motif_group := ifelse(grepl("^((CGG)+)$", motif), "CGG-family", motif)]


# 1. Identify CGG-family rows
cgg_family_idx <- motifs$motif_group == "CGG-family"

# 2. Column names to process (per-sample plus total)
cols_to_ignore <- c("motif", "motif_group", "number_of_samples_with_motif", "total_motif_count")
cols_to_count <- setdiff(names(motifs), cols_to_ignore)

# 3. Count how many CGG units are present in each motif
motifs[, cgg_units := stringr::str_count(motif, "CGG")]

# 4. For CGG-family, multiply motif counts by number of CGG units, then sum across motifs, per column
collapsed <- motifs[cgg_family_idx, lapply(.SD, function(col) sum(col * cgg_units)), .SDcols = cols_to_count]

# 5. Calculate correct number_of_samples_with_motif (where summed counts > 0)
n_samp <- sum(collapsed[, ..cols_to_count] > 0)

# 6. Assemble collapsed row
collapsed_motif <- data.table(
  motif = "CGG",
  total_motif_count = collapsed$total_motif_count,
  number_of_samples_with_motif = n_samp,
  collapsed[, ..cols_to_count],
  motif_group = "CGG-family"
)

# 7. Combine with non-CGG-family rows
motifs_new <- rbindlist(list(collapsed_motif, motifs[!cgg_family_idx]), use.names = TRUE, fill = TRUE)

cols_to_count[motifs_new[motif == "CGG", unlist(lapply(.SD, function(x) x > 0)) , .SDcols = cols_to_count ]]

cols_to_count[motifs[motif == "CGG", unlist(lapply(.SD, function(x) x > 0)) , .SDcols = cols_to_count ]]

setcolorder(motifs_new, names(motifs)) # optional, for table order

# Final result
motifs <- motifs_new



# START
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

allPct$source <- factor(allPct$source, levels = c("cornea", "blood"))

# 1. Extract 'sample_XX' using regular expression
allPct$sample_id <- regmatches(allPct$sample, regexpr("sample_[0-9]+", allPct$sample))

# 2. Concatenate with the source to get clear labels (e.g., "sample_15_cornea")
allPct$x_label <- paste0(allPct$sample_id, "_", allPct$source)

# 3. Order x_label for paired plotting
library(dplyr)
ordered_ids <- unique(allPct$sample_id)
ordered_labels <- as.vector(t(outer(ordered_ids, c("cornea", "blood"), paste, sep = "_")))
allPct$x_label <- factor(allPct$x_label, levels = ordered_labels)



# 1. Extract 'sample_XX' using regular expression
bloodsPct$sample_id <- regmatches(bloodsPct$sample, regexpr("sample_[0-9]+", bloodsPct$sample))

# 2. Concatenate with the source to get clear labels (e.g., "sample_15_cornea")
bloodsPct$x_label <- paste0(bloodsPct$sample_id, "_", bloodsPct$source)


# removing duplicates
unique(allPct[, sample])

# for all plot keep the following samples
# remove <- c("sample_16_AI_34992-QIAGEN_PB_Dec", "sample_20_GA_35592-QIAGEN_PB_Dec")

# allPct <- allPct[!sample %in% remove]

allPct$sample_number <- regmatches(allPct$sample, regexpr("sample_[0-9]+", allPct$sample))

allPct[source == "cornea", CEC_number := regmatches(sample, regexpr("CEC-[0-9]+", sample))]


# Build lookup table with cornea info
cec_lut <- unique(
  allPct[source == "cornea", .(sample_number, CEC_number)]
)

# Join the cornea CEC_number onto allPct by sample_number:
allPct <- cec_lut[allPct, on = "sample_number"]

# If you have the original CEC_number column: fill missing bloods using fcoalesce
allPct[, CEC_number := fcoalesce(CEC_number, i.CEC_number)] # fill NA from joined column

# Drop the joined column if you like
allPct[, i.CEC_number := NULL]

unique(
  allPct[, .(sample_number, CEC_number)]
)


# adding the reversed complementer 
allPct[, unique(motif)]


library(stringr)
# Function to compute reverse complement for DNA motif
revcomp <- function(seq) {
  # Complement map
  complement <- function(base) chartr("ACGT", "TGCA", base)
  # Split into pieces, complement, reverse, join
  paste(rev(sapply(strsplit(seq, "")[[1]], complement)), collapse = "")
}

# Assign new revcomp column for all rows
allPct[, motif_revcomp := sapply(motif, revcomp)]

# 2. Calculate frequency (sum) for each motif_revcomp
freq_table <- allPct[, .(total = sum(mCounts, na.rm = TRUE)), by = motif_revcomp]
freq_table[order(-total)]

# 3. Order motif_revcomp by decreasing frequency
ordered_levels <- freq_table[order(-total), motif_revcomp]

# 4. Set motif_revcomp as ordered factor
allPct[, motif_revcomp := factor(motif_revcomp, levels = ordered_levels)]

library(ggplot2)
library(paletteer)
library(data.table)

# Increase resolution with png/pdf or use ggsave; adapt to your file path
ggsave("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/pct_interruption_motifs_CAG_normed_matched_grouped_per_samples.png",
  plot = ggplot(allPct, aes(x = source, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ CEC_number, space = "free_x", scales = "free_x") +
    scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +  # global base font size (adjust as needed)
    theme(
      axis.text.x = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x = element_text(size = 13, angle = 90), # CEC numbers above
      axis.title.x = element_text(size = 13),
      axis.title.y = element_text(size = 13),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      panel.spacing.x = unit(0.8, "lines")
    ) +
    labs(
      x = "",
      y = "Percentage of motifs against total CTG counts",
      title = "Matched Interruption Profiles: Cornea and Blood"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 10, height = 6, dpi = 600  # publication resolution
)

# blood
# Increase resolution with png/pdf or use ggsave; adapt to your file path
ggsave("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/pct_interruption_motifs_CAG_normed_blood_samples.png",
  plot = ggplot(allPct[source == "blood"], aes(x = source, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ CEC_number, space = "free_x", scales = "free_x") +
    scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +  # global base font size (adjust as needed)
    theme(
      axis.text.x = element_text(size = 9, angle = 0, vjust = 1, hjust = 0.5),
      strip.text.x = element_text(size = 13, angle = 90), # CEC numbers above
      axis.title.x = element_text(size = 13),
      axis.title.y = element_text(size = 13),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      panel.spacing.x = unit(0.8, "lines")
    ) +
    labs(
      x = "",
      y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ bloods (showing the top 10 CEC motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 10, height = 6, dpi = 600  # publication resolution
)

bloods <- allPct[source == "blood"]

# Assign bar labels based on sample name content
bloods[, bar_label := ifelse(grepl("QIAGEN", sample), "blood_QIAGEN", "blood")]




# all blood
# Increase resolution with png/pdf or use ggsave; adapt to your file path
ggsave("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/pct_interruption_motifs_CAG_normed_all_blood_samples.png",
  plot = ggplot(bloods, aes(x = bar_label, y = prop, fill = motif_revcomp)) +
    geom_bar(stat = "identity", position = "stack") +
    facet_grid(. ~ CEC_number, scales = "free_x", space = "free_x") +
    scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
    theme_bw(base_size = 14) +
    theme(
      axis.text.x = element_text(size = 10, angle = 45, vjust = 1, hjust = 1),
      strip.text.x = element_text(size = 13, angle = 0), # CEC numbers on top
      axis.title.x = element_text(size = 13),
      axis.title.y = element_text(size = 13),
      legend.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      panel.spacing.x = unit(0.8, "lines")
    ) +
    labs(
      x = "",
      y = "Percentage of motifs against total CTG counts",
      title = "Matched EXP+ bloods (showing the top 10 CEC motifs)"
    ) +
    guides(fill = guide_legend(title = "Motif")),
  width = 12, height = 6, dpi = 600
)





# original
pdf("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/interruption_barplot/pct_interruption_motifs_CAG_normed_matched_same_plot2.pdf")
# ggplot(cecPct, aes(fill = motif, y = prop, x = sample)) + 
#     geom_bar(position = "stack", stat = "identity") + 
#     scale_fill_paletteer_d("ggthemes::Superfishel_Stone") + 
#     theme_bw() + 
#     theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust=1)) + 
#     ggtitle("EXP+ CECs") +
#     labs(x = "\nSample Names", y = "Percentage of motifs against total CAG counts\n")
ggplot(allPct, aes(x = x_label, y = prop, fill = motif)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_fill_paletteer_d("ggthemes::Superfishel_Stone") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1)) +
  labs(
    x = "Sample (cornea/blood paired)",
    y = "Percentage of motifs against total CAG counts",
    title = "Matched Interruption Profiles: Cornea and Blood"
  ) +
  guides(fill = guide_legend(title = "Motif"))

ggplot(bloodsPct, aes(fill = motif, y = prop, x = x_label)) + 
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
