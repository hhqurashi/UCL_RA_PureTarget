library(data.table)
library(stringr)
library(tidyr)
library(dplyr)
library(purrr)
library(ggplot2)
library(seqinr)
library(mclust)

sample <- "cornea_sample_15_CEC-919_PB_Dec"
outdir <- "/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq"

# mapped_cornea_sample_15_CEC-919_PB_Dec
# mapped_cornea_sample_16_CEC-941_PB_Dec
# mapped_cornea_sample_17_CEC-847_PB_Dec
# mapped_cornea_sample_20_CEC-854_PB_Dec
# mapped_cornea_sample_21_CEC-840_PB_Dec
# mapped_cornea_sample_24_CEC-933_PB_Dec

########################################
# Process fbseq outputs into bed files #
########################################

fbseq <- fread(paste0(outdir, "/0_run_fiberseq/", sample, ".tcf4.cpg.tsv"))

fbseq2 <- fbseq[ref_5mC != "."]

makebed <- function(x) {
    bed <- data.table(chr = x$"#ct", read = x$fiber, start = as.numeric(x$st), cg_base = x$"5mC")

    # tcf4 <- bed[start >= 55586100 & start <= 55586300]
    
    bed_split <- bed %>%
        separate_longer_delim(cg_base, delim = ",") %>%  # Step 1: Split b 
        mutate(cg_base = as.numeric(cg_base)) %>%  # Step 2: Convert b to numeric
        mutate(cg_pos = start + cg_base)           # Step 3: Add a + b

    rmNA <- na.omit(bed_split) # extra comma at end of cg_base and ml_qual for some reason, results in a NA row for every read

    return(as.data.table(rmNA))
}

bed <- makebed(fbseq2)

fwrite(bed, paste0(outdir, "/nz_methylation_matrix/beds/", sample, "_relative_CG_pos.csv"))

paths <- list.files(paste0(outdir, "/nz_methylation_matrix/beds/"), pattern = ".csv", full.names = TRUE)

all <- lapply(paths, fread)

bound <- rbindlist(all)

uniq <- unique(bound$cg_pos)

fwrite(as.data.frame(uniq), paste0(outdir, "/nz_methylation_matrix/beds/all_possible_modified_CG_positions_CECs.csv"))


#########################################
# 1. count number of bases in each site #
#########################################

# pos <- fread(paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/bam-readcounts/", sample, "_tcf4_target_positions.txt")) # bam-readcounts/
# # data <- lapply(cecs, fread)

# counts <- fread(paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/bam-readcounts/", sample, "_readcounts.txt"), select = c("V1", "V2", "V4", "V6", "V7", "V8", "V9"), fill = Inf) # bam-readcounts/

# counts$V2 <- counts$V2 - 1  # have to convert 1-base bam-readcount output to 0-base to match fiberseq

# # V6 = A, V7 = C, V8 = G, V9 = T

# not_all_na <- function(x) any(!is.na(x))

# sel <- left_join(pos, counts, by = c("V1", "V2")) %>% select_if(not_all_na)

# sel$numA <- as.numeric(str_split_i(sel$V6, ":", 2)) # 2nd field is the base count
# sel$numC <- as.numeric(str_split_i(sel$V7, ":", 2))
# sel$numG <- as.numeric(str_split_i(sel$V8, ":", 2))
# sel$numT <- as.numeric(str_split_i(sel$V9, ":", 2))

# basecounts <- sel[, c("V1", "V2", "V4", "numA", "numC", "numG", "numT")]

# names(basecounts) <- c("chr", "start", "cov", "numA", "numC", "numG", "numT")

# basecounts$totalbases <- rowSums(basecounts[, c("numA", "numC", "numG", "numT")])

# basecounts$pctA <- basecounts$numA / basecounts$totalbases * 100 # get percentages
# basecounts$pctC <- basecounts$numC / basecounts$totalbases * 100
# basecounts$pctT <- basecounts$numT / basecounts$totalbases * 100
# basecounts$pctG <- basecounts$numG / basecounts$totalbases * 100


# fwrite(basecounts, paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/base_counts/", sample, "_baseCounts.csv"))


######################################################################
# 2. Count number of methylated cytosines per site, across all reads #
######################################################################

# basecounts <- fread(paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/base_counts/", sample, "_baseCounts.csv")) # base counts from part 1

# fbseq <- fread(paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq/", sample, ".tcf4.cpg.tsv"), header = TRUE, select = c("#ct", "fiber", "total_5mC_bp", "ref_5mC", "5mC", "st")) # fiberseq output

# filter <- fbseq[total_5mC_bp > 0] # remove sites with no detected methylated cytosine

# fbseq_split <- filter %>%
#     separate_longer_delim(ref_5mC, delim = ",")

# fbdt <- as.data.table(fbseq_split)

# fbdt <- fbdt[ref_5mC != ""] # all the ref_5mc fields have an extra comma at the end, so have to remove the extra blank cells after splitting

# plus <- fbdt[strand == "+"] %>% count(ref_5mC)
# neg <- fbdt[strand == "-"] %>% count(ref_5mC)
# # setkey(plus, "#ct", ref_5mC)
# # setkey(neg, "#ct", ref_5mC)

# neg$ref_5mC <- as.numeric(neg$ref_5mC) - 1
# plus$ref_5mC <- as.numeric(plus$ref_5mC)

# m_dt <- full_join(plus, neg, by = "ref_5mC")
# m_dt[is.na(m_dt)] <- 0

# m_dt$n <- m_dt$n.x + m_dt$n.y 

# fbdt <- m_dt[, c("ref_5mC", "n")]

# fbdt <- fbdt %>% count(ref_5mC) # count by grouping sites
# names(fbdt) <- c("start", "num_mC")
# fbdt$start <- as.numeric(fbdt$start)

# combined <- left_join(basecounts, fbdt, by = "start")

# combined <- combined %>% mutate(pct_mC = case_when(numC > 0 ~ num_mC / numC * 100, .default = 0))

# setcolorder(combined, c("chr", "start", "cov", "totalbases", "numC", "pctC", "num_mC", "pct_mC", "numG", "pctG", "numT", "pctT", "numA", "pctA"))

# fwrite(combined, paste0("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/1_call_methyl_bases/methylation_summary/", sample, "_methyl_summary.csv"))


















## pick positions with no inDels
# no_indel <- sel[is.na(V11)] # only need to check V11 since it's the first column populated

# no_indel$numA <- as.numeric(str_split_i(no_indel$V6, ":", 2))
# no_indel$numC <- as.numeric(str_split_i(no_indel$V7, ":", 2))
# no_indel$numG <- as.numeric(str_split_i(no_indel$V8, ":", 2))
# no_indel$numT <- as.numeric(str_split_i(no_indel$V9, ":", 2))

# ## treat positions with indels differently
# indel <- sel[!is.na(V11)]

# indel$numA <- as.numeric(str_split_i(indel$V6, ":", 2))
# indel$numC <- as.numeric(str_split_i(indel$V7, ":", 2))
# indel$numG <- as.numeric(str_split_i(indel$V8, ":", 2))
# indel$numT <- as.numeric(str_split_i(indel$V9, ":", 2))

# indel$mis_1 <- str_split_i(indel$V11, ":", 1)
# indel$mis_2 <- str_split_i(indel$V12, ":", 1)

# indel$mis_1_counts <- as.numeric(str_split_i(indel$V11, ":", 2))
# indel$mis_2_counts <- as.numeric(str_split_i(indel$V12, ":", 2))

# indel_mod <- indel

# # change mis_ number if more than one column of indels (mis = mismatch)
# for (i in 1:nrow(indel_mod)) {

#     if (grepl("+", indel_mod[i, "mis_1"], fixed = TRUE)) { # if insertion
        
#         if (grepl("C", indel_mod[i, "mis_1"], fixed = TRUE)) { # C
#             indel_mod[i, "numC"] <- indel_mod[i, "numC"] + indel_mod[i, "mis_1_counts"]

#         } else if (grepl("G", indel_mod[i, "mis_1"], fixed = TRUE)) { # G
#             indel_mod[i, "numG"] <- indel_mod[i, "numG"] + indel_mod[i, "mis_1_counts"]

#         } else if (grepl("A", indel_mod[i, "mis_1"], fixed = TRUE)) { # A
#             indel_mod[i, "numA"] <- indel_mod[i, "numA"] + indel_mod[i, "mis_1_counts"]

#         } else if (grepl("T", indel_mod[i, "mis_1"], fixed = TRUE)) { # T
#             indel_mod[i, "numT"] <- indel_mod[i, "numT"] + indel_mod[i, "mis_1_counts"]
#         } 

#     } else { # if deletion
        
#         if (grepl("C", indel_mod[i, "mis_1"], fixed = TRUE)) { # C
#             indel_mod[i, "numC"] <- indel_mod[i, "numC"] - indel_mod[i, "mis_1_counts"]

#         } else if (grepl("G", indel_mod[i, "mis_1"], fixed = TRUE)) { # G
#             indel_mod[i, "numG"] <- indel_mod[i, "numG"] - indel_mod[i, "mis_1_counts"]

#         } else if (grepl("A", indel_mod[i, "mis_1"], fixed = TRUE)) { # A
#             indel_mod[i, "numA"] <- indel_mod[i, "numA"] - indel_mod[i, "mis_1_counts"]
            
#         } else if (grepl("T", indel_mod[i, "mis_1"], fixed = TRUE)) { # T
#             indel_mod[i, "numT"] <- indel_mod[i, "numT"] - indel_mod[i, "mis_1_counts"]
#         } 

#     }

# }


# combined <- rbind(no_indel[,c("V1", "V2", "V4", "numA", "numC", "numG", "numT")], indel[,c("V1", "V2", "V4", "numA", "numC", "numG", "numT")])

# names(combined) <- c("chr", "start", "cov", "numA", "numC", "numG", "numT")

# combined$totalBases <- rowSums(combined[,c("numA", "numC", "numG", "numT")])






# bed$ml_qual <- as.numeric(bed$ml_qual)

# # 125 is cut-off threshold for methylated (125 or less means not methylated, ie. 0)

# bed$ml_qual <- case_when(bed$ml_qual <= 125 ~ 0,
#                         bed$ml_qual > 125 ~ 1)


# bedmeth <- bed %>%
#     group_by(read, cg_pos) %>%
#     add_tally() %>%
#     mutate(t = sum(ml_qual)) %>%
#     mutate(pct = t/n * 100) 

# data.table(bedmeth)


# pdf("/home/nchai/projects/pure-target/perRead.pdf")
# hist(bed2$pct, breaks = 100)
# dev.off()

# beds <- lapply(data, makebed)


# beds <- beds %>% reduce(inner_join, by = "cg_pos")
# bed_qual <- beds %>% select(contains("ml_qual"))

# bed_mat <- as.matrix(bed_qual)
# class(bed_mat) <- "numeric"

# bed_mat <- na.omit(bed_mat)
# # bed_mat <- head(bed_mat, 10000)

