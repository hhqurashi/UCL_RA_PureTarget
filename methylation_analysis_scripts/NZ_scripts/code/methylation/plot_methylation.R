library(data.table)
library(stringr)
library(tidyr)
library(dplyr)
library(purrr)
library(ggplot2)
library(ggrepel)
library(ggfortify)


###########################################
# line graph equivalent of waterfall plot #
###########################################

## get the correct fiberseq files (with supp. alignment)
files <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/0_run_fiberseq", pattern = ".tsv.gz", recursive = FALSE, full.names = TRUE)

## read in TRGT phasing
a0 <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/cec/merged_hifi_expCEC_reads_0.txt", header = FALSE)
a1 <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/trgt_phasing/cec/merged_hifi_expCEC_reads_1.txt", header = FALSE)
aInt <- fread("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4-alt_fiberseq/trgt_spanning_reads/combined_expCEC/interrupted_read_ids.txt", header = FALSE)

## select only the EXP CECs
cecs_paths <- files[grep("CEC", files)]
exp_paths <- cecs_paths[c(1:3, 6, 7, 9, 12)]

exp <- lapply(exp_paths, function(x){
                  a <- fread(x, select = c("st", "en", "fiber", "ref_5mC", "5mC"))
                  b <- a[ref_5mC != "."]
                  return(b)
              }
      )

## merge together into one file
merged <- rbindlist(exp)


makebed <- function(x) {
    bed <- data.table(read = x$fiber, start = as.numeric(x$st), cg_base = x$"5mC")
    
    bed_split <- bed %>%
        separate_longer_delim(cg_base, delim = ",") %>%  # Step 1: Split by comma 
        mutate(cg_base = as.numeric(cg_base)) # convert to numeric
    rmNA <- na.omit(bed_split) # extra comma at end of cg_base and ml_qual for some reason, results in a NA row for every read

    return(as.data.table(rmNA))
}


bed <- makebed(merged)

## add phasing column based on TRGT
bed_phased <- bed %>% mutate(phase = case_when(
    read %in% a0$V1 ~ "nEXP",
    read %in% aInt$V1 ~ "Int",
    .default = "exp" # If no nEXP or interrupted, means its an EXP+ read with no interruption
))

## select columns to count 5mC CpG sites 
pos <- bed_phased[,c("read", "cg_base", "phase")] 
pos_subset <- pos[phase %in% c("nEXP", "Int")] # subset to just nEXP and Interrupted
pos_subset2 <- pos[phase %in% c("exp", "Int")] # subset to just nEXP and Interrupted

## Cannot get percentage methylation for each CpG site since it's read level data and there are lots of unique 5mC sites - so bin them by 1000bp and count that way
pos_count <- pos %>%
    mutate(
      bin = cut(cg_base, 
                  breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000), 
                  right = FALSE, 
                  include.lowest = TRUE,
                  dig.lab = 8)
            ) %>%
    count(read, bin, phase)

pos_sub_count <- pos_subset %>%
    mutate(
      bin = cut(cg_base, 
                  breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000), 
                  right = FALSE, 
                  include.lowest = TRUE,
                  dig.lab = 8)
            ) %>%
    count(read, bin, phase)

pos_sub_count2 <- pos_subset2 %>%
    mutate(
      bin = cut(cg_base, 
                  breaks = seq(min(cg_base), max(cg_base) + 1000, by = 1000), 
                  right = FALSE, 
                  include.lowest = TRUE,
                  dig.lab = 8)
            ) %>%
    count(read, bin, phase)


## some summary stats from region of interest
exp <- pos[phase == "exp"][cg_base >= 11 & cg_base <= 14011]
expInt <- pos[phase == "Int"][cg_base >= 11 & cg_base <= 14011]
a <- as.data.table(table(exp$read)) # since each row = one CpG site for that read, counting number of times a read appears means counting the number of 5mC it has within this region
b <- as.data.table(table(expInt$read))
summary(a) 
summary(b)



pdf("/home/nchai/NiuzhengChai/pure-target/output/methylation_plots/line_graphs/within_repeat.pdf", width = 12, height = 6)
ggplot(pos_count, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust=1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position") 

ggplot(pos_sub_count, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust=1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position") 

ggplot(pos_sub_count2, aes(x = bin, y = n, colour = phase)) +
  geom_point(size = 2) +
  geom_line(aes(group = read), linetype = "dashed") +
  theme_minimal() +
  theme(legend.position = "right", axis.text.x = element_text(angle = 60, vjust = 1.05, hjust=1)) +
  ylab("Number of methylated CpGs") +
  xlab("Binned molecular CpG position") 
dev.off()



#####################################################
# Compare reference CpG methylation between alleles #
#####################################################


###== CEC ==###

### individual samples
cpgtools <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4_cpgtools/ref_sites_only/cec", pattern = "sample", recursive = TRUE, full.names = TRUE)
cpgtools <- cpgtools[grep("combined.bed$", cpgtools)]

exp <- cpgtools[grep("_1_cpg", cpgtools)]
nexp <- cpgtools[grep("_0_cpg", cpgtools)]
expInt <- cpgtools[grep("_expInt_cpg", cpgtools)]

samples <- str_split_i(nexp, "/", 11)

for (i in 1:length(samples)) {

  label <- gsub("_0", "", samples[i])
  print(label)

  r1_path <- exp[grep(label, exp)]
  r0_path <- nexp[grep(label, nexp)]
  rInt_path <- expInt[grep(label, expInt)]

  r1 <- fread(r1_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "all_expanded"), sep = "\t")
  r0 <- fread(r0_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "non_expanded"), sep = "\t")
  
  dt <- left_join(r0, r1, by = "begin")

  if (length(rInt_path) > 0) {
      rInt <- fread(rInt_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "expanded_w_interruptions"), sep = "\t")
      dt <- left_join(dt, rInt, by = "begin")
  } 
  dt <- dt %>% mutate(across(1:ncol(dt), as.double))
  dt_pctMeth_long <- data.table::melt(dt, id.vars = "begin")
 
  pdf(paste0("/home/nchai/NiuzhengChai/pure-target/output/methylation_plots/line_graphs/per-sample_methylation_trends/cec/", label, ".pdf"), width = 12, height = 6)
    a <- ggplot(dt_pctMeth_long, aes(x=begin, y=value, colour = variable)) + 
      geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100), # repeat location
                  fill = "#EBEBEB", color = "transparent") + 
      geom_line() +
      ggtitle(paste("Methylation trend of reference CpG sites in HiFi reads -", label)) +
      xlab("start CpG site (-ve strand)") +
      ylab("Percent methylation") +
      ylim(0, 100) +
      scale_x_reverse() +
      scale_color_manual(values=c("#43CD80", "#836FFF", "#FF6347")) +
      theme_bw()	
    print(a)
  dev.off()

  # # print(summary(merged$diff))
  # # dmr <- merged[diff > 10]
  # # fwrite(dmr, paste0("/home/nchai/projects/pure-target/", label, ".csv"))
}


### for the pooled HiFi data
cpgtools <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4_cpgtools/ref_sites_only/cec", pattern = "merged", recursive = TRUE, full.names = TRUE)
cpgtools <- cpgtools[grep("combined.bed$", cpgtools)]

nexp <- fread(cpgtools[1], skip = 13, select = c("begin", "mod_score"), col.names = c("begin", "non_expanded")) # skip the "##" lines from CpGtools
exp <- fread(cpgtools[2], skip = 13, select = c("begin", "mod_score"), col.names = c("begin", "all_expanded"))
expInt <- fread(cpgtools[3], skip = 13, select = c("begin", "mod_score"), col.names = c("begin", "expanded_w_interruptions"))

setkey(nexp, begin)
setkey(exp, begin)
setkey(expInt, begin)

dt <- nexp[exp][expInt]

dt_pctMeth_long <- data.table::melt(dt, id.vars = "begin", measure.vars = c("non_expanded", "all_expanded", "expanded_w_interruptions"))


pdf("/home/nchai/NiuzhengChai/pure-target/output/methylation_plots/line_graphs/merged_HiFi_expCEC_methylation_trends_ref_sites.pdf", width = 12, height = 6)
ggplot(dt_pctMeth_long, aes(x=begin, y=value, colour = variable)) + 
  geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100), # repeat location
               fill = "#EBEBEB", color = "transparent") +
  geom_rect(aes(xmin = 55586251, xmax = 55586469, ymin = 0, ymax = 100), # DMR location
               fill = "#FFE7BA", color = "transparent") +
  geom_line() +
  ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ CEC") +
  xlab("start CpG site (-ve strand)") +
  ylab("Percent methylation") +
  ylim(0, 100) +
  scale_x_reverse() +
  scale_color_manual(values=c("#43CD80", "#836FFF", "#FF6347")) + 
  theme_bw()	
dev.off()

##===##


##=== Blood ===##

### individual samples
cpgtools <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4_cpgtools/ref_sites_only/blood", pattern = "sample", recursive = TRUE, full.names = TRUE)
cpgtools <- cpgtools[grep("combined.bed$", cpgtools)]

exp <- cpgtools[grep("_1_cpg", cpgtools)]
nexp <- cpgtools[grep("_0_cpg", cpgtools)]
expInt <- cpgtools[grep("_expInt_cpg", cpgtools)]

samples <- str_split_i(nexp, "/", 11)

for (i in 1:length(samples)) {

  label <- gsub("_0", "", samples[i])
  print(label)

  r1_path <- exp[grep(label, exp)]
  r0_path <- nexp[grep(label, nexp)]
  rInt_path <- expInt[grep(label, expInt)]

  r1 <- fread(r1_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "all_expanded"), sep = "\t")
  r0 <- fread(r0_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "non_expanded"), sep = "\t")
  
  dt <- left_join(r0, r1, by = "begin")

  if (length(rInt_path) > 0) {
      rInt <- fread(rInt_path, skip = 7, select = c("begin", "mod_score"), col.names = c("begin", "expanded_w_interruptions"), sep = "\t")
      dt <- left_join(dt, rInt, by = "begin")
  } 
  dt <- dt %>% mutate(across(1:ncol(dt), as.double))
  dt_pctMeth_long <- data.table::melt(dt, id.vars = "begin")
 
  pdf(paste0("/home/nchai/NiuzhengChai/pure-target/output/methylation_plots/line_graphs/per-sample_methylation_trends/blood/", label, ".pdf"), width = 12, height = 6)
    a <- ggplot(dt_pctMeth_long, aes(x=begin, y=value, colour = variable)) + 
      geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100), # repeat location
                  fill = "#EBEBEB", color = "transparent") + 
      geom_line() +
      ggtitle(paste("Methylation trend of reference CpG sites in HiFi reads -", label)) +
      xlab("start CpG site (-ve strand)") +
      ylab("Percent methylation") +
      ylim(0, 100) +
      scale_x_reverse() +
      scale_color_manual(values=c("#43CD80", "#836FFF")) +
      theme_bw()	
    print(a)
  dev.off()

  # # print(summary(merged$diff))
  # # dmr <- merged[diff > 10]
  # # fwrite(dmr, paste0("/home/nchai/projects/pure-target/", label, ".csv"))
}


### for the pooled HiFi data
cpgtools <- list.files("/home/nchai/NiuzhengChai/pure-target/data/methylation_pipeline/4_cpgtools/ref_sites_only/blood", pattern = "merged", recursive = TRUE, full.names = TRUE)
cpgtools <- cpgtools[grep("combined.bed$", cpgtools)]

nexp <- fread(cpgtools[1], skip = 12, select = c("begin", "mod_score"), col.names = c("begin", "non_expanded")) # skip the "##" lines from CpGtools
exp <- fread(cpgtools[2], skip = 12, select = c("begin", "mod_score"), col.names = c("begin", "all_expanded"))
# with the current samples there are no Interrupted reads in blood

setkey(nexp, begin)
setkey(exp, begin)

dt <- nexp[exp]

dt_pctMeth_long <- data.table::melt(dt, id.vars = "begin", measure.vars = c("non_expanded", "all_expanded"))


pdf("/home/nchai/NiuzhengChai/pure-target/output/methylation_plots/line_graphs/merged_HiFi_expBlood_methylation_trends_ref_sites.pdf", width = 12, height = 6)
ggplot(dt_pctMeth_long, aes(x=begin, y=value, colour = variable)) + 
  geom_rect(aes(xmin = 55586153, xmax = 55586229, ymin = 0, ymax = 100), # repeat location
               fill = "#EBEBEB", color = "transparent") +
  geom_rect(aes(xmin = 55586251, xmax = 55586469, ymin = 0, ymax = 100), # DMR location
               fill = "#FFE7BA", color = "transparent") +
  geom_line() +
  ggtitle("Methylation trend of reference CpG sites in HiFi reads from Exp+ Bloods") +
  xlab("start CpG site (-ve strand)") +
  ylab("Percent methylation") +
  ylim(0, 100) +
  scale_x_reverse() +
  scale_color_manual(values=c("#43CD80", "#836FFF")) + 
  theme_bw()	
dev.off()





# calculate differences
# dt$exp_nexp <- abs(dt$all_expanded - dt$non_expanded)
# dt$exp_expInt <- abs(dt$all_expanded - dt$expanded_w_interruptions)
# dt$expInt_nexp <- abs(dt$expanded_w_interruptions - dt$non_expanded)

# dt_absDiff_long <- data.table::melt(dt, id.vars = "begin", measure.vars = c("exp_nexp", "exp_expInt", "expInt_nexp"))

# ggplot(dt_absDiff_long, aes(x=begin, y=value, colour = variable)) + 
#   geom_line() +
#   ggtitle("Absolute methylation difference at reference CpG sites in HiFi reads from Exp+ CECs") +
#   xlab("start CpG site") +
#   ylab("Absolute difference") +
#   theme_bw()