library(data.table)
library(dplyr)

paths <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/methylation", pattern = "combined_methyl.bedgraph", full.names = TRUE, recursive = TRUE)

paths <- paths[-2]

bedgraphs <- sapply(paths, fread, simplify = FALSE)

makeBed <- function(bedgraphs) {
    
    bedgraphs$thickStart <- bedgraphs$start
    bedgraphs$thickEnd <- bedgraphs$end
    bedgraphs$name <- "."
    bedgraphs$strand <- "."


    bedgraphs <- bedgraphs %>% mutate(itemRgb = case_when(score >= 0 & score <= 0.1 ~ "154,255,154", # green
                                    score > 0.1 & score <= 0.2 ~ "255,255,0", # bright yellow
                                    score > 0.2 & score <= 0.3 ~ "255,193,37",  # orange-yellow   
                                    score > 0.3 & score <= 0.7 ~ "255,140,0", # dark orange
                                    score > 0.7 & score <= 1 ~ "255,106,106")) # red

    bedgraphs <- bedgraphs[,c("#chrom", "start", "end", "name", "score", "strand", "thickStart", "thickEnd", "itemRgb")]

}

beds <- lapply(bedgraphs, makeBed)


for (i in 1:length(beds)) {
    file <- base::strsplit(basename(names(beds[i])), ".", fixed = TRUE)[[1]][1]
    bed <- beds[[i]]

    if (grepl("blood", file) == TRUE) {
        
        fwrite(bed, paste0("/home/nchai/NiuzhengChai/pure-target/output/methylation_tracks/blood/", file, "_track.bed"), 
        sep = "\t", col.names = FALSE, scipen = 999)

    } else {

        fwrite(bed, paste0("/home/nchai/NiuzhengChai/pure-target/output/methylation_tracks/cornea/", file, "_track.bed"), 
        sep = "\t", col.names = FALSE, scipen = 999)

    }

}

dir <- "/home/nchai/NiuzhengChai/pure-target/data/tmp/"

model <- fread(paste0(dir, "test_c16_cpgtools_hifi_model.combined.bed"), skip = 8) #  select = c("V1", "V2", "V3", "V4", "V6"), col.names = c("chr", "start", "end", "modScore", "cov"), 

# model <- model[V6 >= 10]

count <- fread(paste0(dir, "4_cpgtools/mapped_cornea_sample_16_CEC-941_PB_Dec_jasmine/mapped_cornea_sample_16_CEC-941_PB_Dec_jasmine_cpg.combined.bed"), skip = 8) # , select = c("V1", "V2", "V3", "V4", "V6"), col.names = c("chr", "start", "end", "modScore", "cov")

# count <- count[V6 >= 10]

# do we just look at V4 (modification score)?
merged <- inner_join(model, count, by = c("V1", "V2", "V3"), suffix = c(".model", ".count"))

pdf("/home/nchai/projects/pure-target/methylation.pdf", width = 12, height = 6)
par(mfrow = c(1, 2))
hist(merged$V4.model, breaks = 100, xlab = "modification scores from model")
hist(merged$V4.count, breaks = 100, xlab = "modification scores from count")
dev.off()
