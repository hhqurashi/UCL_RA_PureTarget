library(data.table)
library(dplyr)


### check TRGT phasing

## size or cluster + targeted 
paths <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations/cluster_targeted/custom_TRGTv3.0_cluster_targeted_plots/phased_reads", pattern = ".csv", recursive = TRUE, full.names = TRUE)

## check that allele1 is nEXP and allele2 is EXP
meanCAG <- lapply(paths, function(x) {
            dt <- fread(x, select = c("allele_CAG_count", "allele"), quote = "")
            data.table(mean1 = mean(dt[allele == "allele1"]$allele_CAG_count), mean2 = mean(dt[allele == "allele2"]$allele_CAG_count))
        })
    
all <- rbindlist(meanCAG)
print(all) # allele2 is always the bigger one

size_check <- function(path) {

    dt <- fread(path, select = c("allele_CAG_count", "allele"), quote = "")

    dt <- dt %>%
        mutate(misphased = case_when(
                allele_CAG_count < 50 & allele == "allele2" ~ "yes", # if less than 50 repeats but still considered expanded = misphased
                allele_CAG_count >= 50 & allele == "allele1" ~ "yes", # if more or equal to 50 repeats but still considered non-expanded also = misphased
                .default = "no"
            )
        )

    return(dt)

}


phasing <- sapply(paths, size_check, simplify = FALSE)
names(phasing) <- basename(paths)

misphased <- lapply(phasing, function(x) {x[misphased == "yes"]})
misphased <- Filter(function(x) nrow(x) > 0, misphased)

correct <- setdiff(names(phasing), names(misphased)) 
print(correct) # samples that are not misphased

for (i in 1:length(misphased)) {
    label <- names(misphased[i])
    fwrite(misphased[[i]], paste0("/home/nchai/NiuzhengChai/pure-target/data/interruptions_plot/hifi_misphased/cluster_targeted/", label))
} # doesn't account for sample genotype, so need to manually check


### check TRGT fails against snp information
paths <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/TRGTv3.0_combinations/cluster_targeted/SNP_phased_TRGTv3.0_size_targeted/sample_36_AW/tmp", pattern = "clean_", full.names = TRUE, recursive = TRUE)

paths <- paths[!grepl("CEC", paths)]

snps <- sapply(paths, function(x) {fread(x, header = FALSE, drop = c("V3", "V5"))}, simplify = FALSE)

reads <- lapply(snps, function(x) {x[V4 >= 109 & V4 <= 209]}) # if only a few reads
# lapply(reads, function(x) {table(x$V2, x$V4)}) # if many reads

print("START HERE")
for (i in 1:length(reads)) {
    print(reads[i])
    # print(table(reads[[i]]$V2, reads[[i]]$V4))
    print(snps[i])
}
