library(data.table)
library(httpgd)
library(ggplot2)
library(ggthemes)
library(stringr)

# hgd()


# Create the function: mode
getmode <- function(v) {
    uniqv <- unique(v)
    uniqv[which.max(tabulate(match(v, uniqv)))]
}

################################################################################
# Christina's grpahpad input
################################################################################

temp <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/Phasing", full.names = TRUE, pattern = "clean_phased.*.csv", recursive = TRUE)
# 294

sample_name <- unlist(lapply(temp, function(x) str_remove_all(basename(x), fixed("clean_phased_"))))
sample_name <- unlist(lapply(sample_name, function(x) str_remove_all(x, fixed(".csv"))))


dt_list <- lapply(temp, fread)

names(dt_list) <- sample_name


summary <- data.table(sample_full_name = sample_name)

summary[, sample := unlist(lapply(sample_full_name, function(x) unlist(strsplit(x, "_"))[[4]]))]

summary[, sample := paste(sample, unlist(lapply(sample_full_name, function(x) unlist(strsplit(x, "_"))[[5]])), sep = "_")]

summary[, SNP := unlist(lapply(sample_full_name, function(x) unlist(strsplit(x, "_"))[[2]]))]
summary[, SNP := paste("chr18", SNP, sep = "_")]


for (i in 1:length(dt_list)) {
    # i<- 49

    # Skip null/empty data.tables
    if (nrow(dt_list[[i]]) == 0) {
        summary[i, Genotype := NA_character_]
        summary[i, Phased := "No"]
        next
    }



    dt_list[[i]][, Genotype := toupper(V2)]

    unique_gt <- unique(dt_list[[i]][, Genotype])
    genotype <- ifelse(length(unique_gt) > 1, paste0(unique_gt, collapse = ""), paste0(unique_gt, unique_gt))

    summary[i, Genotype := genotype]


    n_alleles <- nrow(dt_list[[i]][, .N, by = Genotype])

    if (dt_list[[i]][Genotype %in% "*", .N] >= 1) {
        n_alleles <- n_alleles - 1
    }
    summary[i, Phased := ifelse(n_alleles > 1, "Yes", "No")]

    # dcast(dt_grouped, repeat_number + Count ~ Genotype, value.var = "Count")

    # is the "second" allele a star?
    # dt_list[[i]][Genotype %in% "*", .N]

    if (n_alleles > 1) {
        # print("yes")
        # print(dt_list[[i]][Genotype %in% "*"])
        # print(n_alleles)
        formatted <- data.table(repeat_number = 0:max(dt_list[[i]][, V4]))

        dt_grouped <- dt_list[[i]][, .N, by = c("Genotype", "V4")][order(V4)]
        setnames(dt_grouped, c("V4", "N"), c("repeat_number", "Count"))

        dt_grouped <- dcast(dt_grouped, repeat_number + Count ~ Genotype, value.var = "Count")

        dt_grouped[, Count := NULL]

        formatted <- merge(formatted, dt_grouped, all.x = TRUE, by = "repeat_number")

        formatted <- formatted[, lapply(.SD, function(x) sum(x, na.rm = TRUE)), by = repeat_number]

        formatted <- formatted[, lapply(.SD, function(x) replace(x, which(is.na(x)), 0))]

        dir.create(file.path("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/graphpad_input", summary[i, sample]), showWarnings = FALSE)

        out <- paste0("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/graphpad_input", "/", summary[i, sample], "/", summary[i, sample_full_name], ".csv")

        fwrite(formatted, out)
    }
}

# this is to get the genotype at the snps location
# replacing SNP in the rerun
summary_wide <- dcast(summary, sample ~ SNP, value.var = "Genotype")


fwrite(summary, "/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/graphpad_input/genotypes_summary_table.csv")


# 92 usable csv files in theory

##############################






################################################################################
# TRGT based graphpad input
################################################################################

# temp <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/TRGTv3.0_combinations", full.names = TRUE, pattern = "TRGT_reads.*.txt", recursive = TRUE)
# 232
# extract hifi
temp <- list.files("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations", full.names = TRUE, pattern = "TRGT_reads.*.txt", recursive = TRUE)

sample_name <- unlist(lapply(temp, function(x) str_remove_all(basename(x), fixed("TRGT_reads_"))))
sample_name <- unlist(lapply(sample_name, function(x) str_remove_all(x, fixed(".txt"))))

sample_name <- unlist(lapply(sample_name, function(x) str_remove_all(x, fixed("cornea_"))))

type <- unlist(lapply(temp, function(x) unlist(strsplit(x, "/"))[[10]]))


dt_list <- lapply(temp, fread)


names(dt_list) <- sample_name


summary <- data.table(sample_full_name = sample_name)

summary[, sample := unlist(lapply(sample_full_name, function(x) unlist(strsplit(x, "_"))[[1]]))]

summary[, sample := paste(sample, unlist(lapply(sample_full_name, function(x) unlist(strsplit(x, "_"))[[2]])), sep = "_")]

summary[, method := type]



for (i in 1:length(dt_list)) {

    # Skip null/empty data.tables
    if (nrow(dt_list[[i]]) == 0) {
        summary[i, Genotype := NA_character_]
        summary[i, Phased := "No"]
        next
    }

    formatted <- dt_list[[i]][, .(CAG_repeat, phase)]
    formatted <- formatted[order(phase, CAG_repeat)]
    formatted[, row_id := seq_len(.N), by = phase]
    wide <- dcast(formatted, row_id ~ phase, value.var = "CAG_repeat")

    wide[, row_id := NULL]

    dir.create(file.path("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations", summary[i, method], "graphpad_input"), showWarnings = FALSE)

    dir.create(file.path("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations", summary[i, method], "graphpad_input", summary[i, sample]), showWarnings = FALSE)

    out <- paste0("/media/pontikos_nas2/AnitaSzabo/phd_projects/organised_pacbio/output_data/extract_hifi/TRGTv3.0_combinations", "/", summary[i, method], "/", "graphpad_input", "/", summary[i, sample], "/", summary[i, sample_full_name], ".csv")

    fwrite(wide, out)
}





