library(data.table)
library(dplyr)
library(stringr)
library(Biostrings)
library(ggplot2)
library(ggbeeswarm)
library(paletteer)
library(tidyr)

paths <- list.files("/home/nchai/NiuzhengChai/pure-target/data/hifi_chr18_reads/blood", pattern = ".txt", full.names = TRUE, recursive = TRUE)

# reads <- lapply(paths, function(x) {fread(x, header = FALSE)})
reads <- fread(paths[7], header = FALSE)

prefix <- "ATTTCGACCCTAATTGGTTTCCCTCTTCTTCGACGTATCTAGTGGATAATGCACACCTTCCCTGAGTCAGAGCCTGCAAAAAGCAAAGGAACGAATGGAGAAAGTGCAACAAGCAGAAAGGGGGCTGCAAAGCTGCCTGCCTAGGGCTACGTTTCCTGGCAAAACTTCCGAAAGCCATTTCTCCAAAAGAAGGTCTAGAA"

suffix <- "TGAAAGAGCCCCACTTGGAAGGCGGTTTGGATTTTATTTGTGTGTTTTGTGGATTCTTTTTATTTTGCTTTACAAATGCATCTTACACCAAACTCATCTGGCATTAAAAATGAATTCATTCTCCTGACATGTCTGGGACTTGGTTTAGGAAAAGGAAGCAAAGGGATGGAGAAGGACCAAGTACAGCCGTAAAACTCCAC"

regex <- paste0(prefix, "(.*?)", suffix)


# all <- rbindlist(reads)
all <- reads

targets <- data.table(seq = na.omit(str_match(all$V1, regex)[,2]))

# check captured lengths
len <- unlist(lapply(targets, nchar)) # confirm that both very long and very short reads are here


targets$gags <- regmatches(targets$seq, gregexpr("((?:GAG){1,}(?:[AG]){0,}(?:GAG){1,}){2,}(?=(?:[ACTG]){0,5}(?=CAG){1,})", targets$seq, perl = TRUE)) # (?:GAG)+(?:AAG)?(?:GAG)+(?=CAGCAGCAGCAGCAGCAGCAGCAGCAGCAG)  ((?:GAG){1,}(?:AAG){0,}(?:GAG){1,}){2,}(?=GCAGCAGCAG|CAGCAGCAG)
targets$cags <- regmatches(targets$seq, gregexpr("(?:CAG)+(?:[ACGT]*)?(?:CAG){3,}", targets$seq, perl = TRUE)) #  (GAGG|GAG)(?:CAG){1,}(?:.*)(?:CAG){2,}   CAG(?:CAG){2,}(?:.*)(?:CAG){2,}
# 10 CAGs in a row to make sure that we only count the CTCs before the CAG repeat, and not any random CAG (according to STRipy 11 is the smallest and most common EXP- size)
# remember that CTC is actually GAG in bam files, and they must be immediately adjacent to a CAG

numGAG <- lapply(targets$gags, function(m) {
    if (identical(m, character(0))) {
        0
        } else {
            sum(str_count(m, "GAG"))
        }
    }
)

numCAG <- lapply(targets$cags, function(m) {
    if (identical(m, character(0))) {
        0
        } else {
            str_count(m, "CAG")
        }
    }
)


counts <- data.table(gag = as.numeric(unlist(numGAG)), cag = as.numeric(unlist(numCAG)))

fwrite(counts, "/home/nchai/NiuzhengChai/pure-target/output/cag-gag_counts/per-sample/csv/blood/B35.csv")









### scatterplot ###
gag_plots <- function(blood, cec, out) {

    blood <- fread(blood)

    blood_all <- blood %>% select(names(blood)) %>%
        mutate(
            status = case_when(
                cag <= 31 ~ "non-exp",
                cag > 31 & cag < 50 ~ "intermediate",
                cag >=  50 ~ "exp"
            )
        ) %>%
            mutate(
                size = case_when(
                    cag < 50 ~ "(CAG)n less than 50",
                    cag >= 50 & cag < 2000 ~ "(CAG)n between 50 and 2000",
                    cag >= 2000 & cag < 4000 ~ "(CAG)n between 2000 and 4000",
                    cag >= 4000 ~ "(CAG)n more than 4000"
                )
            )

    cec <- fread(cec)
    
    cec_all <- cec %>% select(names(cec)) %>%
            mutate(
                status = case_when(
                    cag <= 31 ~ "non-exp",
                    cag > 31 & cag < 50 ~ "intermediate",
                    cag >=  50 ~ "exp"
                )
            ) %>%
            mutate(
                size = case_when(
                    cag < 50 ~ "(CAG)n less than 50",
                    cag >= 50 & cag < 2000 ~ "(CAG)n between 50 and 2000",
                    cag >= 2000 & cag < 4000 ~ "(CAG)n between 2000 and 4000",
                    cag >= 4000 ~ "(CAG)n more than 4000"
                )
            )


    pdf(out)
    a <- ggplot(blood_all, aes(x=status, y=gag, colour=size)) +
        geom_jitter(width = 0.2, height = 0.015, alpha = 0.6, size = 3) +
        scale_color_manual(values = c(
                "(CAG)n less than 50" = "#43B284FF",  
                "(CAG)n between 50 and 2000" = "#0F7BA2FF", 
                "(CAG)n between 2000 and 4000" = "#f7a942",
                "(CAG)n more than 4000" = "#DD5129FF" 
            )) + 
        labs(title="EXP+ blood",
                y ="GAG counts", 
                x = "CAG repeat categories") +
        scale_y_continuous(breaks = seq(min(blood_all$gag), max(blood_all$gag), by = 2)) + 
        theme_minimal() + 
        theme(text = element_text(size = 12))

    b <- ggplot(cec_all, aes(x=status, y=gag, colour=size)) +
        geom_jitter(width = 0.2, height = 0.015, alpha = 0.6, size = 3) +
        scale_color_manual(values = c(
                "(CAG)n less than 50" = "#43B284FF",  
                "(CAG)n between 50 and 2000" = "#0F7BA2FF", 
                "(CAG)n between 2000 and 4000" = "#f7a942",
                "(CAG)n more than 4000" = "#DD5129FF" 
            )) + 
        labs(title="EXP+ CEC",
                y ="GAG counts", 
                x = "CAG repeat categories") +
        scale_y_continuous(breaks = seq(min(cec_all$gag), max(cec_all$gag), by = 2)) + 
        theme_minimal() + 
        theme(text = element_text(size = 12))

    print(a)
    print(b)
    dev.off()
}


blood_paths <- list.files("/home/nchai/NiuzhengChai/pure-target/output/cag-gag_counts/per-sample/csv/blood", pattern = ".csv", full.names = TRUE)

cec_paths <- list.files("/home/nchai/NiuzhengChai/pure-target/output/cag-gag_counts/per-sample/csv/cec", pattern = ".csv", full.names = TRUE)

samples <- paste0("sample", c("15", "16", "17", "20", "21", "24", "35", "36"))

sample_sheet <- data.table(id = samples, bloods = blood_paths, cecs = cec_paths)


for (i in 1:nrow(sample_sheet)) {
    gag_plots(sample_sheet[i]$bloods, sample_sheet[i]$cecs, paste0("/home/nchai/NiuzhengChai/pure-target/output/cag-gag_counts/per-sample/", sample_sheet[i]$id, "_scatter2.pdf"))
}



# fwrite(blood, "/home/nchai/NiuzhengChai/pure-target/data/hifi_chr18_reads/blood_CAG_GAG_counts.csv")



### test modified lollipop plot ###

cec <- fread(cec_paths[1])
blood <- fread(blood_paths[1])

cec_all <- cec %>% select(names(cec)) %>%
            mutate(
                status = case_when(
                    cag <= 31 ~ "non-exp",
                    cag > 31 & cag < 50 ~ "intermediate",
                    cag >=  50 ~ "exp"
                )
            ) %>%
            mutate(
                size = case_when(
                    cag < 50 ~ "(CAG)n less than 50",
                    cag >= 50 & cag < 2000 ~ "(CAG)n between 50 and 2000",
                    cag >= 2000 & cag < 4000 ~ "(CAG)n between 2000 and 4000",
                    cag >= 4000 ~ "(CAG)n more than 4000"
                )
            )

blood_all <- blood %>% select(names(blood)) %>%
            mutate(
                status = case_when(
                    cag <= 31 ~ "non-exp",
                    cag > 31 & cag < 50 ~ "intermediate",
                    cag >=  50 ~ "exp"
                )
            ) %>%
            mutate(
                size = case_when(
                    cag < 50 ~ "(CAG)n less than 50",
                    cag >= 50 & cag < 2000 ~ "(CAG)n between 50 and 2000",
                    cag >= 2000 & cag < 4000 ~ "(CAG)n between 2000 and 4000",
                    cag >= 4000 ~ "(CAG)n more than 4000"
                )
            )

cec_all$tissue <- "cec"
blood_all$tissue <- "blood"

all <- rbind(cec_all, blood_all)
all$labs <- paste(all$status, all$tissue, sep = "_")


pdf("/home/nchai/projects/pure-target/ctc.pdf")
# ggplot(cec, aes(x=cag, y=gag)) +
#   geom_density_2d()

ggplot(all, aes(x=labs, y=gag, shape=tissue)) +
        geom_jitter(width = 0.2, height = 0.015, alpha = 0.6, size = 3) +
        # scale_color_manual(values = c(
        #         "(CAG)n less than 50" = "#43B284FF",  
        #         "(CAG)n between 50 and 2000" = "#0F7BA2FF", 
        #         "(CAG)n between 2000 and 4000" = "#f7a942",
        #         "(CAG)n more than 4000" = "#DD5129FF" 
        #     )) + 
        labs(title="EXP+ CEC",
                y ="GAG counts", 
                x = "CAG repeat categories") +
        scale_y_continuous(breaks = seq(min(cec_all$gag), max(cec_all$gag), by = 2)) + 
        theme_minimal() + 
        theme(text = element_text(size = 12), axis.text.x = element_text(angle = 45, vjust = 1, hjust=1))

dev.off()

# cor(counts$gag, counts$cag, method = "spearman")

# # cec <- counts 


# # samp <- counts[sample(nrow(counts), 4431),]

# blood <- counts
# cec <- counts

# cor(blood$gag, blood$cag, method = "spearman") # -0.298283
# cor(cec$gag, cec$cag, method = "spearman") # -0.2538848

# # calculation for combined blood and cec, for each individual
# # make a table of counts for blood and cornea per individual

# pdf("/home/nchai/projects/pure-target/ctc.pdf")
# plot(cec$gag, cec$cag, main = "EXP+ cornea")
# plot(blood$gag, blood$cag, main = "EXP+ blood")
# dev.off()


# pdf("/home/nchai/projects/pure-target/ctc2.pdf")
# ggplot(blood, aes(x=gag, y=cag)) +
#   geom_hex() +
#   theme_bw() +
#   labs(title="EXP+ blood",
#         x ="GAGs", 
#         y = "CAGs")

# ggplot(cec, aes(x=gag, y=cag)) +
#   geom_hex() +
#   theme_bw() +
#   labs(title="EXP+ CEC",
#         x ="GAGs", 
#         y = "CAGs")
# dev.off()

# blood_exp <- blood[cag >= 50]
# cec_exp <- cec[cag >= 50]

# blood_nexp <- blood[cag <= 31]
# cec_nexp <- cec[cag <= 31]


# pdf("/home/nchai/projects/pure-target/ctc.pdf")
# plot(cec_exp$cag, cec_exp$gag, main = "EXP+ cornea")
# plot(blood_exp$cag, blood_exp$gag, main = "EXP+ blood")
# plot(cec_nexp$cag, cec_nexp$gag, main = "EXP- cornea")
# plot(blood_nexp$cag, blood_nexp$gag, main = "EXP- blood")
# dev.off()


