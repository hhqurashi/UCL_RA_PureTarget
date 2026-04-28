library(ChAMP)
library(data.table)
library(purrr)
library(dplyr)
library(tidyr)

### Example ###

# myLoad <- cham.load(testDir)
# champ.QC() # Alternatively: QC.GUI()
# myNorm <- champ.norm()
# champ.SVD()
# # If Batch detected, run champ.runCombat() here.
# myDMP <- champ.DMP()
# myDMR <- champ.DMR()
# myBlock <- champ.Block()
# myGSEA <- champ.GSEA()
# myCNA <- champ.CNA()
# If DataSet is Blood samples, run champ.refbase() here. -- we have blood samples? Is it whole blood?
# myRefbase <- champ.refbase()

# testDir=system.file("extdata",package="ChAMPdata")
# myLoad <- champ.load(testDir,arraytype="450K")

# myLoad$pd
# champ.QC()
# myNorm <- champ.norm()

# ## Can probably skip most steps until SVD for PacBio data
# champ.SVD(myNorm)



dirs <- list.files("/home/nchai/NiuzhengChai/pure-target/data/sarah_dmpk_methylation_pipeline/3_cpgtools", pattern = ".bed", full.names = TRUE, recursive = TRUE)

dirs <- dirs[grep('.tbi', dirs, invert = TRUE)]
dirs <- dirs[grep('combined', dirs, invert = TRUE)]

# cec <- dirs[grep('cornea', dirs)]
# cec <- cec[grep('combined', cec, invert = TRUE)]
# cec <- cec[grep('.tbi', cec, invert = TRUE)]

# compare the different alleles of the exp+ CECs with each other - samples 15, 16, 17, 20, 21, 24

exp <- cec[c(1:6,  11:14, 17, 18)]
chrs <- paste0("chr", 1:22)

read_beds <- function(x) { # test not having any cut-off first?
    
    s <- fread(x, select = c("#chrom", "begin", "mod_score"), skip = 7)  # , "cov" 
    bname <- basename(x)
    label <- gsub("mapped_cornea_|_PB_Dec_cpg|.bed", "", bname)
    # label <- strsplit(basename(x), "[.]")[[1]][1]
    names(s) <- c("chr", "start", label)
    cleaned <- s[chr %in% chrs]
    return(cleaned)
}

beds <- lapply(dirs, read_beds) # read all the bed files in

merged <- beds %>% purrr::reduce(full_join, by = c("chr", "start")) # merged them together to form one matrix by outer_join, so we don't lose any sites
# keep only CpG sites with called methylation across all samples
merged <- merged[complete.cases(merged)]
merged[is.na(merged)] <- 0 # convert the NAs into 0, since if the site is not present then presumably not methylated. Also ChAMP does not like NAs
bmat <- as.matrix(merged[, c(3:10)] / 100) # convert the numbers so they range from 0 to 1, like the beta values. Also convert to matrix
rownames(bmat) <- paste(merged$chr, merged$start, sep = ":") # add chr and start coord as rownames (in lieu of probe ID I guess)

pheno <- rep(c("hap1", "hap2"), 4)

outdir <- "/home/nchai/NiuzhengChai/pure-target/output/champ/"
champ.QC(beta = bmat, pheno = pheno, Rplot = FALSE, resultsDir = outdir)
# I think we can skip the probe normalisation

metadata <- data.frame(Sample_Name = colnames(bmat), # has to be a dataframe, not datatable. Also needs more than one column 2 or more factors (these columns cannot be %in% c("Sample_Name", "Project", "filenames", "Basename"))
                        Sample_Plate = NA,
                        Sample_Group = as.factor(pheno),
                        Pool_ID = NA,
                        Project = NA,
                        Sample_Well = NA,
                        Slide = NA,
                        Array = c("revio", "revio", "sequel2", "sequel2", "sequel2", "sequel2", "revio", "revio"),
                        cell_line = c("NA03697", "NA03697", "NA03756", "NA03756", "NA03756", "NA03756","NA03756", "NA03756")) # CEC= "CEC-919", "CEC-919", "CEC-941", "CEC-941", "CEC-847", "CEC-847", "CEC-854", "CEC-854", "CEC-840", "CEC-840", "CEC-933", "CEC-933"

trace(ChAMP::champ.SVD, edit = TRUE) # change "if (class(beta) == "data.frame")" to "if(inherits(beta, 'data.frame'))" - this is after checking for NAs

champ.SVD(beta = bmat, pd = metadata, rgSet = NULL, RGEffect = FALSE, Rplot = FALSE, resultsDir = outdir)

# batch correction
# batch_correct <- champ.runCombat(beta=bmat, pd=metadata, variablename = "biallelic", batchname= "Sample_Group")

# champ.SVD(beta = batch_correct, pd = metadata, rgSet = NULL, RGEffect = FALSE, Rplot = FALSE, resultsDir = "./corrected/")

# champ.QC(beta = batch_correct, pheno = pheno, Rplot = FALSE, resultsDir = "./corrected/")
bmat_edit <- bmat[,-c(5:6)] # take out one of the sequel2 replicates (remove rep2)
meta_edit <- metadata[-c(5:6),] # take out one of the sequel2 replicates (remove rep2)

# DMP analysis
trace(ChAMP::champ.DMP, edit = TRUE) # need to comment out the annotation part, otherwise will return empty dataframe
myDMP <- champ.DMP(beta = bmat, pheno=metadata$Sample_Group, adjPVal = 1, arraytype = "EPIC")
res <- myDMP$hap1_to_hap2
res$id <- rownames(res)
res <- res %>% separate(id, c("chr", "start"))
sorted_res <- res[order(res$chr, res$start),]


fwrite(sorted_res, paste0(outdir, "champ_results_sarah_DMPK_hap1v2_common_sites_only.csv"), row.names = FALSE)

# DMR analysis
myDMR <- champ.DMR(beta = bmat, pheno=metadata$Sample_Group)

# DMB analysis (? what is diff between block and region?)
