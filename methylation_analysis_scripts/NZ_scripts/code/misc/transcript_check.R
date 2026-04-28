library(data.table)
library(dplyr)

tcf4 <- fread("/home/nchai/NiuzhengChai/pure-target/data/tcf4_transcripts.txt", sep ="\t")

quants <- list.files("/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants", pattern = ".sf", full.names = TRUE, recursive = TRUE)

samples <- c("C9", "C10", "C11", "C14", "E138", "E140", "E149", "NE125", "NE141", "NE145")

paths <- quants[c(7:9, 18, 20:22, 25:27)]

tpmslist <- sapply(paths, fread, simplify = FALSE)

tcf4_quants <- lapply(tpmslist, function(x) {
    a <- x[Name %in% tcf4$"Transcript stable ID version"]
    return(a)
})


exp <- rbind(tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/E138_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/E140_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/E149_quant/quant.sf")

nexp <- rbind(tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/NE125_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/NE141_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/NE145_quant/quant.sf")

cont <- rbind(tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/C10_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/C11_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/C14_quant/quant.sf",
                    tcf4_quants$"/media/pontikos_nas2/NathanHaffordTear/SalmonQuantsBatch123/quants/C9_quant/quant.sf")



for (i in int) {

    a <- exp[Name == i]
    b <- cont[Name == i]
    test <- wilcox.test(a$TPM, b$TPM, exact = FALSE)
    print(i)
    print(test)
}

int <- c(
    "ENST00000568673.5",
    "ENST00000540999.5",
    "ENST00000627136.2",
    "ENST00000566514.5",
    "ENST00000630319.2",
    "ENST00000627685.2",
    "ENST00000626425.2",
    "ENST00000563824.5",
    "ENST00000568147.5",
    "ENST00000563888.6",
    "ENST00000562847.5"
)
