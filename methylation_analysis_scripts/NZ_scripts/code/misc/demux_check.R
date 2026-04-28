library(data.table)
library(dplyr)

before <- fread("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/f35t_demux_before_ccs_zmw.txt", header = F) # 11811 reads
after <- fread("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/f35t_demux_after_ccs_zmws.txt", header = F) # 11641 reads

common <- inner_join(before, after, by ="V1") # 11481

fwrite(common, "/home/nchai/NiuzhengChai/pure-target/output/interruption_check/zmws_in_common.txt", sep = "\t", col.names = F)

extras1 <- anti_join(before, common, by = "V1")
extras2 <- anti_join(after, common, by = "V1")

extras <- full_join(extras1, extras2, by = "V1")

fwrite(extras, "/home/nchai/NiuzhengChai/pure-target/output/interruption_check/misMatched_zmws.txt", sep = "\t", col.names = F)


metrics <- fread("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/misMatched_zmws_metrics.txt", header = F)

metrics$id <- seq.int(nrow(metrics))

list_of_dt <- split(metrics, cut(metrics$id, breaks = 491, labels = FALSE))


to_table <- function(x) {

    a <- as.data.table(t(x[,1:2]))
    colnames(a) <- unname(unlist(a[1,]))
    a <- a[-1]
    return(a)

}


list_of_rows <- lapply(list_of_dt, to_table)

metrics_dt <- rbindlist(list_of_rows)
cols <- setdiff(colnames(metrics_dt), c("zmw:", "status:", "has_tandem_repeat:"))
for (col in cols) metrics_dt[, (col) := as.numeric(metrics_dt[[col]])]

status <- table(metrics_dt$"status:")
tandem_repeat <- table(metrics_dt$"has_tandem_repeat:")

pdf("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/misMatched_metrics.pdf")
hist(metrics_dt$"_time_ms_draft:", main = "Draft time")
hist(metrics_dt$"_time_ms_polish:", main = "Polish time")
hist(metrics_dt$"_time_ms_qvs:", main = "QVS time")
hist(metrics_dt$"effective_coverage:", main = "Effective coverage")
hist(metrics_dt$"insert_size:", main = "Insert size")
hist(metrics_dt$"num_full_passes:", main = "Number of full passes")
hist(metrics_dt$"polymerase_length:", main = "Polymerase length")
hist(metrics_dt$"predicted_accuracy:", main = "Predicted accuracy")
hist(metrics_dt$"wall_end:", main = "Wall end")
hist(metrics_dt$"wall_start:", main = "Wall start")
barplot(status,las=2, cex.names = 0.5, main = "Status")
barplot(tandem_repeat, main = "Has tandem repeats")
dev.off()



## Compare metrics to called ZMWs

called <- fread("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/zmws_in_common.txt")
sampled <- called[sample(nrow(called), 500), ] # 500 to match the 491 mismatched ZMWs

fwrite(sampled, "/home/nchai/NiuzhengChai/pure-target/output/interruption_check/selected_matched_zmws.txt", col.names = F)





metrics <- fread("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/matched_zmws_metrics.txt", header = F, sep=":")

metrics$id <- seq.int(nrow(metrics))

list_of_dt <- split(metrics, cut(metrics$id, breaks = 500, labels = FALSE))


to_table <- function(x) {

    a <- as.data.table(t(x[,1:2]))
    colnames(a) <- unname(unlist(a[1,]))
    a <- a[-1]
    return(a)

}


list_of_rows <- lapply(list_of_dt, to_table)

metrics_dt <- rbindlist(list_of_rows)
cols <- setdiff(colnames(metrics_dt), c("zmw", "status", "has_tandem_repeat"))
for (col in cols) metrics_dt[, (col) := as.numeric(metrics_dt[[col]])]

status <- table(metrics_dt$"status")
tandem_repeat <- table(metrics_dt$"has_tandem_repeat")

pdf("/home/nchai/NiuzhengChai/pure-target/output/interruption_check/matched_metrics.pdf")
hist(metrics_dt$"_time_ms_draft", main = "Draft time")
hist(metrics_dt$"_time_ms_polish", main = "Polish time")
hist(metrics_dt$"_time_ms_qvs", main = "QVS time")
hist(metrics_dt$"effective_coverage", main = "Effective coverage")
hist(metrics_dt$"insert_size", main = "Insert size")
hist(metrics_dt$"num_full_passes", main = "Number of full passes")
hist(metrics_dt$"polymerase_length", main = "Polymerase length")
hist(metrics_dt$"predicted_accuracy", main = "Predicted accuracy")
hist(metrics_dt$"wall_end", main = "Wall end")
hist(metrics_dt$"wall_start", main = "Wall start")
barplot(status,las=2, cex.names = 0.5, main = "Status")
barplot(tandem_repeat, main = "Has tandem repeats")
dev.off()
