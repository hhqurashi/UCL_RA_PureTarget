#!/usr/bin/env Rscript

library(ggplot2)
library(readxl)
library(dplyr)
library(scales)
library(stringr)

# ---- INPUT ----
xlsx_file <- "/media/pontikos_nas2/HarisQurashi/projects/6_PureTarget_TCF4_in_exp_pos_FECD/outputs_checking_UCL2026/run5_per_sample_read_summary.xlsx"
out_dir <- dirname(xlsx_file)

df <- read_excel(xlsx_file, sheet = "Summary") %>%
  mutate(
    n_hifi_reads_all = suppressWarnings(as.numeric(n_hifi_reads_all)),
    n_reads_TRGT_spanning = suppressWarnings(as.numeric(n_reads_TRGT_spanning)),
    avg_read_length_TRGT_spanning = suppressWarnings(as.numeric(avg_read_length_TRGT_spanning)),
    min_read_length_TRGT_spanning = suppressWarnings(as.numeric(min_read_length_TRGT_spanning)),
    max_read_length_TRGT_spanning = suppressWarnings(as.numeric(max_read_length_TRGT_spanning))
  )

# ---- Build readable unique labels ----
df <- df %>%
  mutate(
    tissue = case_when(
      str_detect(sample_name, "^blood_") ~ "blood",
      str_detect(sample_name, "^cornea_") ~ "cornea",
      str_detect(sample_name, "^imm_cornea_") ~ "imm_cornea",
      TRUE ~ "other"
    ),
    display_label = case_when(
      str_detect(sample_dir, "^sample_41_F35T_rep") ~ sample_dir,
      TRUE ~ paste0(sample_dir, " | ", tissue)
    )
  )

# order by TRGT read count, then average length
df <- df %>%
  arrange(n_reads_TRGT_spanning, avg_read_length_TRGT_spanning)

df$display_label <- factor(df$display_label, levels = df$display_label)

# ---- Plot 1: TRGT spanning reads per sample ----
max_reads <- suppressWarnings(max(df$n_reads_TRGT_spanning, na.rm = TRUE))
if (!is.finite(max_reads)) max_reads <- 0

p1 <- ggplot(df, aes(x = display_label, y = n_reads_TRGT_spanning)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  scale_y_continuous(
    breaks = seq(0, ceiling(max_reads), by = 1),
    labels = label_number(accuracy = 1)
  ) +
  theme_bw(base_size = 12) +
  labs(
    title = "Run 5: TRGT spanning reads per sample",
    x = "Sample",
    y = "Number of TRGT spanning reads"
  )

ggsave(
  file.path(out_dir, "run5_TRGT_spanning_reads_per_sample.png"),
  p1, width = 10, height = 6, dpi = 300
)

# ---- Plot 2: Average TRGT spanning read length per sample ----
df_len <- df %>%
  filter(!is.na(avg_read_length_TRGT_spanning))

p2 <- ggplot(df_len, aes(x = display_label, y = avg_read_length_TRGT_spanning)) +
  geom_col(fill = "darkgreen") +
  coord_flip() +
  scale_y_continuous(labels = label_comma()) +
  theme_bw(base_size = 12) +
  labs(
    title = "Run 5: Average TRGT spanning read length per sample",
    x = "Sample",
    y = "Average TRGT spanning read length (bp)"
  )

ggsave(
  file.path(out_dir, "run5_TRGT_spanning_avg_read_length_per_sample.png"),
  p2, width = 10, height = 6, dpi = 300
)

# ---- Plot 3: Min-max range with mean overlaid ----
df_range <- df %>%
  filter(
    !is.na(min_read_length_TRGT_spanning),
    !is.na(max_read_length_TRGT_spanning),
    !is.na(avg_read_length_TRGT_spanning)
  )

p3 <- ggplot(df_range, aes(x = display_label)) +
  geom_linerange(
    aes(
      ymin = min_read_length_TRGT_spanning,
      ymax = max_read_length_TRGT_spanning
    ),
    linewidth = 1,
    colour = "grey40"
  ) +
  geom_point(
    aes(y = avg_read_length_TRGT_spanning),
    size = 2.5,
    colour = "purple"
  ) +
  coord_flip() +
  scale_y_continuous(labels = label_comma()) +
  theme_bw(base_size = 12) +
  labs(
    title = "Run 5: TRGT spanning read length range per sample",
    x = "Sample",
    y = "TRGT spanning read length (bp)"
  )

ggsave(
  file.path(out_dir, "run5_TRGT_spanning_read_length_range_per_sample.png"),
  p3, width = 10, height = 6, dpi = 300
)

cat("[DONE] Plots saved to:", out_dir, "\n")