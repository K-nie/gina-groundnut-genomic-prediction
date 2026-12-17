# 02_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "c3_demography_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

ne_bins <- fread(file.path(OUT, "Ne_per_distance_bin.tsv"))
ne_head <- fread(file.path(OUT, "Ne_headline.tsv"))
f3      <- fread(file.path(OUT, "f3_statistics.tsv"))

# Fig 1: headline Ne bar
ne_long <- melt(ne_head, id.vars = c("cluster","n_bins"),
                measure.vars = c("median_Ne_recent","median_Ne_ancient"),
                variable.name = "epoch", value.name = "Ne")
ne_long[, epoch := factor(epoch, levels = c("median_Ne_ancient","median_Ne_recent"),
                          labels = c("Ancient (> 500 gen)","Recent (< 1000 gen)"))]
ne_long[, cluster := factor(cluster, levels = c("C1","C2","C3"))]

p1 <- ggplot(ne_long, aes(cluster, Ne, fill = epoch)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  geom_text(aes(label = sprintf("%.0f", Ne)),
            position = position_dodge(0.8), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("Ancient (> 500 gen)" = "#7f7f7f",
                                "Recent (< 1000 gen)" = "#d62728"),
                    name = NULL) +
  labs(x = "K = 3 sNMF cluster", y = "Effective population size (Ne)",
       tag = "a") +
  theme_q1() +
  theme(plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0.015, 0.985))
save_fig_pair(p1, FIG, "fig_Ne_per_epoch", w = 9, h = 6)

# Fig 2: f3-statistic with interpretation
f3[, sign_lbl := ifelse(value < 0, "Negative (admixed)", "Positive (distinct lineage)")]
p2 <- ggplot(f3, aes(reorder(test, value), value, fill = sign_lbl)) +
  geom_col(width = 0.6) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.3f", value)),
            hjust = ifelse(f3$value >= 0, -0.2, 1.2), size = 4) +
  coord_flip() +
  scale_fill_manual(values = c("Negative (admixed)" = "#fdae6b",
                                "Positive (distinct lineage)" = "#1b6ca8"),
                    name = NULL) +
  labs(x = NULL, y = "f3-statistic", tag = "b") +
  theme_q1() +
  theme(legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0.015, 0.985))
save_fig_pair(p2, FIG, "fig_f3_statistic", w = 9, h = 5)

cat(sprintf("Wrote 2 additional paired figures in %s\n", FIG))
