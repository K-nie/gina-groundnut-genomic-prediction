# 03_figures.R
# Author: Benjamin Narh-Madey
#
# Q1-grade figures for the A01 / A03 candidate-gene annotation.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "candidate_gene_annotation_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gene300 <- fread(file.path(OUT, "candidate_genes_300kb.tsv"))
arf     <- fread(file.path(OUT, "AhARF_distance_to_peaks.tsv"))

peaks <- data.table(label = c("A01_PodWgt_+/-300kb", "A03_SeedWgt_+/-300kb"),
                    chr   = c("Aradu.A01", "Aradu.A03"),
                    peak  = c(7062568L,   123007478L),
                    short = c("A01 ~7 Mb (LC PodWgt)", "A03 distal (SC SeedWgt)"))

# Fig 1: gene-window zoom plots for A01 + A03
plot_one_window <- function(win_lbl) {
  d <- gene300[window == win_lbl]
  pk <- peaks[label == win_lbl]
  d[, mid_kb := ((start + end) / 2 - pk$peak) / 1e3]
  d[, type := ifelse(candidate, "Candidate seed-trait", "Other gene")]
  d[, type := factor(type, levels = c("Candidate seed-trait","Other gene"))]
  short_note <- substr(d$note, 1, 38)
  d[, lbl := ifelse(candidate, short_note, "")]
  ggplot(d, aes(mid_kb, ifelse(candidate, 1.2, 0.8))) +
    geom_segment(aes(x = (start - pk$peak)/1e3, xend = (end - pk$peak)/1e3,
                     y = ifelse(candidate, 1.2, 0.8), yend = ifelse(candidate, 1.2, 0.8),
                     colour = type), linewidth = 3.2) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "#d62728", linewidth = 0.7) +
    geom_text_repel(aes(label = lbl, colour = type),
                    size = 3.2, max.overlaps = 25,
                    nudge_y = 0.45, segment.size = 0.3, seed = 20260607) +
    scale_colour_manual(values = c("Candidate seed-trait" = "#1b6ca8",
                                    "Other gene" = "grey55"),
                        name = NULL) +
    scale_y_continuous(limits = c(0.5, 2.0), breaks = NULL) +
    labs(x = sprintf("Distance from %s peak (kb)", pk$short),
         y = NULL,
         title = pk$short,
         subtitle = sprintf("%d genes in ±300 kb; %d candidate seed-trait. Red dashed = GWAS peak.",
                            nrow(d), sum(d$candidate))) +
    theme_q1() +
    theme(legend.position = "bottom",
          panel.grid.major.y = element_blank())
}

g_A01 <- plot_one_window("A01_PodWgt_+/-300kb")
g_A03 <- plot_one_window("A03_SeedWgt_+/-300kb")
p_combo <- g_A01 / g_A03 +
  plot_annotation(title = "Candidate seed-trait genes within ±300 kb of the two GWAS peaks",
                  subtitle = "Each bar is one gene (start to end on Aradu); blue = AUX/IAA / MADS / expansin / cell-wall / starch / TF / etc.; grey = other. Dashed red = GWAS peak position.",
                  theme = theme(plot.title    = element_text(face = "bold", size = 16),
                                plot.subtitle = element_text(size = 12, colour = "grey25")))
save_fig_pair(p_combo, FIG, "fig_candidate_genes_zoom_A01_A03", w = 13, h = 10)

# Fig 2: AhARF gene positions vs peaks
arf[, dist_Mb := dist_to_peak / 1e6]
arf[, peak_short := ifelse(peak_label == "A01_PodWgt",
                            "A01 ~7 Mb (LC PodWgt)",
                            "A03 distal (SC SeedWgt)")]
arf[, gene_short := sub(".*\\.", "", gene_id)]
extract_arf <- function(s) {
  m <- regmatches(s, regexpr("auxin response factor [0-9]+", s))
  if (length(m) == 0) "ARF-related" else m
}
arf[, arf_type := sapply(note, extract_arf)]
arf[, arf_type := paste0(arf_type, " (", gene_short, ")")]

p2 <- ggplot(arf[order(dist_Mb)][, .SD[1:8], by = peak_short],
             aes(dist_Mb, reorder(arf_type, -dist_Mb), fill = chr)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = sprintf("%.1f Mb", dist_Mb)),
            hjust = -0.1, size = 3.5, colour = "grey20") +
  facet_wrap(~ peak_short, scales = "free_y", ncol = 1) +
  scale_fill_manual(values = c("Aradu.A01" = "#1f77b4", "Aradu.A03" = "#2ca02c"),
                    name = "Chromosome") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(x = "Distance from GWAS peak (Mb, log scale)",
       y = NULL,
       title = "AhARF gene-family members nearest the A01 + A03 GWAS peaks",
       subtitle = "AhARF4 sits 3.1 Mb from the A03 peak — inside the long-LD window for Aradu.A03 (no LD decay within 5 Mb).\nAhARF2 (Lu 2025 master gene) is 15.4 Mb away — too far to tag.") +
  theme_q1() +
  theme(strip.text = element_text(face = "bold", size = 13))
save_fig_pair(p2, FIG, "fig_AhARF_distances", w = 11, h = 8)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
