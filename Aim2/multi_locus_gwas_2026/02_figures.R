# 02_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "multi_locus_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

ml <- fread(file.path(OUT, "multi_locus_summary.tsv"))
single <- fread(file.path(PROJ, "Aim2", "gwas_2026", "gwas_all.tsv"))

# Fig 1: bar of number of significant loci surviving multi-locus correction
ml[, cycle := factor(cycle, levels = c("SC","LC"))]
ml[, trait_nice := ifelse(trait == "Hundred_PodWgt_g", "100-pod weight (g)",
                          ifelse(trait == "Hundred_SeedWgt_g", "100-seed weight (g)", trait))]

p1 <- ggplot(ml, aes(trait_nice, n_significant_loci, fill = cycle)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  scale_fill_manual(values = pal_cycle, name = "Cycle") +
  scale_y_continuous(breaks = 0:5) +
  labs(x = NULL, y = "Significant loci (multi-locus conditional GWAS)",
       title = "Number of loci surviving multi-locus conditional GWAS",
       subtitle = "BLINK-style: iteratively add LD-pruned top markers as fixed effects. Bonferroni-equivalent significance.",
       caption = "rrBLUP K + 5 PC. SC n = 182, LC n = 98. 2 Mb LD-pruning window.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_multilocus_n_loci", w = 9, h = 5)

# Fig 2: single-locus -log10p Manhattan with detected multi-locus markers highlighted
single <- single[grepl("^(Aradu|Araip)", chr)]
chr_levels <- c(paste0("Aradu.A0", c(1:9,"10")), paste0("Araip.B0", c(1:9,"10")))
single[, chr := factor(chr, levels = chr_levels)]
single[, cycle := factor(cycle, levels = c("SC","LC"))]
chr_max <- single[, .(max_pos = max(pos)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
single <- merge(single, chr_max[, .(chr, offset)], by = "chr")
single[, cumpos := pos + offset]
chr_centers <- single[, .(center = mean(cumpos)), by = chr]

# Highlight markers detected by multi-locus
detected <- unique(unlist(strsplit(ml[n_significant_loci > 0, detected_markers], ";")))
single[, detected_ml := marker %in% detected]
single[, trait_nice := ifelse(trait == "Hundred_PodWgt_g", "100-pod weight",
                              ifelse(trait == "Hundred_SeedWgt_g", "100-seed weight", trait))]

bonf <- -log10(0.05 / nrow(single[!duplicated(marker)]))

p2 <- ggplot(single, aes(cumpos, neglog10p, colour = chr)) +
  geom_point(size = 0.6, alpha = 0.55) +
  geom_point(data = single[detected_ml == TRUE],
             aes(cumpos, neglog10p), colour = "#d62728", size = 3, shape = 18) +
  geom_hline(yintercept = bonf, linetype = "dashed", colour = "red", linewidth = 0.4) +
  scale_x_continuous(breaks = chr_centers$center,
                     labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                     expand = c(0.005, 0.005)) +
  scale_colour_manual(values = rep(c("#1f77b4","#7f7f7f"), 10), guide = "none") +
  facet_grid(cycle ~ trait_nice) +
  labs(x = NULL, y = expression(-log[10](p)),
       title = "Multi-locus surviving markers on the single-locus Manhattan",
       subtitle = "Red diamonds = markers retained after BLINK conditional GWAS. Red dashed line = Bonferroni.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_fig_pair(p2, FIG, "fig_multilocus_on_manhattan", w = 12, h = 7)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
