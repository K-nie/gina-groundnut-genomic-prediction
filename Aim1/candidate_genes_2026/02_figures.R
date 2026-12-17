# 02_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "candidate_genes_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

regions <- fread(file.path(OUT, "curated_candidate_regions.tsv"))
overlap <- fread(file.path(OUT, "gwas_fst_candidate_overlap.tsv"))

# Fig 1: curated literature QTL map
regions[, chr_order := match(chr,
                             c(paste0("Aradu.A0", c(1:9,"10")),
                               paste0("Araip.B0", c(1:9,"10"))))]
regions[, chr := factor(chr,
                        levels = c(paste0("Aradu.A0", c(1:9,"10")),
                                   paste0("Araip.B0", c(1:9,"10"))))]
p1 <- ggplot(regions, aes(xmin = start / 1e6, xmax = end / 1e6,
                          ymin = as.integer(chr) - 0.3,
                          ymax = as.integer(chr) + 0.3,
                          fill = trait_class)) +
  geom_rect(colour = "white", linewidth = 0.3) +
  geom_text(aes(x = (start + end) / 2e6, y = as.integer(chr),
                label = locus_id), size = 2.8, colour = "white") +
  scale_y_continuous(breaks = seq_along(levels(regions$chr)),
                     labels = levels(regions$chr)) +
  scale_fill_brewer(palette = "Set2", name = "Trait class") +
  labs(x = "Position (Mb)", y = NULL,
       title = "Curated literature QTL intervals on Aradu / Araip",
       subtitle = "13 published peanut QTL regions used to ground the GWAS + Fst overlap analysis.",
       caption = "Source: Chu 2020, Pandey 2020, Hake 2017, Wang 2019, Kayam 2017, Khera 2016, Wang 2018, Shirasawa 2018.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_literature_qtl_map", w = 11, h = 7)

# Fig 2: overlap counts per (source, locus)
counts <- overlap[, .N, keyby = .(source, locus_id, region_trait)]
counts[, source := factor(source)]
p2 <- ggplot(counts, aes(reorder(locus_id, N), N, fill = source)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  geom_text(aes(label = N), position = position_dodge(0.8),
            hjust = -0.3, size = 3.5) +
  facet_wrap(~ region_trait, scales = "free_y", ncol = 1) +
  scale_fill_brewer(palette = "Set1", name = "Source") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  coord_flip() +
  labs(x = NULL, y = "Number of overlapping markers / windows",
       title = "GWAS + F_ST overlap with literature QTL intervals",
       subtitle = "Top hits at -log10(p) ≥ 3 (GWAS) and top-1% (Fst) intersected with the 13 curated literature QTL.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_qtl_overlap_counts", w = 11, h = 9)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
