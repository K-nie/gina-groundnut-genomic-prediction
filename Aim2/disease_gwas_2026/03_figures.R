# 03_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "disease_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

her  <- fread(file.path(OUT, "disease_heritability.tsv"))
rep_ <- fread(file.path(OUT, "disease_across_season_r.tsv"))
per_trait <- fread(file.path(OUT, "disease_gwas_per_trait.tsv"))

her[, cycle := substr(env, 4, 5)]
her[, season := substr(env, 1, 2)]
her[, trait_id := paste(disease, metric, sep = "_")]
her[, cycle := factor(cycle, levels = c("SC","LC"))]
her[, season := factor(season, levels = c("S1","S2"))]

# Fig 1: heritability heatmap
p1 <- ggplot(her, aes(season, trait_id, fill = H2_cullis)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", H2_cullis)), size = 4, fontface = "bold") +
  facet_wrap(~ cycle, nrow = 1) +
  scale_fill_gradient2(low = "white", mid = "#fdae6b", high = "#1b6ca8",
                       midpoint = 0.5, limits = c(0, 1),
                       breaks = c(0, 0.25, 0.5, 0.75, 1),
                       name = "Cullis H²") +
  labs(x = "Season", y = "Disease × metric",
       title = "Disease-trait heritability per (cycle, season)",
       subtitle = "AUDPC-based BLUEs from the alpha-lattice model. ELS / LLS / RS = early / late leaf spot / rust; SV = severity score, INC = incidence %.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_disease_heritability_heatmap", w = 10, h = 7)

# Fig 2: across-season r per trait
rep_[, cycle := factor(cycle, levels = c("SC","LC"))]
rep_[, trait_id := paste(disease, metric, sep = "_")]
p2 <- ggplot(rep_[!is.na(r_Pear)], aes(trait_id, r_Pear, fill = cycle)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = pal_cycle, name = "Cycle") +
  ylim(c(-0.3, 1)) +
  labs(x = NULL, y = "Pearson r (S1 vs S2 BLUE)",
       title = "Across-season repeatability of disease BLUEs",
       subtitle = "Cross-season Pearson r per (cycle, disease × metric); compare to within-season Cullis H² in fig 1.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig_pair(p2, FIG, "fig_disease_across_season_r", w = 11, h = 6)

# Fig 3: GWAS max -log10p per (cycle, disease, metric) - documents the structure-confounding
per_trait[, cycle := factor(cycle, levels = c("SC","LC"))]
per_trait[, trait_id := paste(disease, metric, sep = "_")]
bonf <- -log10(0.05 / 8429)
p3 <- ggplot(per_trait, aes(trait_id, max_nlogp, fill = cycle)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  geom_hline(yintercept = bonf, colour = "red", linetype = "dashed", linewidth = 0.5) +
  geom_hline(yintercept = 4, colour = "grey50", linetype = "dotted", linewidth = 0.5) +
  annotate("text", x = 0.5, y = bonf + 0.4, label = sprintf("Bonferroni = %.2f", bonf),
           hjust = 0, size = 3.5, colour = "red") +
  scale_fill_manual(values = pal_cycle, name = "Cycle") +
  labs(x = NULL, y = expression(Maximum~-log[10](p)),
       title = "Disease GWAS maximum −log10(p) per trait",
       subtitle = "Identical maxima across uncorrelated traits within the same (cycle, n) indicate residual structure confounding — see disease_gwas README.",
       caption = "rrBLUP K + 5 PC mixed model. SC n = 192, LC n = 102.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig_pair(p3, FIG, "fig_disease_gwas_max_nlogp", w = 11, h = 6)

cat(sprintf("Wrote 3 paired figures in %s\n", FIG))
