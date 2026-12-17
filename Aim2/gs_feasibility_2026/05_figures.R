# 05_figures.R
# Author: Benjamin Narh-Madey
#
# Headline figures for the GS feasibility step.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gs_feasibility_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
TAB  <- file.path(OUT, "tables");  dir.create(TAB, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

side <- fread(file.path(OUT, "random_vs_loco_compare.tsv"))
rand <- fread(file.path(OUT, "gblup_cv_results.tsv"))

# Fig 1: random vs LOCO accuracy per (cycle, trait)
side_long <- melt(side,
                  id.vars = c("cycle","trait","n_acc"),
                  measure.vars = c("acc_random","loco_acc_median"),
                  variable.name = "scheme", value.name = "accuracy")
side_long[, scheme := factor(scheme,
                             levels = c("acc_random","loco_acc_median"),
                             labels = c("Random 5-fold","Leave-cluster-out"))]
# Order by SC random accuracy
trait_order <- side[cycle == "SC"][order(-acc_random), trait]
side_long[, trait := factor(trait, levels = unique(c(trait_order, side$trait)))]

p1 <- ggplot(side_long, aes(trait, accuracy, fill = scheme)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_hline(yintercept = 0, linewidth = 0.4, colour = "grey40") +
  facet_wrap(~ cycle, ncol = 1, scales = "free_x") +
  scale_fill_manual(values = c("Random 5-fold" = "#1b6ca8",
                                "Leave-cluster-out" = "#d62728")) +
  labs(x = NULL, y = "Prediction accuracy (Pearson r)",
       fill = "CV scheme",
       title = "GBLUP CV accuracy: random vs across-cluster",
       subtitle = "Mean BLUE across S1 + S2; n = 98-186 accessions per cycle") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
save_fig(p1, "fig1_random_vs_loco", 11, 6)

# Fig 2: accuracy drop across cluster boundaries
p2 <- ggplot(side[!is.na(acc_collapse)],
             aes(reorder(trait, acc_collapse), acc_collapse, fill = cycle)) +
  geom_col() +
  geom_hline(yintercept = 0, colour = "grey40") +
  coord_flip() +
  scale_fill_manual(values = c(SC = "#7fbf7b", LC = "#af8dc3")) +
  labs(x = NULL, y = "Drop in accuracy: random - LOCO",
       fill = "Cycle",
       title = "Accuracy collapse when crossing K = 3 cluster boundaries",
       subtitle = "Positive = structure-confounded random CV; near zero = structure-agnostic prediction") +
  theme_minimal(base_size = 11)
save_fig(p2, "fig2_acc_collapse", 9, 7)

# Fig 3: kinship distribution
G_obj <- readRDS(file.path(OUT, "G_matrix.rds"))
G_mat <- G_obj$G
diag_dt <- data.table(value = diag(G_mat), type = "self-relationship")
off_dt  <- data.table(value = G_mat[upper.tri(G_mat)], type = "off-diagonal")
combo   <- rbind(diag_dt, off_dt)
p3 <- ggplot(combo, aes(value, fill = type)) +
  geom_histogram(bins = 60, alpha = 0.85, position = "identity") +
  scale_fill_manual(values = c("self-relationship" = "#1b6ca8",
                                "off-diagonal" = "#d62728")) +
  labs(x = "VanRaden G matrix entry", y = "Count",
       fill = NULL,
       title = "Genomic relationship distribution (n = 282 matched accessions)",
       subtitle = sprintf("Diagonal median %.2f (high inbreeding, expected for autogamous peanut)",
                          median(diag(G_mat)))) +
  theme_minimal(base_size = 11)
save_fig(p3, "fig3_kinship_distribution", 8, 5)

# Fig 4: empirical CV vs Daetwyler ceiling
ceil <- rand[!is.na(daet_S1), .(cycle, trait, acc = acc_S1S2, daet = daet_S1)]
p4 <- ggplot(ceil, aes(daet, acc)) +
  geom_point(aes(colour = cycle), size = 2.4, alpha = 0.85) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey40") +
  ggrepel::geom_text_repel(aes(label = trait), size = 2.6, max.overlaps = 16) +
  scale_color_manual(values = c(SC = "#7fbf7b", LC = "#af8dc3")) +
  labs(x = "Daetwyler 2008 ceiling (h^2 = Cullis H2, Ne = 100, L = 8429)",
       y = "Empirical 5-fold CV accuracy",
       colour = "Cycle",
       title = "Empirical GBLUP accuracy vs Daetwyler 2008 ceiling",
       subtitle = "Above the dashed line: random CV inflated relative to the deterministic expectation") +
  theme_minimal(base_size = 11)
save_fig(p4, "fig4_emp_vs_daetwyler", 8, 6)

cat("Figures written to: ", FIG, "\n")
