# 05_trait_correlation_heatmap.R
# Author: Benjamin Narh-Madey
#
# Pearson correlation heatmap of BLUE-corrected agronomic traits, with
# hierarchical clustering of the trait dendrogram. Standard
# trait-relationship panel for any crop GS / GWAS paper (Crossa et al.
# 2017, Werner et al. 2020).
#
# Two panels are produced - one per cycle (SC, LC) - to expose
# cycle-specific covariance between yield-component and architecture
# traits.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT <- file.path(PROJ, "Aim2", "phenotype_met_2026")
FIG <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

blues <- fread(file.path(OUT, "blues_long.tsv"))
blues[, cycle := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]

# Use mean BLUE across S1+S2 per (cycle x treatment x trait)
blues_avg <- blues[, .(BLUE = mean(BLUE, na.rm = TRUE)),
                   by = .(cycle, treatment, trait)]
blues_wide <- dcast(blues_avg, cycle + treatment ~ trait,
                    value.var = "BLUE")

nice <- c(DFF = "Days to first flower", DM = "Days to maturity",
          DFPF = "Days to first peg", D50pcF = "Days to 50% flower",
          PHM_cm = "Plant height", PL_mm = "Pod length",
          PW_mm = "Pod width", SL_mm = "Seed length",
          SW_mm = "Seed width", SHpct = "Shelling %",
          PlantPodWgt = "Plant pod weight", PlantSeedWgt = "Plant seed weight",
          Hundred_PodWgt_g = "100-pod weight",
          Hundred_SeedWgt_g = "100-seed weight",
          PlotPodWgt_g = "Plot pod weight",
          PlotSeedWgt_g = "Plot seed weight",
          PlantStdE = "Plant stand est.", PlantStdM = "Plant stand mat.")

# Hierarchical-clustering order, applied per cycle so each heatmap can
# carry its own ordering (trait covariance differs SC vs LC).
build_corr_panel <- function(cyc) {
  d <- as.data.frame(blues_wide[cycle == cyc])
  trait_cols <- intersect(names(d),
                          c(setdiff(names(blues_wide),
                                     c("cycle","treatment"))))
  trait_cols <- trait_cols[sapply(trait_cols, function(x) {
    sum(!is.na(d[[x]])) >= 30 && sd(d[[x]], na.rm = TRUE) > 0
  })]
  M <- as.matrix(d[, trait_cols])
  cor_M <- cor(M, use = "pairwise.complete.obs", method = "pearson")
  # Hierarchical clustering of traits using 1 - |r| as the dissimilarity.
  hc <- hclust(as.dist(1 - abs(cor_M)), method = "average")
  ordered_traits <- hc$labels[hc$order]
  cor_M <- cor_M[ordered_traits, ordered_traits]
  cor_dt <- as.data.table(as.table(cor_M))
  setnames(cor_dt, c("trait_i","trait_j","r"))
  cor_dt[, trait_i := factor(trait_i, levels = ordered_traits)]
  cor_dt[, trait_j := factor(trait_j, levels = ordered_traits)]
  cor_dt[, trait_i_lab := ifelse(as.character(trait_i) %in% names(nice),
                                  nice[as.character(trait_i)],
                                  as.character(trait_i))]
  cor_dt[, trait_j_lab := ifelse(as.character(trait_j) %in% names(nice),
                                  nice[as.character(trait_j)],
                                  as.character(trait_j))]
  lbl_lvls <- unique(cor_dt[order(trait_i), trait_i_lab])
  cor_dt[, trait_i_lab := factor(trait_i_lab, levels = lbl_lvls)]
  cor_dt[, trait_j_lab := factor(trait_j_lab, levels = lbl_lvls)]
  list(cor_dt = cor_dt, n = nrow(d), n_trait = length(trait_cols))
}

sc <- build_corr_panel("SC")
lc <- build_corr_panel("LC")

plot_corr <- function(obj, title_lab) {
  cor_dt <- obj$cor_dt
  ggplot(cor_dt,
         aes(trait_j_lab, trait_i_lab, fill = r)) +
    geom_tile(colour = "white", linewidth = 0.4) +
    geom_text(aes(label = sprintf("%.2f", r)), size = 2.6,
              colour = "grey15") +
    scale_fill_gradient2(low = "#3b4cc0", mid = "white", high = "#b40426",
                         midpoint = 0, limits = c(-1, 1),
                         name = "Pearson r") +
    labs(x = NULL, y = NULL,
         title = title_lab,
         subtitle = sprintf("Hierarchical clustering on (1 - |r|), average linkage. n = %d accessions, %d traits.",
                            obj$n, obj$n_trait)) +
    theme_q1() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
          axis.text.y = element_text(size = 9),
          panel.grid  = element_blank())
}

p_sc <- plot_corr(sc, "SC trait correlations (BLUE mean across S1+S2)")
p_lc <- plot_corr(lc, "LC trait correlations (BLUE mean across S1+S2)")
p_combo <- p_sc + p_lc + plot_layout(guides = "collect") &
  theme(legend.position = "right")
save_fig_pair(p_combo, FIG, "fig_trait_correlation_heatmap_SCxLC",
              w = 19, h = 9)

# Cycle-difference panel: r_SC - r_LC for the shared traits
shared <- intersect(levels(sc$cor_dt$trait_i_lab),
                    levels(lc$cor_dt$trait_i_lab))
sc_mat <- dcast(sc$cor_dt[trait_i_lab %in% shared & trait_j_lab %in% shared,
                          .(trait_i_lab, trait_j_lab, r)],
                trait_i_lab ~ trait_j_lab, value.var = "r")
lc_mat <- dcast(lc$cor_dt[trait_i_lab %in% shared & trait_j_lab %in% shared,
                          .(trait_i_lab, trait_j_lab, r)],
                trait_i_lab ~ trait_j_lab, value.var = "r")
sc_mat_m <- as.matrix(sc_mat[, -1, with = FALSE]); rownames(sc_mat_m) <- sc_mat$trait_i_lab
lc_mat_m <- as.matrix(lc_mat[, -1, with = FALSE]); rownames(lc_mat_m) <- lc_mat$trait_i_lab
common_traits <- intersect(rownames(sc_mat_m), rownames(lc_mat_m))
common_traits <- intersect(common_traits, colnames(sc_mat_m))
diff_M <- sc_mat_m[common_traits, common_traits] - lc_mat_m[common_traits, common_traits]
diff_dt <- as.data.table(as.table(diff_M))
setnames(diff_dt, c("trait_i","trait_j","delta_r"))
diff_dt[, trait_i := factor(trait_i, levels = common_traits)]
diff_dt[, trait_j := factor(trait_j, levels = common_traits)]

p_diff <- ggplot(diff_dt,
                 aes(trait_j, trait_i, fill = delta_r)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", delta_r)), size = 2.6,
            colour = "grey15") +
  scale_fill_gradient2(low = "#3b4cc0", mid = "white", high = "#b40426",
                       midpoint = 0,
                       limits = c(-max(abs(diff_dt$delta_r), na.rm = TRUE),
                                   max(abs(diff_dt$delta_r), na.rm = TRUE)),
                       name = "delta r (SC - LC)") +
  labs(x = NULL, y = NULL,
       title = "SC - LC trait-correlation difference",
       subtitle = "Red = trait pair more positively correlated in SC than LC; blue = stronger LC correlation.\nHighlights cycle-specific covariance shifts the GS / OCS models must accommodate.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        panel.grid  = element_blank())
save_fig_pair(p_diff, FIG, "fig_trait_correlation_SC_minus_LC",
              w = 11, h = 9)

cat(sprintf("Wrote trait correlation heatmaps in %s\n", FIG))
