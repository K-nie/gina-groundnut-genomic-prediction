# 06_ammi_gge_biplot.R
# Author: Benjamin Narh-Madey
#
# AMMI (Gauch 1988) + GGE biplot (Yan & Tinker 2006) analysis on the
# alpha-lattice-adjusted BLUEs across the four (season x cycle)
# environments. Decomposes the genotype x environment interaction into
# principal components and identifies which-won-where + stability
# ranking. Replaces a missing piece of the MET pipeline: until now the
# panel-wide GxE story was implicit; this script makes it explicit.
#
# References:
#   Gauch HG. 1988. Model selection and validation for yield trials with
#     interaction. Biometrics 44:705-715.
#   Yan W, Tinker NA. 2006. Biplot analysis of multi-environment trial
#     data: Principles and applications. Can J Plant Sci 86:623-645.
#   Finlay KW, Wilkinson GN. 1963. The analysis of adaptation in a
#     plant-breeding programme. Aust J Agric Res 14:742-754.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(statgenGxE)
  library(statgenSTA)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "phenotype_met_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

blues <- fread(file.path(OUT, "blues_long.tsv"))
blues[, cycle := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]

# Focus on agronomic + disease BLUEs that exist in all four envs
shared_traits <- c("PHM_cm","DM","DFF","PL_mm","PW_mm","SL_mm","SW_mm")
shared_traits <- intersect(shared_traits, unique(blues$trait))
cat(sprintf("Shared-across-env trait set: %s\n",
            paste(shared_traits, collapse = ", ")))

# Build a TD list: one trial per (env, trait) is overkill; we want each
# trait as its own MET. Pivot BLUE to wide (env x genotype) for AMMI.
ammi_fits <- list()
gge_fits <- list()
for (tr in shared_traits) {
  d <- blues[trait == tr, .(env, treatment, BLUE)]
  if (uniqueN(d$env) < 3) next
  # statgenGxE expects a TD object built from a data frame with
  # genotype, env, trial, BLUE.
  d_long <- d[, .(genotype = treatment, env = env, BLUE = BLUE,
                   trial = env)]
  td <- statgenSTA::createTD(data = as.data.frame(d_long),
                              genotype = "genotype",
                              trial = "trial")
  fitAmmi <- tryCatch(
    statgenGxE::gxeAmmi(TD = td, trait = "BLUE", nPC = 2),
    error = function(e) NULL)
  if (is.null(fitAmmi)) next
  ammi_fits[[tr]] <- fitAmmi
  fitGGE <- tryCatch(
    statgenGxE::gxeAmmi(TD = td, trait = "BLUE", center = TRUE,
                        scale = "none", byYear = FALSE, nPC = 2),
    error = function(e) NULL)
  gge_fits[[tr]] <- fitGGE
}

# Stability summary per trait (AMMI Stability Value - ASV)
stab_dt <- rbindlist(lapply(names(ammi_fits), function(tr) {
  f <- ammi_fits[[tr]]
  if (is.null(f$envScores) || is.null(f$genoScores)) return(NULL)
  g_sc <- as.data.table(f$genoScores, keep.rownames = "genotype")
  # ASV = sqrt((SS_PC1 / SS_PC2 * PC1)^2 + PC2^2)
  ssratio <- (f$importance[1, 1] / f$importance[1, 2]) ^ 2
  g_sc[, ASV := sqrt(ssratio * PC1 ^ 2 + PC2 ^ 2)]
  g_sc[, trait := tr]
  g_sc
}))
fwrite(stab_dt, file.path(OUT, "ammi_stability_per_genotype.tsv"),
       sep = "\t")

# ----- Figure 1: AMMI1 biplot for the priority trait (PHM_cm) -----
# Plant height: largest H<sup>2</sup> across all four environments.
priority <- "PHM_cm"
if (!is.null(ammi_fits[[priority]])) {
  f <- ammi_fits[[priority]]
  env_sc <- as.data.table(f$envScores, keep.rownames = "env")
  geno_sc <- as.data.table(f$genoScores, keep.rownames = "genotype")
  ve <- f$importance[2, 1:2] * 100
  p1 <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_point(data = geno_sc, aes(PC1, PC2),
               colour = "#7f7f7f", size = 0.8, alpha = 0.5) +
    geom_segment(data = env_sc,
                  aes(x = 0, y = 0, xend = PC1, yend = PC2),
                  arrow = arrow(length = unit(0.18, "cm")),
                  colour = "#d62728", linewidth = 0.7) +
    geom_text(data = env_sc, aes(PC1, PC2, label = env),
               vjust = -0.5, fontface = "bold", colour = "#d62728",
               size = 4) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]),
         y = sprintf("PC2 (%.1f%%)", ve[2]),
         title = sprintf("AMMI biplot - Plant height (PHM_cm) across 4 environments"),
         subtitle = "Red arrows = environment loadings (S1_SC, S1_LC, S2_SC, S2_LC); grey points = genotypes. Genotypes near the origin are widely adapted; genotypes far from the origin are environment-specific.") +
    theme_q1()
  save_fig_pair(p1, FIG, "fig_ammi_biplot_PHM", w = 11, h = 7)
}

# ----- Figure 2: ASV ranking per trait -----
asv_summary <- stab_dt[, .(median_ASV = median(ASV, na.rm = TRUE),
                            mean_ASV   = mean(ASV, na.rm = TRUE),
                            max_ASV    = max(ASV, na.rm = TRUE)),
                        by = trait]
p2 <- ggplot(stab_dt[trait %in% asv_summary$trait], aes(trait, ASV)) +
  geom_boxplot(fill = "#1f77b4", alpha = 0.4, outlier.size = 0.7) +
  labs(x = NULL, y = "AMMI Stability Value (ASV)",
       title = "ASV distribution per trait across the panel",
       subtitle = "Smaller ASV = wider adaptation across the 4 environments; larger ASV = stronger GxE.\nPurdy et al. 1972 / Wricke 1962 / Eskridge 1990 - stability statistics from the AMMI decomposition.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_fig_pair(p2, FIG, "fig_ammi_ASV_per_trait", w = 9, h = 6)

# ----- Figure 3: GGE which-won-where for priority -----
# statgenGxE doesn't directly produce the which-won-where polygon, so
# we draw the GGE biplot using the same scores and overlay the convex
# hull of the genotype scores.
if (!is.null(gge_fits[[priority]])) {
  f <- gge_fits[[priority]]
  env_sc <- as.data.table(f$envScores, keep.rownames = "env")
  geno_sc <- as.data.table(f$genoScores, keep.rownames = "genotype")
  hull_idx <- chull(geno_sc$PC1, geno_sc$PC2)
  hull <- geno_sc[hull_idx]
  ve <- f$importance[2, 1:2] * 100
  p3 <- ggplot() +
    geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_polygon(data = hull, aes(PC1, PC2),
                  fill = NA, colour = "grey55", linewidth = 0.5) +
    geom_point(data = geno_sc, aes(PC1, PC2),
                colour = "#7f7f7f", size = 0.8, alpha = 0.5) +
    geom_segment(data = env_sc,
                  aes(x = 0, y = 0, xend = PC1, yend = PC2),
                  arrow = arrow(length = unit(0.18, "cm")),
                  colour = "#d62728", linewidth = 0.7) +
    geom_text(data = env_sc, aes(PC1, PC2, label = env),
               vjust = -0.5, fontface = "bold", colour = "#d62728",
               size = 4) +
    labs(x = sprintf("PC1 (%.1f%%)", ve[1]),
         y = sprintf("PC2 (%.1f%%)", ve[2]),
         title = "GGE which-won-where biplot - PHM_cm",
         subtitle = "Convex hull of genotype scores + environment vectors. Vertex genotype closest to an environment vector = the winner for that environment.") +
    theme_q1()
  save_fig_pair(p3, FIG, "fig_gge_whichwonwhere_PHM", w = 11, h = 7)
}

cat(sprintf("Wrote AMMI + GGE figures in %s\n", FIG))
