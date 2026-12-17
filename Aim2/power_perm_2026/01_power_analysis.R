# 01_power_analysis.R
# Author: Benjamin Narh-Madey
#
# GWAS power analysis: minimum detectable QTL effect size at the
# observed sample size and trait heritability, under K + 5 PC mixed
# model and the Bonferroni significance threshold.
#
# Method: per-trait detectable PVE follows Visscher et al. 2017 review
# of GWAS power:
#   PVE_min ~ chi2_critical / (n * (1 - background_variance_explained))
# where chi2_critical = qchisq(1 - alpha/M, df = 1), M = number of
# tests (markers tested), n = effective sample size, and the
# background_variance is what kinship + PCs already absorb.
#
# Simpler analytical form (Yang et al. 2014):
#   For a typical GWAS at alpha_B = 0.05 / M, the smallest detectable
#   PVE at 80% power is approximately
#       PVE_min = (NCP_80 + chi2_crit) / n
#   where NCP_80 ~ 7.85 (the non-centrality parameter for 80% power),
#   and chi2_crit ~ qchisq(1 - 0.05/M, 1).
#
# References:
#   Visscher PM et al. 2017. 10 years of GWAS discovery. Am J Hum Genet 101:5-22.
#   Yang J et al. 2014. Advantages and pitfalls in the application of
#     mixed-model association methods. Nat Genet 46:100-106.
#   Klein RJ. 2007. Power analysis for genome-wide association studies.
#     BMC Genet 8:58.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "power_perm_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Inputs
her <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "heritability_cullis.tsv"))
n_markers <- nrow(fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv")))
cat(sprintf("markers tested: %d\n", n_markers))

# Per-trait per-cycle effective sample size: from GWAS results
gw_summary <- fread(file.path(PROJ, "Aim2", "gwas_2026", "gwas_expanded_per_trait_summary.tsv"))
samp <- gw_summary[, .(cycle, trait, n_acc)]

# Detectable PVE at 80% power, Bonferroni alpha = 0.05
alpha_B <- 0.05 / n_markers
chi2_crit <- qchisq(1 - alpha_B, df = 1)
NCP_80 <- 7.85
detectable_pve <- function(n, H2) {
  pve_eff <- (NCP_80 + chi2_crit) / n
  # Trait H2 is the upper bound on what markers can detect; effect-size
  # is expressed relative to trait genetic variance.
  pve_geno <- pve_eff / H2
  pve_geno
}

# Detectable additive effect (allelic) given MAF = 0.10, 0.20, 0.30
# Var_g(QTL) = 2 * p * (1 - p) * a^2  =>  a = sqrt(PVE_geno * sigma_g^2 / (2pq))
detectable_a <- function(n, H2, MAF, sigma_g_sq = 1) {
  pve_geno <- detectable_pve(n, H2)
  sigma_q  <- pve_geno * sigma_g_sq
  sqrt(sigma_q / (2 * MAF * (1 - MAF)))
}

# Apply per trait per cycle
samp <- merge(samp, her[, .(cycle = sub("S[12]_", "", env),
                            season = substr(env, 1, 2), trait, H2 = H2_cullis)],
              by = c("cycle","trait"), all.x = TRUE)
samp <- samp[!is.na(H2)]
samp[, season := factor(season)]
samp[, pve_eff := (NCP_80 + chi2_crit) / n_acc]
samp[, pve_geno := pve_eff / H2]
samp[pve_geno > 1, pve_geno := NA]
samp[, a_MAF20 := sqrt(pve_geno / (2 * 0.2 * 0.8))]

# Average per trait across seasons
per_trait <- samp[, .(mean_n = mean(n_acc, na.rm = TRUE),
                       mean_H2 = mean(H2, na.rm = TRUE),
                       mean_pve_eff = mean(pve_eff, na.rm = TRUE),
                       mean_pve_geno = mean(pve_geno, na.rm = TRUE),
                       n_seasons_used = sum(!is.na(H2))),
                  by = .(cycle, trait)]
per_trait <- per_trait[!is.nan(mean_pve_geno)]
fwrite(per_trait[order(cycle, mean_pve_geno)],
       file.path(OUT, "detectable_PVE_per_trait.tsv"), sep = "\t")
cat("\n--- detectable PVE (genotypic variance) per (cycle, trait) ---\n")
print(per_trait[order(cycle, mean_pve_geno)])

# Headline: minimum detectable PVE for the smallest LC trait subset
cat(sprintf("\nBonferroni alpha = %.2e\n", alpha_B))
cat(sprintf("Critical chi^2 = %.2f\n", chi2_crit))
cat(sprintf("NCP at 80%% power = %.2f\n", NCP_80))
cat(sprintf("\nAt n = 98 (smallest LC), H2 = 0.85, detectable PVE_geno = %.3f (= %.0f%% of genotypic variance)\n",
            detectable_pve(98, 0.85), 100 * detectable_pve(98, 0.85)))
cat(sprintf("At n = 182 (SC), H2 = 0.85, detectable PVE_geno = %.3f (= %.0f%% of genotypic variance)\n",
            detectable_pve(182, 0.85), 100 * detectable_pve(182, 0.85)))
cat(sprintf("At n = 282 (all matched), H2 = 0.85, detectable PVE_geno = %.3f (= %.0f%% of genotypic variance)\n",
            detectable_pve(282, 0.85), 100 * detectable_pve(282, 0.85)))

# Figure: detectable PVE vs n at varying H2
grid <- CJ(n = seq(50, 500, by = 10),
           H2 = c(0.5, 0.7, 0.85, 0.95))
grid[, pve := detectable_pve(n, H2)]
grid <- grid[pve <= 1]
p1 <- ggplot(grid, aes(n, pve, colour = factor(H2))) +
  geom_line(linewidth = 0.6) +
  geom_vline(xintercept = c(98, 182, 282), linetype = "dashed", colour = "grey50") +
  geom_text(data = data.frame(n = c(98, 182, 282),
                              label = c("LC n=98", "SC n=182", "all n=282")),
            aes(n, 0.95, label = label), inherit.aes = FALSE,
            size = 3, hjust = -0.1, vjust = 1) +
  scale_colour_brewer(palette = "Set1", name = "Cullis H2") +
  scale_y_continuous(labels = scales::percent_format()) +
  labs(x = "Effective sample size (n)",
       y = "Minimum detectable QTL effect (% of genotypic variance)",
       title = "GWAS power at Bonferroni alpha = 0.05",
       subtitle = sprintf("Markers tested = %d, NCP at 80%% power = 7.85", n_markers)) +
  theme_minimal(base_size = 11)
save_fig(p1, "fig_power_curves", 8, 5)

# Per-trait power summary plot
per_trait_for_plot <- per_trait[!is.na(mean_pve_geno)]
per_trait_for_plot[, cycle_factor := factor(cycle, levels = c("SC","LC"))]
p2 <- ggplot(per_trait_for_plot,
             aes(reorder(trait, mean_pve_geno), mean_pve_geno, fill = cycle_factor)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  coord_flip() +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_manual(values = c(SC = "#7fbf7b", LC = "#af8dc3")) +
  labs(x = NULL, y = "Minimum detectable QTL effect (% of genotypic variance)",
       fill = "Cycle",
       title = "Per-trait GWAS detectability ceiling") +
  theme_minimal(base_size = 10)
save_fig(p2, "fig_per_trait_power", 8, 7)

cat(sprintf("\nOutputs in: %s\n", OUT))
