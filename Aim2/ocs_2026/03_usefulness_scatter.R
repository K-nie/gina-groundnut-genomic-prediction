# 03_usefulness_scatter.R
# Author: Benjamin Narh-Madey
#
# Cross-usefulness scatter: predicted progeny SD vs midparent GEBV.
# Usefulness criterion U = midparent + i * sigma_ms (Schnell 1982; Bonk
# et al. 2016; Allier et al. 2019; Lehermeier et al. 2017).
#
# Identifies high-usefulness candidate crosses for the next breeding
# cycle, complementing the OCS contribution recommendations.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
FIG  <- file.path(PROJ, "Aim2", "ocs_2026", "figures")
dir.create(FIG, showWarnings = FALSE)

prog_var <- fread(file.path(PROJ, "Aim2", "heterotic_test_2026",
                            "predicted_progeny_variance.tsv"))

blues  <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues_S2 <- blues[grepl("^S2_", env)]
blues_S2[, cycle := substr(env, 4, 5)]
gebv_df <- merge(blues_S2[trait %in% c("Hundred_SeedWgt_g","Hundred_PodWgt_g"),
                          .(cycle, T_code = treatment, trait, BLUE)],
                 bridge[, .(cycle, T_code, geno_name)],
                 by = c("cycle","T_code"))
gebv_wide <- dcast(gebv_df, geno_name + cycle ~ trait, value.var = "BLUE",
                   fun.aggregate = mean)
gebv_wide[, gebv_index := scale(Hundred_SeedWgt_g)[, 1] +
                          scale(Hundred_PodWgt_g)[, 1]]
gebv_wide <- gebv_wide[!is.na(gebv_index)]
gebv_lkp <- gebv_wide[, .(gebv = mean(gebv_index, na.rm = TRUE)),
                      by = geno_name]
setkey(gebv_lkp, geno_name)

prog_var[, midparent_gebv := (gebv_lkp[parent1, gebv] +
                               gebv_lkp[parent2, gebv]) / 2]
prog_var <- prog_var[!is.na(midparent_gebv) & is.finite(var_ms)]
intensity <- 1.755   # top 10% selection
prog_var[, usefulness := midparent_gebv + intensity * sqrt(pmax(var_ms, 0))]
top12 <- prog_var[order(-usefulness)][1:12]
top12[, lab := paste0(substr(sub("^[A-Za-z0-9]+_", "", parent1), 1, 14),
                      " x ",
                      substr(sub("^[A-Za-z0-9]+_", "", parent2), 1, 14))]
fwrite(prog_var, file.path(PROJ, "Aim2", "ocs_2026",
                            "cross_usefulness_table.tsv"), sep = "\t")
fwrite(top12,    file.path(PROJ, "Aim2", "ocs_2026",
                            "top12_usefulness_crosses.tsv"), sep = "\t")

p_use <- ggplot(prog_var,
                aes(midparent_gebv, sqrt(var_ms),
                    colour = cluster_pair)) +
  geom_point(size = 1.2, alpha = 0.55) +
  geom_point(data = top12,
             aes(midparent_gebv, sqrt(var_ms)),
             colour = "#d62728", size = 3.4) +
  geom_text_repel(data = top12,
                  aes(midparent_gebv, sqrt(var_ms), label = lab),
                  inherit.aes = FALSE,
                  size = 2.8, colour = "grey15",
                  segment.size = 0.25, max.overlaps = 30,
                  seed = 20260608, force = 8, box.padding = 0.5) +
  scale_colour_manual(values = c("C1 x C1" = "#1f77b4",
                                  "C1 x C2" = "#fdae6b",
                                  "C2 x C2" = "#2ca02c"),
                      name = "Cluster pair") +
  labs(x = "Midparent GEBV (standardised seed-weight index)",
       y = expression(sqrt(sigma[ms]^2) * " (predicted Mendelian-sampling SD)"),
       title = "Cross usefulness - progeny SD vs midparent GEBV",
       subtitle = sprintf("Usefulness U = midparent + i * sigma_ms with i = %.3f (top 10%% intensity). Red points = top 12 crosses by U.\nSchnell 1982; Bonk et al. 2016; Allier et al. 2019. Heterotic C1 x C2 crosses cluster in the high-sigma region.",
                          intensity)) +
  theme_q1()
save_fig_pair(p_use, FIG, "fig_ocs_usefulness_scatter", w = 12, h = 8)

cat(sprintf("Wrote usefulness scatter in %s\n", FIG))
