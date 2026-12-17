# 02_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "within_cluster_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

d <- fread(file.path(OUT, "within_cluster_per_trait_summary.tsv"))
d[, cluster_lbl := factor(paste0("C", cluster),
                          levels = c("C1","C2","C3"))]
d[, cycle := factor(cycle, levels = c("SC","LC"))]
bonf <- -log10(0.05 / 8429)

nice <- c(DFF = "Days to first flower", DM = "Days to maturity",
          DFPF = "Days to first peg", D50pcF = "Days to 50% flower",
          PHM_cm = "Plant height (cm)", PL_mm = "Pod length (mm)",
          PW_mm = "Pod width (mm)", SL_mm = "Seed length (mm)",
          SW_mm = "Seed width (mm)", SHpct = "Shelling (%)",
          PlantPodWgt = "Plant pod weight", PlantSeedWgt = "Plant seed weight",
          Hundred_PodWgt_g = "100-pod weight (g)",
          Hundred_SeedWgt_g = "100-seed weight (g)",
          PlotPodWgt_g = "Plot pod weight (g)",
          PlotSeedWgt_g = "Plot seed weight (g)",
          PlantStdE = "Plant stand at est.", PlantStdM = "Plant stand at mat.")
d[, trait_nice := ifelse(trait %in% names(nice), nice[trait], trait)]

# Fig 1: max -log10p heatmap per (cluster, cycle, trait)
p1 <- ggplot(d, aes(cycle, trait_nice, fill = max_nlogp)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", max_nlogp)), size = 3.2) +
  facet_grid(. ~ cluster_lbl) +
  scale_fill_gradient2(low = "white", mid = "#fdae6b", high = "#d62728",
                       midpoint = 4, limits = c(2, 12),
                       name = expression(Max~-log[10](p))) +
  labs(x = "Cycle", y = NULL,
       title = "Within-cluster GWAS: maximum −log10(p) per trait",
       subtitle = "C2 SC (n = 162–165) is the cleanest within-pool GWAS substrate. C1 LC (n = 76–81) shows residual structure-inflation.",
       caption = sprintf("Bonferroni at α = 0.05 / 8,429 = %.2f. Empty cells = trait not measured in that cluster × cycle.", bonf)) +
  theme_q1() +
  theme(axis.text.y = element_text(size = 10))
save_fig_pair(p1, FIG, "fig_within_cluster_maxnlogp", w = 11, h = 8)

# Fig 2: n_above_bonf bar per (cluster, cycle)
agg <- d[, .(n_above_bonf = sum(n_above_bonf),
              n_above_4    = sum(n_above_4),
              n_trait      = .N),
          by = .(cluster_lbl, cycle)]
agg_long <- melt(agg, id.vars = c("cluster_lbl","cycle","n_trait"),
                 measure.vars = c("n_above_bonf","n_above_4"),
                 variable.name = "threshold", value.name = "n_markers")
agg_long[, threshold := factor(threshold, levels = c("n_above_4","n_above_bonf"),
                                labels = c("Suggestive (−log10p ≥ 4)", "Bonferroni"))]
p2 <- ggplot(agg_long, aes(cycle, n_markers, fill = threshold)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  facet_wrap(~ cluster_lbl, ncol = 3) +
  scale_fill_manual(values = c("Suggestive (−log10p ≥ 4)" = "#fdae6b",
                                "Bonferroni" = "#d62728"),
                    name = NULL) +
  labs(x = "Cycle", y = "Significant markers (summed across traits)",
       title = "Significant marker counts per cluster × cycle",
       subtitle = "C1 LC inflation (n = 76 – 81) ≠ real hits — same structure-confounding pattern seen in the panel-wide LC GWAS expanded sweep.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_within_cluster_sig_counts", w = 11, h = 6)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
