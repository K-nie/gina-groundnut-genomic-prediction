# 02_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "rf_shap_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

cmp <- fread(file.path(OUT, "rf_vs_gblup.tsv"))
cmp[, cycle := factor(cycle, levels = c("SC","LC"))]
nice <- c(DFF = "Days to first flower",
          DM  = "Days to maturity",
          PHM_cm = "Plant height (cm)",
          Hundred_PodWgt_g = "100-pod weight (g)",
          Hundred_SeedWgt_g = "100-seed weight (g)",
          SHpct = "Shelling (%)",
          PlotPodWgt_g = "Plot pod weight (g)",
          PlotSeedWgt_g = "Plot seed weight (g)")
cmp[, trait_nice := ifelse(trait %in% names(nice), nice[trait], trait)]

# Fig 1: RF vs GBLUP grouped bar
long_d <- melt(cmp[, .(cycle, trait_nice, GBLUP, RF_acc)],
               id.vars = c("cycle","trait_nice"),
               variable.name = "model", value.name = "accuracy")
long_d[, model := factor(model, levels = c("GBLUP","RF_acc"),
                          labels = c("GBLUP","Random Forest"))]

p1 <- ggplot(long_d, aes(trait_nice, accuracy, fill = model)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  facet_wrap(~ cycle, ncol = 1) +
  scale_fill_manual(values = c("GBLUP" = "#1b6ca8", "Random Forest" = "#fdae6b"),
                    name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "5-fold CV accuracy (Pearson r)",
       title = "Random Forest does not beat GBLUP on within-pool traits",
       subtitle = "Tested on traits where GBLUP underperformed in gs_feasibility.\nArgues against marker × marker epistasis as the explanation for within-pool-only prediction.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_rf_vs_gblup", w = 11, h = 8)

# Fig 2: gain over GBLUP
cmp[, gain := RF_acc - GBLUP]
cmp[, sign_lbl := ifelse(gain > 0, "RF beats GBLUP", "GBLUP beats RF")]
p2 <- ggplot(cmp, aes(reorder(trait_nice, gain), gain, fill = sign_lbl)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  facet_wrap(~ cycle, ncol = 2) +
  geom_text(aes(label = sprintf("%+.2f", gain)),
            hjust = ifelse(cmp$gain >= 0, -0.1, 1.1), size = 3.4) +
  scale_fill_manual(values = c("RF beats GBLUP" = "#7fbf7b",
                                "GBLUP beats RF" = "#d62728"),
                    name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "RF accuracy − GBLUP accuracy",
       title = "RF − GBLUP per trait",
       subtitle = "RF loses by 0.16 to 0.60 on traits where GBLUP is genuinely predictive; only wins on traits where GBLUP is negative (no useful baseline).") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_rf_gain_over_gblup", w = 12, h = 6)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
