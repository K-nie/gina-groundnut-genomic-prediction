# 02_figures.R
# Author: Benjamin Narh-Madey
#
# Q1-grade figures for the Jarquin 2014 reaction-norm multi-environment
# GS analysis.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "multi_env_gs_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

cmp <- fread(file.path(OUT, "jarquin_vs_single_env.tsv"))
res <- fread(file.path(OUT, "multi_env_gs_results.tsv"))

cmp <- cmp[!is.na(mean_jarquin_acc) & !is.na(single_env_acc)]
cmp[, cycle := factor(cycle, levels = c("SC","LC"))]
cmp[, gain_over_single_env := mean_jarquin_acc - single_env_acc]
trait_order_vec <- unique(cmp[order(-gain_over_single_env), trait])
cmp[, trait_order := factor(trait, levels = trait_order_vec)]

nice <- c(DFF = "Days to first flower",
          DM  = "Days to maturity",
          PHM_cm = "Plant height (cm)",
          PL_mm = "Pod length (mm)",
          PW_mm = "Pod width (mm)",
          SL_mm = "Seed length (mm)",
          SW_mm = "Seed width (mm)",
          SHpct = "Shelling (%)")
relabel <- function(x) ifelse(x %in% names(nice), nice[as.character(x)], as.character(x))

# Fig 1: gain over single-env GBLUP per trait
p1 <- ggplot(cmp, aes(reorder(trait, gain_over_single_env), gain_over_single_env, fill = cycle)) +
  geom_col(width = 0.7, position = position_dodge(0.75)) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  scale_fill_manual(values = pal_cycle, name = "Cycle") +
  coord_flip() +
  scale_x_discrete(labels = function(x) relabel(x)) +
  labs(x = NULL, y = "Multi-env (Jarquin) accuracy − single-env GBLUP accuracy",
       title = "Multi-environment GS gain over single-env GBLUP",
       subtitle = "Positive = reaction-norm GxE kernel recovers prediction accuracy.\nNegative on PHM confirms the S1 / S2 metric protocol shift (3-plant average vs single plant).",
       caption = "Jarquin 2014 reaction-norm BGLR; 6000 Gibbs iter, 1500 burn-in. n = 175 (SC) / 96 (LC).") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_jarquin_gain", w = 9, h = 6)

# Fig 2: single-env vs multi-env scatter
p2 <- ggplot(cmp, aes(single_env_acc, mean_jarquin_acc, colour = cycle, shape = cycle)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 4, alpha = 0.85) +
  geom_text_repel(aes(label = relabel(trait)), size = 3.5, max.overlaps = 30,
                  box.padding = 0.5, force = 4, seed = 20260607) +
  scale_colour_manual(values = pal_cycle, name = "Cycle") +
  scale_shape_manual(values = c(SC = 16, LC = 17), name = "Cycle") +
  coord_equal() +
  labs(x = "Single-env GBLUP accuracy",
       y = "Multi-env Jarquin accuracy",
       title = "Single-env GBLUP vs multi-env Jarquin per (cycle, trait)",
       subtitle = "Above the dashed identity = multi-env model recovers accuracy from the cross-season GxE structure.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_jarquin_vs_single_scatter", w = 9, h = 8)

# Fig 3: held-season detail (S1-held vs S2-held)
res <- res[!is.na(acc)]
res[, cycle := factor(cycle, levels = c("SC","LC"))]
res[, held := factor(held_season, levels = c("S1","S2"),
                     labels = c("Predict S1 from S2","Predict S2 from S1"))]
res[, trait_nice := relabel(trait)]
trait_order <- res[, .(mean_acc = mean(acc)), by = trait_nice][order(-mean_acc), trait_nice]
res[, trait_nice := factor(trait_nice, levels = trait_order)]
p3 <- ggplot(res, aes(trait_nice, acc, fill = held)) +
  geom_col(width = 0.7, position = position_dodge(0.8)) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  facet_wrap(~ cycle, ncol = 1, scales = "free_y") +
  scale_fill_brewer(palette = "Set2", name = NULL) +
  coord_flip() +
  labs(x = NULL, y = "Prediction accuracy (Pearson r)",
       title = "Cross-season prediction accuracy under the Jarquin reaction-norm kernel",
       subtitle = "S1-held = predict Season 1 BLUEs from Season 2; S2-held = predict Season 2 from Season 1.") +
  theme_q1()
save_fig_pair(p3, FIG, "fig_jarquin_held_season_detail", w = 11, h = 9)

cat(sprintf("Wrote 3 paired (PNG + PDF) figures in %s\n", FIG))
