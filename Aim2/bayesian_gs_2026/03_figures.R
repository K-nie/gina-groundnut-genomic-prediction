# 03_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "bayesian_gs_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

d <- fread(file.path(OUT, "bayesian_vs_gblup_seedwgt.tsv"))
d[, cycle := factor(cycle, levels = c("SC","LC"))]
d[, trait_nice := ifelse(trait == "Hundred_PodWgt_g", "100-pod weight (g)",
                         "100-seed weight (g)")]

# Long for grouped bar
long_d <- melt(d[, .(cycle, trait_nice, GBLUP, BayesB, BayesC)],
               id.vars = c("cycle","trait_nice"),
               variable.name = "model", value.name = "accuracy")
long_d[, model := factor(model, levels = c("GBLUP","BayesB","BayesC"))]
long_d[, x_grp := paste(cycle, trait_nice, sep = "\n")]

p1 <- ggplot(long_d, aes(x_grp, accuracy, fill = model)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_text(aes(label = sprintf("%.3f", accuracy)),
            position = position_dodge(0.8), vjust = -0.5, size = 3.4) +
  scale_fill_manual(values = c(GBLUP = "#1b6ca8",
                                BayesB = "#fdae6b",
                                BayesC = "#7fbf7b"),
                    name = "Model") +
  ylim(c(0, 0.65)) +
  labs(x = NULL, y = "5-fold CV accuracy (Pearson r)",
       title = "Bayesian-alphabet GS vs GBLUP on the two seed-weight traits",
       subtitle = "BayesB (sparsity-inducing prior) and BayesC are essentially tied with GBLUP across all four cycle × trait combinations.",
       caption = "BGLR, 5,000 Gibbs iter, 1,000 burn-in. 5-fold CV × 5 reps; median across reps.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_bayes_vs_gblup", w = 9, h = 6)

# Fig 2: gain over GBLUP
gain_d <- d[, .(cycle, trait_nice,
                BayesB_gain = BayesB - GBLUP,
                BayesC_gain = BayesC - GBLUP)]
gain_long <- melt(gain_d, id.vars = c("cycle","trait_nice"),
                  variable.name = "model", value.name = "gain")
gain_long[, model := factor(model, levels = c("BayesB_gain","BayesC_gain"),
                            labels = c("BayesB − GBLUP", "BayesC − GBLUP"))]

p2 <- ggplot(gain_long, aes(paste(cycle, trait_nice, sep = "\n"), gain, fill = model)) +
  geom_col(position = position_dodge(0.8), width = 0.7) +
  geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%+.3f", gain)),
            position = position_dodge(0.8),
            vjust = ifelse(gain_long$gain >= 0, -0.5, 1.5), size = 3.4) +
  scale_fill_manual(values = c("BayesB − GBLUP" = "#fdae6b",
                                "BayesC − GBLUP" = "#7fbf7b"),
                    name = NULL) +
  ylim(c(-0.04, 0.04)) +
  labs(x = NULL, y = "Accuracy gain over GBLUP",
       title = "Bayesian alphabet does not pay back its cost on this panel",
       subtitle = "Even at the seed-weight traits with documented major-effect QTL (A03 distal SeedWgt, A01 ~7 Mb PodWgt), gains are within ±0.03.\nGBLUP stays the operational choice for the 2025+ breeding programme.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_bayes_gain_over_gblup", w = 9, h = 5.5)

cat(sprintf("Wrote 2 paired figures in %s\n", FIG))
