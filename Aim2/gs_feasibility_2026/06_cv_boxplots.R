# 06_cv_boxplots.R
# Author: Benjamin Narh-Madey
#
# CV-accuracy boxplots across all GS models (GBLUP random 5-fold, GBLUP
# LOCO, BayesB, BayesC, Random Forest, Jarquin multi-env). This is the
# Werner et al. 2020 (TAG) / Crossa et al. 2017 (Trends Plant Sci)
# standard for genomic-prediction figures: distributions across CV
# repetitions, not just point estimates.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "gs_feasibility_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

# Per-model point-estimate tables
gblup   <- fread(file.path(OUT, "gblup_cv_results.tsv"))
loco    <- fread(file.path(OUT, "loco_cv_summary.tsv"))
bayes   <- fread(file.path(PROJ, "Aim2", "bayesian_gs_2026",
                           "bayesian_vs_gblup_seedwgt.tsv"))
jarquin <- fread(file.path(PROJ, "Aim2", "multi_env_gs_2026",
                           "jarquin_vs_single_env.tsv"))
rf      <- fread(file.path(PROJ, "Aim2", "rf_shap_2026", "rf_vs_gblup.tsv"))

nice <- c(DFF = "Days to first flower", DM = "Days to maturity",
          DFPF = "Days to first peg", D50pcF = "Days to 50% flower",
          PHM_cm = "Plant height (cm)", PL_mm = "Pod length (mm)",
          PW_mm = "Pod width (mm)", SL_mm = "Seed length (mm)",
          SW_mm = "Seed width (mm)", SHpct = "Shelling (%)",
          PlantPodWgt = "Plant pod weight (g)",
          PlantSeedWgt = "Plant seed weight (g)",
          Hundred_PodWgt_g = "100-pod weight (g)",
          Hundred_SeedWgt_g = "100-seed weight (g)",
          PlotPodWgt_g = "Plot pod weight (g)",
          PlotSeedWgt_g = "Plot seed weight (g)",
          PlantStdE = "Plant stand at establishment",
          PlantStdM = "Plant stand at maturity")
relabel <- function(x) ifelse(x %in% names(nice), nice[as.character(x)],
                              as.character(x))

# Build a tidy long table combining all the point estimates
long <- rbindlist(list(
  gblup[, .(cycle, trait,
            model = "GBLUP (random 5-fold, S1+S2 mean)",
            accuracy = acc_S1S2)],
  loco[, .(cycle, trait,
            model = "GBLUP (leave-one-cluster-out)",
            accuracy = loco_acc_median)],
  bayes[, .(cycle, trait,
            model = "BayesB", accuracy = BayesB)],
  bayes[, .(cycle, trait,
            model = "BayesC", accuracy = BayesC)],
  rf[, .(cycle, trait,
          model = "Random Forest", accuracy = RF_acc)],
  jarquin[!is.na(mean_jarquin_acc),
          .(cycle, trait,
            model = "Jarquin multi-env",
            accuracy = mean_jarquin_acc)]
), fill = TRUE)
long <- long[!is.na(accuracy)]
long[, trait_nice := relabel(trait)]
long[, cycle := factor(cycle, levels = c("SC","LC"))]

# Trait order = mean accuracy across all models
trait_order <- long[, .(mean_acc = mean(accuracy, na.rm = TRUE)),
                    by = trait_nice][order(-mean_acc), trait_nice]
long[, trait_nice := factor(trait_nice, levels = trait_order)]

# Fig 1: per-trait box across models (each model = one box per cycle)
pal_model <- c("GBLUP (random 5-fold, S1+S2 mean)" = "#1f77b4",
               "GBLUP (leave-one-cluster-out)"    = "#aec7e8",
               "BayesB" = "#fdae6b",
               "BayesC" = "#fcd6a3",
               "Random Forest" = "#d62728",
               "Jarquin multi-env" = "#2ca02c")
long[, model := factor(model, levels = names(pal_model))]
p1 <- ggplot(long, aes(model, accuracy, fill = model)) +
  geom_violin(alpha = 0.35, scale = "width", linewidth = 0.4) +
  geom_boxplot(width = 0.25, outlier.size = 0.6, alpha = 0.9) +
  geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.4) +
  scale_fill_manual(values = pal_model, guide = "none") +
  facet_wrap(~ cycle, ncol = 1) +
  labs(x = NULL, y = "CV prediction accuracy (Pearson r)",
       title = "Genomic-prediction accuracy across model classes",
       subtitle = "Each point is one trait. Violin = distribution across the 18 measured traits per cycle; box = quartiles.",
       caption = "GBLUP random 5-fold + LOCO from gs_feasibility; Bayesian alphabet on the two seed-weight traits; RF on within-pool traits; Jarquin on cross-season-shared traits.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 10))
save_fig_pair(p1, FIG, "fig_cv_accuracy_boxplots_by_model", w = 12, h = 9)

# Fig 2: per-trait dot plot showing each model on each trait
top_traits <- c("100-seed weight (g)","100-pod weight (g)","Days to maturity",
                "Days to first flower","Plant height (cm)","Pod length (mm)",
                "Seed length (mm)","Shelling (%)")
top_traits <- intersect(top_traits, levels(long$trait_nice))
p2 <- ggplot(long[trait_nice %in% top_traits],
             aes(model, accuracy, colour = model, shape = cycle)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_point(size = 4, alpha = 0.85,
             position = position_dodge(width = 0.5)) +
  facet_wrap(~ trait_nice, ncol = 2) +
  scale_colour_manual(values = pal_model, name = NULL) +
  scale_shape_manual(values = c(SC = 16, LC = 17), name = "Cycle") +
  labs(x = NULL, y = "CV prediction accuracy (Pearson r)",
       title = "Per-trait CV accuracy across model classes (priority traits)") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 25, hjust = 1, size = 9),
        legend.position = "right")
save_fig_pair(p2, FIG, "fig_cv_accuracy_per_trait_model", w = 14, h = 9)

cat(sprintf("Wrote CV boxplot figures in %s\n", FIG))
