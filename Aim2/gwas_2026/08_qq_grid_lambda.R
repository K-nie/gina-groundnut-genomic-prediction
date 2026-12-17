# 08_qq_grid_lambda.R
# Author: Benjamin Narh-Madey
#
# Panel-wide GWAS QQ-plot grid with lambda_GC reported per panel. The
# canonical GWAS quality-control figure (Devlin & Roeder 1999, Power
# et al. 2010, Yang et al. 2014). Reviewer-mandatory companion to the
# Manhattan.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT <- file.path(PROJ, "Aim2", "gwas_2026")
FIG <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gw <- fread(file.path(OUT, "gwas_all.tsv"))
gw <- gw[grepl("^(Aradu|Araip)", chr) & is.finite(neglog10p)]
gw[, p := 10 ^ (-neglog10p)]
gw[, cycle := factor(cycle, levels = c("SC","LC"))]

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
gw[, trait_nice := ifelse(trait %in% names(nice), nice[trait], trait)]

calc_lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  if (length(p) < 100) return(NA_real_)
  chi2 <- qchisq(1 - p, df = 1)
  median(chi2, na.rm = TRUE) / qchisq(0.5, df = 1)
}

lambda_tbl <- gw[, .(lambda_GC = calc_lambda_gc(p),
                     max_nlogp = max(neglog10p, na.rm = TRUE),
                     n_markers = .N),
                 keyby = .(cycle, trait, trait_nice)]
fwrite(lambda_tbl, file.path(OUT, "lambda_gc_per_panel.tsv"), sep = "\t")
cat(sprintf("lambda_GC computed for %d (cycle x trait) panels\n",
            nrow(lambda_tbl)))

# Use a thinned set of points for the QQ to keep file size manageable
# (every nth point in the bulk null, all top hits kept).
build_qq <- function(d, n_thin = 5000) {
  p <- d$p[is.finite(d$p) & d$p > 0 & d$p <= 1]
  m <- length(p)
  if (m < 100) return(NULL)
  exp_p_all <- ppoints(m)
  obs <- -log10(sort(p))
  exp_ <- -log10(sort(exp_p_all))
  n_top <- min(500, m)
  top_idx <- seq(m - n_top + 1, m)
  bulk_idx <- seq(1, m - n_top)
  if (length(bulk_idx) > n_thin) {
    bulk_idx <- bulk_idx[round(seq(1, length(bulk_idx), length.out = n_thin))]
  }
  keep <- sort(c(bulk_idx, top_idx))
  data.table(expected = exp_[keep], observed = obs[keep])
}

qq_dt <- gw[, build_qq(.SD), by = .(cycle, trait, trait_nice)]
qq_dt <- merge(qq_dt,
               lambda_tbl[, .(cycle, trait, lambda_GC, max_nlogp)],
               by = c("cycle","trait"))
qq_dt[, panel_lab := sprintf("%s | %s\nlambda_GC = %.2f  max -log10p = %.1f",
                             cycle, trait_nice, lambda_GC, max_nlogp)]
panel_order <- unique(qq_dt[order(-lambda_GC), panel_lab])
qq_dt[, panel_lab := factor(panel_lab, levels = panel_order)]

p_qq <- ggplot(qq_dt, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45",
              linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(colour = cycle), size = 0.55, alpha = 0.7) +
  facet_wrap(~ panel_lab, ncol = 6, scales = "free") +
  scale_colour_manual(values = pal_cycle, name = "Cycle") +
  labs(x = expression("Expected " * -log[10](p)),
       y = expression("Observed " * -log[10](p)),
       title = "Panel-wide GWAS QQ-plot grid with lambda_GC",
       subtitle = "Diagonal = uniform null expectation. lambda_GC = median(chi^2_obs) / median(chi^2_exp); 0.95-1.05 is the well-controlled band.\nThe LC sweep panels with lambda_GC > 1.5 are the structure-confounded set documented in gwas_2026/README; SC panels sit on the diagonal.") +
  theme_q1() +
  theme(strip.text = element_text(face = "bold", size = 8,
                                  lineheight = 1.1),
        panel.spacing = unit(0.6, "lines"))
save_fig_pair(p_qq, FIG, "fig_panel_qq_grid_lambda", w = 18, h = 13)

# Companion: lambda_GC summary by cycle
p_lam <- ggplot(lambda_tbl,
                aes(cycle, lambda_GC, colour = cycle)) +
  geom_hline(yintercept = 1.0, linetype = "dashed",
             colour = "grey30", linewidth = 0.5) +
  geom_jitter(width = 0.15, size = 2.2, alpha = 0.85) +
  scale_colour_manual(values = pal_cycle, guide = "none") +
  labs(x = "Cycle", y = expression(lambda[GC]),
       title = "Genomic-inflation lambda_GC per (cycle x trait) panel",
       subtitle = "Each point = one trait's panel-wide GWAS. SC sits near 1.0 (well-controlled); LC panels deviate, consistent with the residual-structure signature flagged in the heatmap.") +
  theme_q1()
save_fig_pair(p_lam, FIG, "fig_panel_lambda_summary", w = 9, h = 5.5)

cat(sprintf("Wrote 2 paired GWAS QQ / lambda_GC figures in %s\n", FIG))
