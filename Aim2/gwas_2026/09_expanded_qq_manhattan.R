# 09_expanded_qq_manhattan.R
# Author: Benjamin Narh-Madey
#
# Panel-wide expanded GWAS (all 18 agronomic traits x SC + LC) QC and
# coverage figures. Companion to script 08 which only covered the
# anchored seed-weight pair. This script delivers the full-trait QQ
# grid and a max -log10p heatmap so the paper can document the
# "negative-result coverage" for every trait at panel scale.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gw <- fread(file.path(OUT, "gwas_expanded_all.tsv"))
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
                     n_markers = .N,
                     n_acc     = n_acc[1]),
                 keyby = .(cycle, trait, trait_nice)]
fwrite(lambda_tbl, file.path(OUT, "expanded_lambda_gc_per_panel.tsv"),
       sep = "\t")
cat(sprintf("Expanded panel-wide GWAS: %d (cycle x trait) panels\n",
            nrow(lambda_tbl)))

# ----- Fig 1 : QQ grid for all 36 panels (4 columns)
build_qq <- function(d, n_thin = 4000) {
  p <- d$p[is.finite(d$p) & d$p > 0 & d$p <= 1]
  m <- length(p)
  if (m < 100) return(NULL)
  obs <- -log10(sort(p))
  exp_ <- -log10(sort(ppoints(m)))
  n_top <- min(400, m)
  top_idx <- seq(m - n_top + 1, m)
  bulk_idx <- seq(1, m - n_top)
  if (length(bulk_idx) > n_thin) {
    bulk_idx <- bulk_idx[round(seq(1, length(bulk_idx),
                                    length.out = n_thin))]
  }
  keep <- sort(c(bulk_idx, top_idx))
  data.table(expected = exp_[keep], observed = obs[keep])
}
qq_dt <- gw[, build_qq(.SD), by = .(cycle, trait, trait_nice)]
qq_dt <- merge(qq_dt,
               lambda_tbl[, .(cycle, trait, lambda_GC, max_nlogp, n_acc)],
               by = c("cycle","trait"))
qq_dt[, panel_lab := sprintf("%s | %s\nlambda_GC=%.2f  max=-log10p=%.1f  n=%d",
                              cycle, trait_nice, lambda_GC, max_nlogp,
                              n_acc)]
panel_order <- unique(qq_dt[order(-lambda_GC), panel_lab])
qq_dt[, panel_lab := factor(panel_lab, levels = panel_order)]

p_qq <- ggplot(qq_dt, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45",
              linetype = "dashed", linewidth = 0.4) +
  geom_point(aes(colour = cycle), size = 0.5, alpha = 0.7) +
  facet_wrap(~ panel_lab, ncol = 6, scales = "free") +
  scale_colour_manual(values = pal_cycle, name = "Cycle") +
  labs(x = expression("Expected " * -log[10](p)),
       y = expression("Observed " * -log[10](p)),
       title = "Expanded panel-wide GWAS QQ grid - all 18 agronomic traits x SC/LC",
       subtitle = "Diagonal = uniform null. Panels are ordered by lambda_GC. SC + sub-traits sit on the diagonal; LC panels with shared top-tail spikes are the structure-confounded set documented in the panel-wide story.") +
  theme_q1() +
  theme(strip.text = element_text(face = "bold", size = 7,
                                  lineheight = 1.1),
        panel.spacing = unit(0.55, "lines"))
save_fig_pair(p_qq, FIG, "fig_expanded_qq_grid_18trait", w = 20, h = 14)

# ----- Fig 2 : max -log10p heatmap across all 18 traits
lambda_tbl[, max_capped := pmin(max_nlogp, 12)]
trait_order <- lambda_tbl[, .(m = mean(max_nlogp, na.rm = TRUE)),
                          by = trait_nice][order(-m), trait_nice]
lambda_tbl[, trait_nice := factor(trait_nice, levels = trait_order)]
p_heat <- ggplot(lambda_tbl, aes(cycle, trait_nice, fill = max_capped)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", max_nlogp)), size = 3.5) +
  scale_fill_gradient2(low = "white", mid = "#fdae6b", high = "#d62728",
                       midpoint = 4, limits = c(2, 12),
                       name = expression(Max ~ -log[10](p))) +
  labs(x = "Cycle", y = NULL,
       title = "Expanded panel-wide GWAS - max -log10p per trait",
       subtitle = "Tile values capped at 12 for colour; full max printed inside each cell. Bonferroni at 5.23 (8,429 markers, alpha = 0.05).") +
  theme_q1() +
  theme(axis.text.y = element_text(size = 11))
save_fig_pair(p_heat, FIG, "fig_expanded_maxnlogp_18trait", w = 9, h = 9)

cat(sprintf("Wrote 2 paired expanded GWAS QC figures in %s\n", FIG))
