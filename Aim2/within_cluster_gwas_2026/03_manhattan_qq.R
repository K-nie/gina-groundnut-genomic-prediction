# 03_manhattan_qq.R
# Author: Benjamin Narh-Madey
#
# Within-cluster GWAS Manhattan + QQ + lambda_GC figures. The previous
# summary heatmap / bar chart did not show *where* the within-cluster
# signal sits; this script delivers the canonical GWAS QC + result
# panels expected at Q1 review (Power-Visscher 2010; Yang et al. 2014).
#
# Outputs:
#   fig_within_cluster_manhattan_top9        3 x 3 Manhattan grid for the
#                                            top-9 (cluster x cycle x trait)
#                                            by max -log10p.
#   fig_within_cluster_qq_grid                QQ-plot grid with lambda_GC
#                                            per (cluster x cycle x trait)
#                                            stamped on each panel.
#   fig_within_cluster_lambda_summary         lambda_GC summary bar chart -
#                                            shows the C1 LC inflation as
#                                            a lambda_GC spike rather than a
#                                            sig-count bar.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "within_cluster_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gw <- fread(file.path(OUT, "within_cluster_gwas_all.tsv"))
gw <- gw[grepl("^(Aradu|Araip)", chr) & is.finite(neglog10p)]
gw[, cluster_lbl := paste0("C", cluster)]
gw[, cycle := factor(cycle, levels = c("SC","LC"))]

# Cumulative position offsets (matches gwas_2026/07 Manhattan layout)
chr_levels <- c(paste0("Aradu.A0", c(1:9,"10")),
                paste0("Araip.B0", c(1:9,"10")))
gw[, chr := factor(chr, levels = chr_levels)]
chr_max <- gw[, .(max_pos = max(pos, na.rm = TRUE)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
gw <- merge(gw, chr_max[, .(chr, offset)], by = "chr")
gw[, cumpos := pos + offset]
chr_centers <- gw[, .(center = mean(cumpos, na.rm = TRUE)), by = chr][order(chr)]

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
relabel <- function(x) ifelse(x %in% names(nice), nice[x], x)
gw[, trait_nice := relabel(trait)]

# lambda_GC per panel (median observed chi2 / median expected under H0)
calc_lambda_gc <- function(p) {
  p <- p[is.finite(p) & p > 0 & p <= 1]
  if (length(p) < 100) return(NA_real_)
  chi2 <- qchisq(1 - p, df = 1)
  median(chi2, na.rm = TRUE) / qchisq(0.5, df = 1)
}
gw[, p := 10 ^ (-neglog10p)]
lambda_tbl <- gw[, .(lambda_GC = calc_lambda_gc(p),
                     max_nlogp = max(neglog10p, na.rm = TRUE),
                     n_markers = .N,
                     n_acc     = n[1]),
                 keyby = .(cluster_lbl, cycle, trait, trait_nice)]
fwrite(lambda_tbl, file.path(OUT, "within_cluster_lambda_gc.tsv"), sep = "\t")
cat(sprintf("Computed lambda_GC for %d (cluster x cycle x trait) panels\n",
            nrow(lambda_tbl)))

# ----- Fig 1: Manhattan grid for the top 9 panels by max -log10p
top9 <- lambda_tbl[order(-max_nlogp)][1:9]
top9_keys <- top9[, paste(cluster_lbl, cycle, trait, sep = "|")]
top9_gw <- gw[paste(cluster_lbl, cycle, trait, sep = "|") %in% top9_keys]
top9_gw <- merge(top9_gw,
                 lambda_tbl[, .(cluster_lbl, cycle, trait, lambda_GC,
                                n_acc)],
                 by = c("cluster_lbl","cycle","trait"))
top9_gw[, panel_lab := sprintf("%s | %s | %s\nn = %d  lambda_GC = %.2f",
                               cluster_lbl, cycle, trait_nice, n_acc,
                               lambda_GC)]
panel_order <- top9_gw[, .(max_p = max(neglog10p, na.rm = TRUE)),
                       by = panel_lab][order(-max_p), panel_lab]
top9_gw[, panel_lab := factor(panel_lab, levels = panel_order)]
top9_gw[, alt_band := as.integer(chr) %% 2]

bonf <- -log10(0.05 / max(lambda_tbl$n_markers, na.rm = TRUE))

# Significant SNP labels per panel:
# - Bonferroni-passing markers (priority)
# - Up to 4 labels per panel; if more than 4 pass Bonferroni, take the top 4 by
#   -log10p but keep one representative per chromosome to avoid stacking on
#   one LD peak.
top_sig <- top9_gw[neglog10p >= bonf,
                   .SD[order(-neglog10p)], by = panel_lab]
top_sig <- top_sig[, head(.SD, 1), by = .(panel_lab, chr)]
top_sig <- top_sig[, .SD[order(-neglog10p)][1:min(3, .N)], by = panel_lab]
top_sig[, chr_short := sub("Aradu\\.|Araip\\.", "", chr)]
top_sig[, lab := sprintf("%s\n%s : %s Mb  (-log10p = %.1f)",
                          marker, chr_short,
                          formatC(pos / 1e6, format = "f", digits = 1),
                          neglog10p)]

p_manh <- ggplot(top9_gw,
                 aes(cumpos, neglog10p, colour = factor(alt_band))) +
  geom_point(size = 0.45, alpha = 0.7) +
  geom_hline(yintercept = bonf, linetype = "dashed",
             colour = "red", linewidth = 0.4) +
  geom_hline(yintercept = 4, linetype = "dotted",
             colour = "grey55", linewidth = 0.4) +
  geom_point(data = top_sig,
             aes(cumpos, neglog10p),
             inherit.aes = FALSE,
             colour = "#d62728", size = 3.6, shape = 18) +
  ggrepel::geom_label_repel(data = top_sig,
                  aes(cumpos, neglog10p, label = lab),
                  inherit.aes = FALSE,
                  size = 3.8, colour = "grey10",
                  fontface = "bold",
                  fill = scales::alpha("white", 0.94),
                  label.size = 0.3, label.r = unit(0.12, "lines"),
                  segment.size = 0.5,
                  segment.colour = "#d62728",
                  max.overlaps = 60, force = 14,
                  box.padding = 0.9,
                  nudge_y = 1.2,
                  min.segment.length = 0.05,
                  seed = 20260608) +
  facet_wrap(~ panel_lab, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#7f7f7f"),
                      guide = "none") +
  scale_x_continuous(breaks = chr_centers$center,
                     labels = sub("Aradu\\.|Araip\\.", "",
                                  chr_centers$chr),
                     expand = c(0.005, 0.005)) +
  labs(x = NULL, y = expression(-log[10](p)),
       title = "Within-cluster GWAS - Manhattan grid (top 9 panels by max -log10p)",
       subtitle = "Dashed red = Bonferroni; dotted grey = suggestive (-log10p >= 4). lambda_GC stamped on each strip.\nTop panels are dominated by C1 LC (n = 76-81). The shared peak markers across uncorrelated traits flag residual structure confounding (Yang et al. 2014), not 18 independent biological hits.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
        strip.text  = element_text(face = "bold", size = 9.5,
                                   lineheight = 1.1),
        panel.spacing = unit(0.8, "lines"))
save_fig_pair(p_manh, FIG, "fig_within_cluster_manhattan_top9", w = 19, h = 14)

# ----- Fig 2: QQ-plot grid
build_qq <- function(d) {
  p <- d$p[is.finite(d$p) & d$p > 0 & d$p <= 1]
  m <- length(p)
  if (m < 100) return(NULL)
  exp_p <- ppoints(m)
  data.table(expected = -log10(sort(exp_p)),
             observed = -log10(sort(p)))
}
qq_dt <- top9_gw[, build_qq(.SD), by = panel_lab]
qq_dt <- merge(qq_dt,
               unique(top9_gw[, .(panel_lab, lambda_GC)]),
               by = "panel_lab")
qq_dt[, panel_lab := factor(panel_lab, levels = panel_order)]

p_qq <- ggplot(qq_dt, aes(expected, observed)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45",
              linetype = "dashed", linewidth = 0.4) +
  geom_point(colour = "#1f77b4", size = 0.7, alpha = 0.75) +
  geom_text(data = unique(qq_dt[, .(panel_lab, lambda_GC)]),
            aes(x = -Inf, y = Inf,
                label = sprintf(" lambda_GC = %.2f", lambda_GC)),
            inherit.aes = FALSE,
            hjust = 0, vjust = 1.4, size = 3.6,
            colour = "grey20", fontface = "bold") +
  facet_wrap(~ panel_lab, ncol = 3, scales = "free") +
  labs(x = expression("Expected " * -log[10](p)),
       y = expression("Observed " * -log[10](p)),
       title = "Within-cluster GWAS - QQ plots (top 9 panels by max -log10p)",
       subtitle = "Diagonal = expected uniform null. lambda_GC < 1 reflects rrBLUP's K-corrected LRT shrinkage; the upper-tail spike is what matters.\nA cluster of top hits well above the diagonal at expected -log10p ~ 4 = the structure-confounded peak markers; the bulk null sits below the line.") +
  theme_q1() +
  theme(strip.text  = element_text(face = "bold", size = 9.5,
                                   lineheight = 1.1),
        panel.spacing = unit(0.8, "lines"))
save_fig_pair(p_qq, FIG, "fig_within_cluster_qq_grid", w = 14, h = 11)

# ----- Fig 3: lambda_GC summary bar per (cluster x cycle), all traits
lambda_long <- lambda_tbl[, .(median_lambda = median(lambda_GC, na.rm = TRUE),
                              q25 = quantile(lambda_GC, 0.25, na.rm = TRUE),
                              q75 = quantile(lambda_GC, 0.75, na.rm = TRUE),
                              n_traits = .N,
                              n_acc    = n_acc[1]),
                          by = .(cluster_lbl, cycle)]
p_lam <- ggplot(lambda_tbl,
                aes(cycle, lambda_GC, colour = cluster_lbl)) +
  geom_hline(yintercept = 1.0, linetype = "dashed",
             colour = "grey30", linewidth = 0.5) +
  geom_jitter(width = 0.18, size = 2.0, alpha = 0.85) +
  geom_text(data = lambda_long,
            aes(cycle, q75 + 0.12,
                label = sprintf("median = %.2f\nn = %d  (%d acc)",
                                median_lambda, n_traits, n_acc)),
            inherit.aes = FALSE, size = 3.0, colour = "grey20") +
  facet_wrap(~ cluster_lbl, ncol = 2) +
  scale_colour_manual(values = pal_cluster, guide = "none") +
  labs(x = "Cycle", y = expression(lambda[GC]),
       title = "Genomic inflation lambda_GC per within-cluster panel",
       subtitle = "Each point = one trait's GWAS. Dashed line at 1.0 = no inflation; 0.95 - 1.05 is the well-controlled band.\nrrBLUP's K-corrected LRT shrinks the bulk null below the chi^2 expectation; only C1 LC sits high enough to merit the upper-tail spike seen in the QQ grid.") +
  theme_q1()
save_fig_pair(p_lam, FIG, "fig_within_cluster_lambda_summary", w = 11, h = 6)

cat(sprintf("Wrote 3 paired GWAS-QC figures in %s\n", FIG))
