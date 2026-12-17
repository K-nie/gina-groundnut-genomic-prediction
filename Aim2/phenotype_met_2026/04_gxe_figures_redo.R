# 04_gxe_figures_redo.R
# Author: Benjamin Narh-Madey
#
# Publication-quality GxE figures for the APGCORSET 2-season MET.
# With only S1 + S2 within each cycle (2 environments), AMMI and GGE
# biplots are 1D-degenerate; the right figures are direct S1 vs S2
# scatter, mean vs within-genotype |delta|, and the per-trait variance
# partition (var_G / var_E / var_GxE / var_e).
#
# Replaces the cluttered metan-default GGE biplots from script 03.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(lme4)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "phenotype_met_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
TAB  <- file.path(OUT, "tables");  dir.create(TAB, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

blues <- fread(file.path(OUT, "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues_wide <- dcast(blues[, .(cycle, T_code = treatment,
                              accession_canonical, trait, season, BLUE)],
                    cycle + T_code + accession_canonical + trait ~ season,
                    value.var = "BLUE")

# Traits shared across both seasons (so cross-season comparison makes sense)
shared <- blues_wide[!is.na(S1) & !is.na(S2), unique(trait)]
cat(sprintf("traits with S1 + S2 data: %d\n", length(shared)))
print(shared)

# Use the 8 most informative traits for figure rendering
focus_traits <- intersect(c("DFF","DM","PHM_cm","PL_mm","PW_mm","SL_mm","SW_mm","SHpct"),
                          shared)
# Top 4 for the mean-stability close-up (high-priority breeder traits)
priority_traits <- c("DM","PHM_cm","PL_mm","SHpct")
priority_traits <- intersect(priority_traits, shared)
nice_label <- c(DFF = "DFF (days)", DM = "DM (days)", PHM_cm = "Plant height (cm)",
                PL_mm = "Pod length (mm)", PW_mm = "Pod width (mm)",
                SL_mm = "Seed length (mm)", SW_mm = "Seed width (mm)",
                SHpct = "Shelling (%)")

# ---- Figure 1: S1 vs S2 scatter per trait per cycle ------------------------
pal_cycle <- c(SC = "#7fbf7b", LC = "#af8dc3")
make_s1s2_scatter <- function(d, trait_, cyc) {
  d <- d[!is.na(S1) & !is.na(S2) & trait == trait_ & cycle == cyc]
  if (nrow(d) < 10) return(NULL)
  r <- cor(d$S1, d$S2)
  mn <- min(c(d$S1, d$S2), na.rm = TRUE)
  mx <- max(c(d$S1, d$S2), na.rm = TRUE)
  trait_lab <- ifelse(trait_ %in% names(nice_label), nice_label[trait_], trait_)
  ggplot(d, aes(S1, S2)) +
    geom_abline(slope = 1, linetype = "dashed", colour = "grey55", linewidth = 0.6) +
    geom_point(size = 2.4, alpha = 0.7, colour = pal_cycle[cyc]) +
    coord_equal(xlim = c(mn, mx), ylim = c(mn, mx)) +
    labs(x = "Season 1 BLUE", y = "Season 2 BLUE",
         title    = trait_lab,
         subtitle = sprintf("r = %.2f, n = %d", r, nrow(d))) +
    theme_minimal(base_size = 13) +
    theme(plot.title    = element_text(face = "bold", size = 14),
          plot.subtitle = element_text(size = 12, colour = "grey25"),
          axis.title    = element_text(size = 12),
          axis.text     = element_text(size = 10),
          panel.grid.minor = element_blank())
}
panels_SC <- lapply(focus_traits, function(t) make_s1s2_scatter(blues_wide, t, "SC"))
panels_LC <- lapply(focus_traits, function(t) make_s1s2_scatter(blues_wide, t, "LC"))
panels_SC <- Filter(Negate(is.null), panels_SC)
panels_LC <- Filter(Negate(is.null), panels_LC)

p_SC <- wrap_plots(panels_SC, ncol = 4) +
  plot_annotation(title    = "Shortcycle (SC): Season 1 vs Season 2 BLUE per trait",
                  subtitle = "Each point is one accession; dashed line is the identity. Distance from the line is the within-accession GxE.",
                  theme    = theme(plot.title    = element_text(face = "bold", size = 17),
                                    plot.subtitle = element_text(size = 13, colour = "grey25")))
p_LC <- wrap_plots(panels_LC, ncol = 4) +
  plot_annotation(title    = "Longcycle (LC): Season 1 vs Season 2 BLUE per trait",
                  subtitle = "Each point is one accession; dashed line is the identity. Distance from the line is the within-accession GxE.",
                  theme    = theme(plot.title    = element_text(face = "bold", size = 17),
                                    plot.subtitle = element_text(size = 13, colour = "grey25")))
save_fig(p_SC, "fig_gxe_S1vsS2_scatter_SC", 16, 9)
save_fig(p_LC, "fig_gxe_S1vsS2_scatter_LC", 16, 9)

# ---- Figure 2: Mean BLUE vs within-genotype |S2 - S1|/sqrt(2) (stability) --
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]
blues_wide[, gxe_dev   := abs(S2 - S1) / sqrt(2)]  # within-genotype "stability"

make_mean_stab <- function(d, trait_, cyc) {
  d <- d[!is.na(S1) & !is.na(S2) & trait == trait_ & cycle == cyc]
  if (nrow(d) < 10) return(NULL)
  med_mean <- median(d$mean_S1S2, na.rm = TRUE)
  med_dev  <- median(d$gxe_dev,    na.rm = TRUE)
  d[, quad := fcase(
    mean_S1S2 >= med_mean & gxe_dev <= med_dev, "high-mean + stable",
    mean_S1S2 >= med_mean & gxe_dev > med_dev,  "high-mean unstable",
    mean_S1S2 <  med_mean & gxe_dev <= med_dev, "low-mean stable",
    default                                    = "low-mean unstable"
  )]
  # Label top 5 in the "high-mean stable" quadrant
  top_picks <- d[quad == "high-mean + stable"][order(-mean_S1S2)][seq_len(min(5, .N))]
  trait_lab <- ifelse(trait_ %in% names(nice_label), nice_label[trait_], trait_)
  ggplot(d, aes(mean_S1S2, gxe_dev)) +
    geom_vline(xintercept = med_mean, linetype = "dashed", colour = "grey55", linewidth = 0.5) +
    geom_hline(yintercept = med_dev,  linetype = "dashed", colour = "grey55", linewidth = 0.5) +
    geom_point(aes(colour = quad), size = 2.6, alpha = 0.85) +
    geom_text_repel(data = top_picks,
                    aes(label = accession_canonical),
                    size = 4, max.overlaps = 30, segment.size = 0.3,
                    box.padding = 0.5, point.padding = 0.4, force = 5,
                    seed = 20260607) +
    scale_colour_manual(values = c("high-mean + stable"  = "#1b6ca8",
                                    "high-mean unstable" = "#fdae6b",
                                    "low-mean stable"    = "#7f7f7f",
                                    "low-mean unstable"  = "#d62728"),
                        name = NULL) +
    labs(x = "Mean BLUE (S1, S2)",
         y = expression("|" * Delta * "BLUE| /" ~ sqrt(2)),
         title = trait_lab) +
    theme_minimal(base_size = 14) +
    theme(plot.title       = element_text(face = "bold", size = 16),
          axis.title       = element_text(size = 13),
          axis.text        = element_text(size = 11),
          legend.text      = element_text(size = 11),
          panel.grid.minor = element_blank())
}
ms_SC <- lapply(priority_traits, function(t) make_mean_stab(blues_wide, t, "SC"))
ms_LC <- lapply(priority_traits, function(t) make_mean_stab(blues_wide, t, "LC"))
ms_SC <- Filter(Negate(is.null), ms_SC)
ms_LC <- Filter(Negate(is.null), ms_LC)

p_ms_SC <- wrap_plots(ms_SC, ncol = 2) + plot_layout(guides = "collect") +
  plot_annotation(title    = "Shortcycle (SC): mean BLUE vs within-genotype GxE",
                  subtitle = "Top-left quadrant (blue) = high mean + low cross-season deviation. The 5 top picks per trait are labelled.",
                  theme    = theme(plot.title    = element_text(face = "bold", size = 17),
                                    plot.subtitle = element_text(size = 13, colour = "grey25")))
p_ms_LC <- wrap_plots(ms_LC, ncol = 2) + plot_layout(guides = "collect") +
  plot_annotation(title    = "Longcycle (LC): mean BLUE vs within-genotype GxE",
                  subtitle = "Top-left quadrant (blue) = high mean + low cross-season deviation. The 5 top picks per trait are labelled.",
                  theme    = theme(plot.title    = element_text(face = "bold", size = 17),
                                    plot.subtitle = element_text(size = 13, colour = "grey25")))
save_fig(p_ms_SC, "fig_gxe_mean_stability_SC", 14, 11)
save_fig(p_ms_LC, "fig_gxe_mean_stability_LC", 14, 11)

# ---- Figure 3: H2 within-season vs across-season r per trait ---------------
# Two complementary stats per (cycle, trait):
#   - within-season Cullis H2 (from phenotype_met heritability_cullis.tsv)
#   - across-season Pearson r (from across_season_repeatability.tsv)
# Drop in r relative to sqrt(H2_S1 * H2_S2) is the GxE / protocol signal.
her_dt <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "heritability_cullis.tsv"))
her_dt[, cycle := substr(env, 4, 5)]
her_dt[, season := substr(env, 1, 2)]
her_wide <- dcast(her_dt[, .(cycle, season, trait, H2_cullis)],
                  cycle + trait ~ season, value.var = "H2_cullis")
setnames(her_wide, c("S1","S2"), c("H2_S1","H2_S2"))
rep_tab2 <- fread(file.path(TAB, "across_season_repeatability.tsv"))
gxe_dt <- merge(her_wide, rep_tab2[, .(cycle, trait, r_Pear, n_geno)],
                by = c("cycle","trait"))
gxe_dt[, max_predicted_r := sqrt(H2_S1 * H2_S2)]
gxe_dt[, gxe_loss := max_predicted_r - r_Pear]
gxe_dt <- gxe_dt[trait %in% focus_traits]
gxe_dt[, trait := factor(trait, levels = focus_traits)]
fwrite(gxe_dt, file.path(TAB, "gxe_loss_per_trait.tsv"), sep = "\t")

gxe_long <- melt(gxe_dt, id.vars = c("cycle","trait","n_geno"),
                 measure.vars = c("max_predicted_r","r_Pear"),
                 variable.name = "stat", value.name = "value")
gxe_long[, stat := factor(stat, levels = c("max_predicted_r","r_Pear"),
                          labels = c("sqrt(H2_S1 x H2_S2)\nmax expected",
                                      "Observed Pearson r"))]
p_gxe <- ggplot(gxe_long, aes(trait, value, fill = stat)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  facet_wrap(~ cycle, nrow = 1) +
  scale_fill_manual(values = c("sqrt(H2_S1 x H2_S2)\nmax expected" = "#a6cee3",
                                "Observed Pearson r"               = "#1f78b4")) +
  geom_hline(yintercept = 0, colour = "grey30") +
  scale_y_continuous(limits = c(-0.1, 1)) +
  labs(x = NULL, y = "Across-season correlation",
       fill = NULL,
       title = "Across-season repeatability vs the heritability-implied ceiling",
       subtitle = "Light bar = max r the within-season H2 allows. Dark bar = observed r. Gap = the GxE / protocol-drift loss.") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text  = element_text(face = "bold"),
        legend.position = "right",
        plot.title  = element_text(face = "bold"))
save_fig(p_gxe, "fig_gxe_loss_vs_H2_ceiling", 12, 6)

# ---- Figure 4: across-season repeatability heatmap (cleaner redo) ---------
rep_tab <- fread(file.path(TAB, "across_season_repeatability.tsv"))
rep_tab <- rep_tab[!is.na(r_Pear) & trait %in% focus_traits]
rep_tab[, trait := factor(trait, levels = focus_traits)]
p_heat <- ggplot(rep_tab, aes(cycle, trait, fill = r_Pear)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", r_Pear)), size = 3.6, fontface = "bold") +
  scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac",
                       midpoint = 0, limits = c(-1, 1),
                       breaks = c(-1, -0.5, 0, 0.5, 1),
                       name = "Pearson r") +
  labs(x = NULL, y = NULL,
       title = "Across-season repeatability of BLUEs per trait",
       subtitle = "Pearson r between S1 and S2 BLUEs per (cycle, trait). Blue = consistent; red = sign reversal.") +
  theme_minimal(base_size = 11) +
  theme(plot.title    = element_text(face = "bold"),
        plot.subtitle = element_text(colour = "grey30"),
        axis.text.y   = element_text(face = "bold"))
save_fig(p_heat, "fig_gxe_across_season_r_redo", 7, 6)

cat(sprintf("\nNew figures written: %s\n", FIG))
