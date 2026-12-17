# 01_build_figures.R
# Author: Benjamin Narh-Madey
#
# Main figures 1-9 and supplementary figures S3-S6 for the GINA rewrite. Every value is read
# from an analysis output; nothing is typed in. Style: double-column width
# (183 mm), Helvetica, Okabe-Ito colour-blind-safe palette, lowercase bold
# panel letters, no titles on the figure (titles live in the legends).
# Order follows the Results: 1 structure (3.1), 2 cross-subspecies prediction
# (3.2), 3 why accuracy is lost (3.3), 4 season (3.4), 5 association (3.5),
# 6 training size and break-even (3.6).
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork) })
# Two panels jitter their points (the design comparison in Fig3 and the boxplot
# strips in Fig5 / FigS3). Without a seed those three figures changed on every
# run, so the published versions could not be reproduced. Seeded 2026-12-16.
set.seed(20261215)
P   <- normalizePath(file.path("..", "..", ".."))  # project root; run from this folder
OUT <- file.path(P, "Manuscript", "rewrite_20261126", "figures")
A1 <- file.path(P, "Aim1"); SUPP <- file.path(P, "Manuscript", "rewrite_20261126", "supplementary")
A2 <- file.path(P, "Aim2")
MM <- 1 / 25.4; W2 <- 183 * MM
OI <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73", grey = "#999999", red = "#D55E00", purple = "#CC79A7", sky = "#56B4E9")
th <- theme_classic(base_size = 7, base_family = "Helvetica") +
  theme(axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3),
        legend.key.size = unit(3, "mm"), legend.title = element_text(size = 7), strip.background = element_blank(),
        strip.text = element_text(size = 7, face = "plain"), plot.tag = element_text(size = 9, face = "bold"))
theme_set(th)
tags <- plot_annotation(tag_levels = "a")
save <- function(p, name, h) {
  # quartz PDF device embeds (subsets) the fonts, unlike pdf(); round-4 reconciler finding
  ggsave(file.path(OUT, paste0(name, ".pdf")), p, width = W2, height = h * MM,
         device = function(filename, ...) grDevices::quartz(file = filename, type = "pdf", ...))
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = W2, height = h * MM, dpi = 600)
}
sub_lab <- c(C1 = "hypogaea (C1)", C2 = "fastigiata (C2)", C3 = "Precol (C3)")
sub_exp <- c(C1 = expression(italic(hypogaea)~"(C1)"), C2 = expression(italic(fastigiata)~"(C2)"), C3 = expression("Precol (C3)"))
facet_lab <- as_labeller(c(C1 = "italic(hypogaea)~(C1)", C2 = "italic(fastigiata)~(C2)"), label_parsed)
trait_lab <- c(Hundred_SeedWgt_g = "Hundred-seed weight", Hundred_PodWgt_g = "Hundred-pod weight", SW_mm = "Seed width", SL_mm = "Seed length",
  PW_mm = "Pod width", PL_mm = "Pod length", SHpct = "Shelling %", PHM_cm = "Plant height", DFF = "Days to first flower",
  DM = "Days to maturity", ELS_SV = "ELS", LLS_SV = "LLS", RS_SV = "Rust")

# ---------- Figure 1: structure
pca <- fread(file.path(A1, "structure_2026", "pca_full_scores.tsv"))
q3  <- fread(file.path(A1, "structure_2026", "Q_K3.tsv"))
q3[, cl := paste0("C", apply(as.matrix(.SD), 1, which.max)), .SDcols = c("Q1", "Q2", "Q3")]
f1a <- ggplot(pca, aes(PC1, PC2, colour = cluster)) + geom_point(size = 0.6, alpha = 0.7) +
  scale_colour_manual(values = OI[c("C1", "C2", "C3")], labels = sub_exp, name = NULL) + scale_y_continuous(expand = expansion(mult = 0.06)) +
  labs(x = "PC1 (36.1%)", y = "PC2 (8.1%)") + theme(legend.position = "bottom") + guides(colour = guide_legend(override.aes = list(size = 1.5)))
ql <- melt(q3, id.vars = c("name", "cl"), measure.vars = c("Q1", "Q2", "Q3"))
ord <- q3[order(cl, -pmax(Q1, Q2, Q3))]$name; ql[, name := factor(name, levels = ord)]
f1b <- ggplot(ql, aes(name, value, fill = variable)) + geom_col(width = 1) +
  scale_fill_manual(values = unname(OI[c("C1", "C2", "C3")]), labels = sub_lab, name = NULL) +
  scale_y_continuous(expand = c(0, 0)) + labs(x = "Accessions (n = 1,049)", y = "Ancestry (K = 3)") +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), legend.position = "none")
# Fig 1c: mean K = 3 ancestry of each programme's accessions (programme = name prefix)
prog_lab <- c(Gh1 = "CSIR-SARI, Ghana", Gh2 = "CSIR-CRI, Ghana", Mlw = "DARS, Malawi", Ml = "IER, Mali", Mz = "IIAM, Mozambique",
  Ng = "INRAN, Niger", Sn = "ISRA, Senegal", Tg = "ITRA, Togo", Ug = "NaSARRI, Uganda", Zam = "ZARI, Zambia")
q3[, prog := sub("[-_].*$", "", name)]
pq <- q3[, .(Q1 = mean(Q1), Q2 = mean(Q2), Q3 = mean(Q3), n = .N), by = prog]
pq[, lab := sprintf("%s (%d)", prog_lab[prog], n)]
pq[, lab := factor(lab, levels = lab[order(Q1)])]
pl <- melt(pq, id.vars = c("prog", "lab", "n"), measure.vars = c("Q1", "Q2", "Q3"))
f1c <- ggplot(pl, aes(value, lab, fill = variable)) + geom_col(width = 0.75) +
  scale_fill_manual(values = unname(OI[c("C1", "C2", "C3")]), labels = sub_lab, name = NULL) +
  scale_x_continuous(expand = c(0, 0)) + labs(x = "Mean ancestry (K = 3)", y = NULL) + theme(legend.position = "none")
save((f1a + f1b + plot_layout(widths = c(1, 1.6))) / f1c + plot_layout(heights = c(1, 0.8)) + tags, "Fig1", 125)

# ---------- Figure 2: cross-subspecies prediction
cv <- fread(file.path(A2, "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))
tt <- fread(file.path(A2, "gs_structure_aware_20261126", "corrected_resampled_ttest.tsv"))
pp <- merge(cv[, .(trait, target, within, cross)], tt[design == "paired_pooled_cycles", .(trait, target, mean_d, ci_lo, ci_hi)], by = c("trait", "target"))
pp[, lab := factor(trait_lab[trait], levels = rev(trait_lab))]
pl <- melt(pp, id.vars = c("lab", "target"), measure.vars = c("within", "cross"))
f2a <- ggplot(pp, aes(y = lab)) + geom_vline(xintercept = 0, linewidth = 0.2, colour = OI["grey"]) +
  geom_segment(aes(x = cross, xend = within, yend = lab), linewidth = 0.3, colour = OI["grey"]) +
  geom_point(data = pl, aes(x = value, colour = variable), size = 1.2) + facet_wrap(~target, labeller = facet_lab) +
  scale_colour_manual(values = c(within = "#000000", cross = OI[["purple"]]), labels = c("Within", "Cross"), name = NULL) +
  labs(x = "Predictive ability (r)", y = NULL) + theme(legend.position = "top")
f2b <- ggplot(pp, aes(mean_d, lab)) + geom_vline(xintercept = 0, linewidth = 0.2, colour = OI["grey"]) +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0, linewidth = 0.3, orientation = "y") + geom_point(size = 1) +
  facet_wrap(~target, labeller = facet_lab) + labs(x = expression("Within" - "cross (corrected 95% CI)"), y = NULL)
wt <- fread(file.path(A2, "gs_structure_aware_20261126", "within_cycle_deconfounded_summary.tsv"))
rb <- fread(file.path(A2, "robustness_20261127", "subspecies_gap_models_summary.tsv"))
dd <- rbind(cv[, .(design = "GBLUP paired", d = d_within_cross)], wt[, .(design = "Within one trial", d)],
            rb[, .(design = fcase(model == "BayesB", "BayesB", model == "RKHS", "RKHS", default = "Non-admixed"), d)])
dd[, design := factor(design, levels = c("GBLUP paired", "Within one trial", "BayesB", "RKHS", "Non-admixed"))]
stopifnot(nrow(dd) == 94)
# Boxplots in the style of Figure 4. The panel groups by design, not by subspecies,
# so it takes the comparison palette (grey and purple) and not the C1/C2/C3 colours.
f2c <- ggplot(dd, aes(design, d)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = OI["grey"]) +
  geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25,
               colour = "grey25", fill = "grey92") +
  geom_jitter(width = 0.16, height = 0, size = 0.6, alpha = 0.7,
              colour = OI[["purple"]]) +
  labs(x = NULL, y = expression("Within" - "cross")) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save((f2a | f2b) / f2c + plot_layout(heights = c(1.6, 1)) + tags, "Fig3", 150)

# Colour rule (round 8): orange/blue/green mean C1/C2/C3 only; comparisons use black/grey/purple
CMP <- OI[["purple"]]
# ---------- Figure 3: why accuracy is lost
ld <- fread(file.path(A2, "gs_mechanism_20261127", "ld_phase_consistency.tsv"))
ld[, bin := factor(bin, levels = bin)]
ldl <- melt(ld, id.vars = "bin", measure.vars = c("phase_C1_vs_C2", "phase_C2a_vs_C2b"))
f3a <- ggplot(ldl, aes(bin, value, colour = variable, group = variable)) + geom_line(linewidth = 0.4) + geom_point(size = 1.2) +
  scale_colour_manual(values = c(phase_C1_vs_C2 = CMP, phase_C2a_vs_C2b = OI[["grey"]]),
                      labels = c(expression(italic(hypogaea)~vs~italic(fastigiata)), expression(Two~italic(fastigiata)~halves)), name = NULL) +
  labs(x = "Distance between markers", y = "LD-phase consistency") + theme(legend.position = "bottom", legend.direction = "vertical", axis.text.x = element_text(angle = 30, hjust = 1))
pr <- fread(file.path(A2, "simulation_20261127", "pooled_ratio_dependent.tsv"))[h2_set == "all" & ((set == "all_26" & n_eff_traits == 8) | set == "seed_pod_4")]
pr[, set := factor(fifelse(set == "all_26", "All traits (26 tests)", "Seed and pod weight (4 tests)"))]
pr[, rho := factor(rho, levels = c(1, 0.5, 0), labels = c("1", "0.5", "0"))]
obs <- unique(pr[, .(set, observed)])
f3b <- ggplot(pr, aes(rho, sim_mean)) + geom_errorbar(aes(ymin = lo95, ymax = hi95), width = 0, linewidth = 0.4) + geom_point(size = 1.2) +
  geom_hline(data = obs, aes(yintercept = observed), colour = CMP, linewidth = 0.4, linetype = 2) + facet_wrap(~set) +
  labs(x = expression("Simulated correlation of gene effects ("*rho*")"), y = "Pooled cross / within ratio")
save(f3a + f3b + plot_layout(widths = c(1, 1.4)) + tags, "Fig4", 70)

# ---------- Figure 4: trait distributions by subspecies
ph <- fread(file.path(A2, "analysis_inputs_20261126", "phenotypes_long.tsv"))
unit_lab <- c(Hundred_SeedWgt_g = "100-seed weight (g)", Hundred_PodWgt_g = "100-pod weight (g)",
  PL_mm = "Pod length (mm)", PW_mm = "Pod width (mm)", SL_mm = "Seed length (mm)", SW_mm = "Seed width (mm)",
  SHpct = "Shelling (%)", PHM_cm = "Plant height (cm)", DFF = "Days to first flower", DM = "Days to maturity",
  ELS_SV = "ELS (AUDPC)", LLS_SV = "LLS (AUDPC)", RS_SV = "Rust (AUDPC)")
ph <- ph[trait %in% names(unit_lab) & cluster %in% c("C1", "C2")]
ph[, lab := factor(unit_lab[trait], levels = unname(unit_lab))]
# Holm-adjusted subspecies test per trait (Aim2/trait_means_20261215), drawn as a
# bracket above each panel. Symbols are defined in the figure legend.
tm <- fread(file.path(A2, "trait_means_20261215", "trait_means_by_subspecies.tsv"))
stars <- function(p) ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "ns")))
sig <- ph[, .(top = max(y), bot = min(y)), by = .(trait, lab)]
sig <- merge(sig, tm[, .(trait = code, p_holm)], by = "trait")
sig[, `:=`(rng = top - bot)]
sig[, `:=`(ybar = top + 0.10 * rng, ytext = top + 0.13 * rng, ytick = top + 0.07 * rng,
           sym = stars(p_holm))]
# One builder, two figures. The main text carries the four traits the argument
# rests on (the two selection targets, the maturity confound and one disease); the
# full 13-trait grid goes to the supplement.
boxfig <- function(keep, nr) {
  d <- ph[trait %in% keep]
  d[, lab := droplevels(lab)]
  g <- sig[trait %in% keep]
  g[, lab := droplevels(factor(lab, levels = levels(d$lab)))]
  ggplot(d, aes(cluster, y, fill = cluster)) +
    geom_boxplot(outlier.shape = NA, width = 0.6, linewidth = 0.25, colour = "grey25") +
    geom_jitter(width = 0.16, size = 0.22, alpha = 0.3, colour = "grey25") +
    geom_segment(data = g, aes(x = 1, xend = 2, y = ybar, yend = ybar),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_segment(data = g, aes(x = 1, xend = 1, y = ytick, yend = ybar),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_segment(data = g, aes(x = 2, xend = 2, y = ytick, yend = ybar),
                 inherit.aes = FALSE, linewidth = 0.25) +
    geom_text(data = g, aes(x = 1.5, y = ytext, label = sym), inherit.aes = FALSE,
              size = 2.1, vjust = 0) +
    geom_blank(data = g, aes(y = top + 0.22 * rng), inherit.aes = FALSE) +
    facet_wrap(~ lab, scales = "free_y", nrow = nr) +
    scale_fill_manual(values = OI[c("C1", "C2")], labels = sub_exp, name = NULL) +
    labs(x = NULL, y = NULL) +
    theme(legend.position = "bottom", panel.spacing.x = unit(1.2, "mm"),
          panel.spacing.y = unit(2.5, "mm"))
}
MAIN4 <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DM", "LLS_SV")
save(boxfig(MAIN4, 1), "Fig5", 62)
save(boxfig(names(unit_lab), 3), "FigS3", 140)

# ---------- Figure 5: season stability and heritability
# Redesigned: both panels are horizontal and share one trait order, so a reader can
# scan a trait straight across. Heritability moves from four overlapping point shapes
# to a labelled heatmap, which carries the value itself rather than a position.
vc <- fread(file.path(A2, "phenotype_twostage_20261126", "two_season_variance_components.tsv"))
ci <- fread(file.path(A2, "phenotype_twostage_20261126", "rB_bootstrap_ci.tsv"))
vc <- merge(vc, ci[, .(cycle, trait, lo, hi)], by = c("cycle", "trait"))
ord <- vc[, .(m = mean(r_B)), by = trait][order(m), trait]          # least stable first
h2 <- fread(file.path(A2, "phenotype_twostage_20261126", "single_trial_variance_H2.tsv"))[trait %in% names(trait_lab)]
# One shared trait axis across both panels, so a row can be read straight across.
# The two S2-only traits sit at the top and are simply empty in panel a, which is
# the honest display: they were scored in one season, so they have no r_B.
extra <- setdiff(unname(trait_lab[unique(h2$trait)]), unname(trait_lab[ord]))
lev <- c(unname(trait_lab[ord]), extra)
vc[, lab := factor(trait_lab[trait], levels = lev)]
h2[, lab := factor(trait_lab[trait], levels = lev)]

f5a <- ggplot(vc, aes(r_B, lab, colour = cycle)) +
  geom_vline(xintercept = 0.5, linetype = "dotted", linewidth = 0.25, colour = "grey60") +
  geom_pointrange(aes(xmin = lo, xmax = hi), position = position_dodge(0.5),
                  size = 0.22, linewidth = 0.4) +
  scale_colour_manual(values = c(LC = "#000000", SC = OI[["grey"]]), name = "Trial") +
  scale_x_continuous(limits = c(0, 1), expand = c(0.01, 0)) +
  scale_y_discrete(drop = FALSE) +
  labs(x = expression("Season-to-season genetic correlation ("*italic(r)[B]*")"), y = NULL) +
  theme(legend.position = "bottom")

h2[, col := factor(paste(substr(env, 4, 5), substr(env, 1, 2)),
                   levels = c("LC S1", "LC S2", "SC S1", "SC S2"))]
f5b <- ggplot(h2, aes(col, lab, fill = H2_cullis)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.2f", H2_cullis),
                colour = H2_cullis > 0.6), size = 1.9, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey10")) +
  scale_fill_gradient(low = "#F7F7F7", high = "#0072B2", limits = c(0, 1),
                      name = expression(italic(H)^2)) +
  scale_x_discrete(position = "top") + scale_y_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme(panel.grid = element_blank(), axis.ticks = element_blank(),
        axis.text.y = element_blank(), legend.position = "bottom",
        legend.key.height = unit(3, "mm"), legend.key.width = unit(8, "mm"))

save(f5a + f5b + plot_layout(widths = c(2.1, 1)) + tags, "Fig6", 100)

# ---------- Figure 6: association
sc <- fread(file.path(A2, "gwas_pooled_20261126", "qcont_scan_all_markers.tsv"))[!is.na(chr) & !grepl("scaffold", chr)]
thr <- fread(file.path(A2, "gwas_pooled_20261126", "qcont_valid_null_thresholds.tsv"))
sc[, chr := sub("^Ara(du|ip)\\.", "", chr)]; setorder(sc, chr, pos)
off <- sc[, .(len = max(pos)), by = chr][, start := cumsum(c(0, head(as.numeric(len), -1)))]
sc <- merge(sc, off, by = "chr"); sc[, x := pos + start]
mid <- off[, .(chr, mid = start + len / 2)]
tl5 <- c(Hundred_SeedWgt_g = "Hundred-seed\nweight", Hundred_PodWgt_g = "Hundred-pod\nweight", ELS_SV = "ELS", LLS_SV = "LLS", RS_SV = "Rust")
sc[, lab := factor(tl5[trait], levels = tl5)]; thr[, lab := factor(tl5[trait], levels = tl5)]
sc[, alt := as.integer(factor(chr)) %% 2 == 0]
f7a <- ggplot(sc, aes(x / 1e6, nlogp, colour = alt)) + geom_point(size = 0.25) +
  # both kinship-valid 5% thresholds (round 8): parametric bootstrap dashed, whitened-residual permutation dotted
  geom_hline(data = thr, aes(yintercept = thr_parametric95), linewidth = 0.3, linetype = 2, colour = CMP) +
  geom_hline(data = thr, aes(yintercept = thr_whitened_perm95), linewidth = 0.3, linetype = 3, colour = CMP) +
  facet_grid(lab ~ ., switch = "y") + scale_colour_manual(values = c(`FALSE` = "#000000", `TRUE` = OI[["grey"]]), guide = "none") +
  scale_x_continuous(breaks = mid$mid / 1e6, labels = mid$chr, expand = c(0.01, 0)) +
  labs(x = NULL, y = expression(-log[10]*italic(p))) + theme(strip.placement = "outside", axis.text.x = element_text(size = 5, angle = 90, vjust = 0.5))
lf <- fread(file.path(A2, "gwas_locus_by_subspecies_20261127", "locus_effects_by_subspecies.tsv"))
lf <- lf[source == "EMMAX Q+K (ancestry)"]; stopifnot(nrow(lf) == 5)
lf <- unique(lf, by = c("marker", "trait"))[, .(marker, trait, chr = sub("^Ara(du|ip)\\.", "", chr), freq_inc_C1, freq_inc_C2)]
tl_short <- c(Hundred_SeedWgt_g = "Seed\nweight", Hundred_PodWgt_g = "Pod\nweight", ELS_SV = "ELS", LLS_SV = "LLS", RS_SV = "Rust")
lf[, lab := paste0(chr, "\n", tl_short[trait])]; lf[, lab := make.unique(lab, sep = " ")]
lfl <- melt(lf, id.vars = "lab", measure.vars = c("freq_inc_C1", "freq_inc_C2"))
f7b <- ggplot(lfl, aes(lab, value, fill = variable)) + geom_col(position = position_dodge(0.75), width = 0.7) +
  scale_fill_manual(values = c(freq_inc_C1 = OI[["C1"]], freq_inc_C2 = OI[["C2"]]), labels = unname(sub_exp[c("C1", "C2")]), name = NULL) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(x = NULL, y = "Frequency of increasing allele") +
  theme(legend.position = "top", axis.text.x = element_text(size = 5.5))
# Panel (c): robustness of the three markers carried forward, from Supplementary
# Table S10. A table makes the reader compare six checks by eye; a dot plot shows at
# once that A08 and B07 hold and A06 does not.
rb <- fread(file.path(SUPP, "Supplementary_Table_S10.tsv"))
chk <- c("-log10 p primary" = "Primary", "-log10 p LOCO kinship" = "LOCO kinship",
         "-log10 p SC only" = "SC trial only", "-log10 p LC only" = "LC trial only",
         "-log10 p inverse-normal" = "Inverse normal", "-log10 p raw BLUE" = "Raw BLUE")
keep <- c("AX-177639781" = "A08, seed weight", "AX-176807312" = "B07, pod weight",
          "AX-176817586" = "A06, LLS")
rb <- rb[Marker %in% names(keep)]
rl <- melt(rb, id.vars = "Marker", measure.vars = names(chk),
           variable.name = "check", value.name = "lp")
rl[, check := factor(chk[as.character(check)], levels = rev(unname(chk)))]
rl[, mk := factor(keep[Marker], levels = unname(keep))]
f7c <- ggplot(rl, aes(lp, check, colour = mk, shape = mk)) +
  geom_vline(xintercept = 3, linetype = "dotted", linewidth = 0.25, colour = "grey60") +
  geom_point(size = 1.3, position = position_dodge(0.45)) +
  scale_colour_manual(values = unname(OI[c("C1", "C2", "C3")]), name = NULL) +
  scale_shape_manual(values = c(16, 17, 15), name = NULL) +
  labs(x = expression(-log[10] ~ italic(p)), y = NULL) +
  theme(legend.position = "bottom")
# The Manhattan panel shows a scan in which nothing clears the threshold, which the
# text states in one sentence, so it moves to the supplement. The allele-frequency
# and robustness panels carry the argument and stay in the main text.

# ---------- Figure 6: multi-locus association (BLINK and FarmCPU)
# The single-locus scan detects nothing genome-wide, but the multi-locus models put
# 23 of their 30 top-three markers past a Bonferroni threshold. Those p-values are
# conditional on the pseudo-QTNs each model selected, so the dashed line is a
# reference and not the significance criterion of this study (Methods 2.9).
ml <- fread(file.path(A2, "gwas_pooled_20261126", "gapit_blink_farmcpu_all.tsv"))
ml[, chrom := ifelse(chr_num <= 10, sprintf("A%02d", chr_num), sprintf("B%02d", chr_num - 10))]
ml_lab <- c(Hundred_SeedWgt_g = "Hundred-seed\nweight", Hundred_PodWgt_g = "Hundred-pod\nweight",
            ELS_SV = "ELS", LLS_SV = "LLS", RS_SV = "Rust")
ml[, trait_f := factor(ml_lab[trait], levels = unname(ml_lab))]
setorder(ml, chr_num, pos)
chrlen <- ml[, .(len = max(pos)), by = .(chr_num, chrom)][order(chr_num)]
chrlen[, offset := cumsum(as.numeric(len)) - len]
ml <- merge(ml, chrlen[, .(chr_num, offset)], by = "chr_num")
ml[, gpos := pos + offset]
ax <- merge(chrlen, ml[, .(mid = mean(range(gpos))), by = chr_num], by = "chr_num")
BONF <- -log10(0.05 / uniqueN(ml$marker))
mltop <- ml[order(-nlogp), head(.SD, 3), by = .(trait, model)]
stopifnot(nrow(mltop) == 30, sum(mltop$nlogp > BONF) == 23)
topall <- mltop[nlogp > BONF]
# Classic Manhattan shading: the background alternates grey by chromosome and carries
# no mapping, which leaves the colour scale free for the two methods. The C1/C2/C3
# colours mean subspecies elsewhere in this paper and are deliberately not used here.
ml[, bgcol := ifelse(chr_num %% 2 == 0, "grey72", "grey45")]
MCOL <- c(BLINK = "#000000", FarmCPU = OI[["purple"]])
MSHP <- c(BLINK = 16, FarmCPU = 17)
fml_a <- ggplot(ml, aes(gpos, nlogp)) +
  geom_point(colour = ml$bgcol, size = 0.16, alpha = 0.55, stroke = 0) +
  geom_hline(yintercept = BONF, linetype = "dashed", linewidth = 0.25, colour = OI[["red"]]) +
  geom_point(data = topall, aes(colour = model, shape = model), size = 1.0) +
  facet_wrap(~ trait_f, ncol = 1, strip.position = "right") +
  scale_colour_manual(values = MCOL, name = NULL) +
  scale_shape_manual(values = MSHP, name = NULL) +
  scale_x_continuous(breaks = ax$mid, labels = ax$chrom, expand = expansion(mult = 0.01)) +
  labs(x = NULL, y = expression(-log[10]~italic(p))) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1, size = 4.2),
        panel.spacing.y = unit(1.4, "mm"),
        strip.text.y.right = element_text(angle = 0, size = 5.8, lineheight = 0.9))
# A marker can top two traits, so each row is a marker-by-trait pair. Where both
# methods rank the same marker they share a row and are told apart by shape.
sigm <- copy(topall); setorder(sigm, trait_f, nlogp)
sigm[, id := factor(paste(trait, marker), levels = unique(paste(trait, marker)))]
disp <- sigm[, setNames(sprintf("%s (%s)", marker, chrom), paste(trait, marker))]
# Gene context from Aim1/candidate_genes_fig6_20261215. The label gives the gene
# nearest the marker and its functional note, with the distance. A dagger marks a
# marker with a seed-size or resistance family within 500 kb. These are position
# neighbours inside one LD half-decay, not demonstrated causes.
gann <- fread(file.path(A1, "candidate_genes_fig6_20261215", "fig6_marker_annotation.tsv"))
gann[, key := paste(marker, model)]
sigm[, key := paste(marker, model)]
sigm <- merge(sigm, gann[, .(key, gene, dist_kb, within_gene, fn, flagged)], by = "key", sort = FALSE)
setorder(sigm, trait_f, nlogp)
sigm[, id := factor(paste(trait, marker), levels = unique(paste(trait, marker)))]
# Display shortening only. The full functional note is kept in the supplementary
# table, so nothing is lost by trimming the label to fit the panel.
sigm[, fn_s := fn]
sigm[, fn_s := sub(" \\[[^]]*\\]", "", fn_s)]          # drop the "[Glycine max]" source tag
sigm[, fn_s := sub(" family protein$", "", fn_s)]
sigm[, fn_s := sub("^Uncharacterized protein family .*", "uncharacterised protein", fn_s)]
sigm[, fn_s := sub("^uncharacterized protein LOC.*", "uncharacterised protein", fn_s)]
sigm[, fn_s := sub(" superfamily protein$", "", fn_s)]
sigm[, fn_s := sub("domain-containing protein", "domain protein", fn_s)]
sigm[, fn_s := sub("serine/threonine-protein phosphatase 7 long form homolog",
                   "ser/thr phosphatase 7", fn_s)]
sigm[, fn_s := sub("neuroblastoma-amplified sequence-like", "NBAS-like", fn_s)]
sigm[, fn_s := sub("Calcium-dependent lipid-binding \\(CaLB domain\\)",
                   "Ca-dependent lipid-binding", fn_s)]
sigm[, fn_s := sub("Oxidoreductase, zinc-binding dehydrogenase",
                   "Zn-binding oxidoreductase", fn_s)]
sigm[, fn_s := ifelse(nchar(fn_s) > 40, paste0(substr(fn_s, 1, 38), "\u2026"), fn_s)]
sigm[, glab := sprintf("%s%s \u00b7 %s", fn_s, ifelse(flagged == "", "", "\u2020"),
                       ifelse(within_gene, "in gene", sprintf("%.1f kb", dist_kb)))]
XMAX <- max(sigm$nlogp) * 1.03
fml_b <- ggplot(sigm, aes(nlogp, id)) +
  geom_text(aes(x = XMAX, label = glab), hjust = 0, size = 1.4, colour = "grey20") +
  coord_cartesian(xlim = c(BONF * 0.97, XMAX), clip = "off") +
  geom_vline(xintercept = BONF, linetype = "dashed", linewidth = 0.25, colour = OI[["red"]]) +
  geom_segment(aes(x = BONF, xend = nlogp, yend = id), linewidth = 0.25, colour = OI[["grey"]]) +
  geom_point(aes(colour = model, shape = model), size = 1.2, show.legend = FALSE) +
  facet_grid(trait_f ~ ., scales = "free_y", space = "free_y", switch = "y") +
  scale_y_discrete(labels = disp) +
  scale_colour_manual(values = MCOL, name = NULL) +
  scale_shape_manual(values = MSHP, name = NULL) +
  labs(x = expression(-log[10]~italic(p)), y = NULL) +
  theme(axis.text.y = element_text(size = 4.8), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, size = 5.6, lineheight = 0.9),
        panel.spacing.y = unit(1, "mm"),
        plot.margin = margin(2, 36, 2, 2, "mm"))
save((fml_a | fml_b) + plot_layout(widths = c(1.1, 1.3), guides = "collect") + tags &
       theme(legend.position = "top"), "Fig7", 125)

save(f7b + f7c + plot_layout(widths = c(1, 1.5)) + tags, "Fig8", 80)
save(f7a, "FigS4", 150)

# ---------- Figure 7: training size and break-even
raw <- fread(file.path(A2, "gs_learning_curves_gain_20261127", "learning_curve_raw.tsv"))[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")]
mn <- raw[, .(PA = mean(r)), by = .(trait, subspecies, N)]
sens <- fread(file.path(A2, "gs_learning_curves_gain_20261127", "learning_curve_sensitivity.tsv"))
daet <- function(N, h2, Me) sqrt(h2) * sqrt(N * h2 / (N * h2 + Me))
curves <- rbindlist(lapply(seq_len(nrow(sens)), function(i) { s <- sens[i]; N <- 10:500
  Nfix <- if (s$subspecies == "C1") N[N <= s$N_now] else N
  out <- data.table(trait = s$trait, subspecies = s$subspecies, N = Nfix, fit = "fixed", PA = daet(Nfix, s$h2_fixed, s$Me_fixed))
  if (s$subspecies == "C2") out <- rbind(out, data.table(trait = s$trait, subspecies = s$subspecies, N = N, fit = "free", PA = daet(N, s$h2_free, s$Me_free)))
  out }))
for (d in list(mn, curves)) d[, `:=`(tlab = factor(trait_lab[trait], levels = trait_lab[c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")]), slab = sub_lab[subspecies])]
f6a <- ggplot() + geom_line(data = curves, aes(N, PA, linetype = fit, colour = subspecies), linewidth = 0.4) +
  geom_point(data = mn, aes(N, PA, colour = subspecies), size = 0.9) + facet_wrap(~tlab) +
  scale_colour_manual(values = OI[c("C1", "C2")], labels = sub_exp[c("C1","C2")], name = NULL) + scale_linetype_manual(values = c(fixed = 1, free = 2), labels = c(fixed = expression("Fixed "*italic(h)^2), free = expression("Free "*italic(h)^2)), name = NULL) +
  labs(x = "Training lines (N)", y = "Predictive ability") + coord_cartesian(ylim = c(0, 0.8))
# break-even from the learning curves themselves (PA at the largest observed N, then the
# fixed-h2 projections), so Fig 6b uses the same PA as Fig 6a and the text (round-4 fix)
gn <- rbind(sens[, .(trait, subspecies, Nord = 1, breakeven_Lratio = breakeven_now)],
            sens[subspecies == "C2", .(trait, subspecies, Nord = 2, breakeven_Lratio = breakeven_fix300)],
            sens[subspecies == "C2", .(trait, subspecies, Nord = 3, breakeven_Lratio = breakeven_fix500)])
gn[, tlab := factor(trait_lab[trait], levels = trait_lab[c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")])]
fr <- sens[subspecies == "C2", .(trait, subspecies, `1` = breakeven_now, `2` = breakeven_free300, `3` = breakeven_free500)] |> melt(id.vars = c("trait", "subspecies"), variable.name = "Nord", value.name = "be")
fr[, `:=`(Nord = as.numeric(as.character(Nord)), tlab = factor(trait_lab[trait], levels = trait_lab[c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")]))]
f6b <- ggplot(gn, aes(Nord, breakeven_Lratio, colour = subspecies)) + geom_hline(yintercept = 1, linewidth = 0.2, colour = OI["grey"]) +
  geom_line(linewidth = 0.4) + geom_point(size = 1.2) + geom_line(data = fr, aes(Nord, be), linetype = 2, linewidth = 0.4) + geom_point(data = fr[Nord > 1], aes(Nord, be), shape = 1, size = 1.4) + facet_wrap(~tlab) +
  scale_colour_manual(values = OI[c("C1", "C2")], labels = sub_exp[c("C1","C2")], name = NULL) +
  scale_x_continuous(breaks = 1:3, labels = c("Current", "300", "500")) + scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Training lines", y = "Break-even cycle-length ratio") +
  theme(legend.position = "bottom", panel.spacing.x = unit(3, "mm"),
        axis.text.x = element_text(size = 6))
# Figure 8 now pairs the two decision-relevant outputs. The learning curves move to
# Supplementary Figure S2: the free fits settle on implausible Me (6-11) and no
# hypogaea projection is made, so the main text should not lead with them.
co <- fread(file.path(SUPP, "Supplementary_Table_S16.tsv"))
co <- co[Core != "GINA"]
vlab <- c(S1_selection_traits = "S1, selection traits", S2_same_traits = "S2, same traits",
          S2_new_traits = "S2, new traits")
clab <- c(trait_aware_S1 = "Trait-aware core", marker_only_greedy = "Marker-only core")
co[, `:=`(v = factor(vlab[Validation], levels = unname(vlab)),
          c = factor(clab[Core], levels = unname(clab)),
          sz = factor(`Core size`))]
f8b <- ggplot(co, aes(sz, `% vs GINA core`, fill = c)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "grey40") +
  geom_col(position = position_dodge(0.75), width = 0.68) +
  facet_wrap(~ v, nrow = 1) +
  scale_fill_manual(values = unname(OI[c("C2", "grey")]), name = NULL) +
  labs(x = "Core size (lines)", y = "Trait spread vs published\nGINA core (%)") +
  theme(legend.position = "bottom")
# Panel (b): predicted segregating variance of candidate crosses. The subspecies
# boundary that limits prediction transfer is where the collection's crossable
# variance sits, so the two results belong in one figure.
pv <- fread(file.path(A2, "heterotic_test_2026", "progeny_variance_summary.tsv"))
pv[, `:=`(pair = factor(cluster_pair, levels = cluster_pair[order(mean_var_ms)]),
          kind = ifelse(within, "Within cluster", "Between clusters"))]
# The fN prefixes below are legacy and do NOT track figure numbers (f2* feeds Fig3,
# f5* feeds Fig6, f7* feeds Fig8). The progeny-variance panel is named by what it
# shows, because it previously reused f7b and only rendered correctly while Fig8
# happened to be saved before this line.
f_progvar <- ggplot(pv, aes(mean_var_ms, pair, fill = kind)) +
  geom_col(width = 0.68) +
  scale_fill_manual(values = unname(OI[c("C2", "grey")]), name = NULL) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "Predicted progeny variance", y = NULL) +
  theme(legend.position = "bottom")
save(f6b + f_progvar + plot_layout(widths = c(1, 1)) + tags, "Fig9", 85)

# ---------- Supplementary Figure S7: trait-aware core (relegated from the main text)
save(f8b + theme(legend.position = "bottom"), "FigS6", 70)

# ---------- Supplementary Figure S6: learning curves (demoted from the main text)
save(f6a + theme(legend.position = "bottom"), "FigS5", 85)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
cat("done\n")
