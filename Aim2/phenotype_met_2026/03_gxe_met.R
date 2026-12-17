# 03_gxe_met.R
# Author: Benjamin Narh-Madey
#
# MET / GxE analysis combining Season 1 + Season 2 BLUEs per cycle
# (Shortcycle SC and Longcycle LC are distinct genotype subsets, so they
# cannot be merged into one MET matrix; each is analysed separately).
#
# For each cycle the matrix is genotypes x 2 seasons. With only 2
# environments the biplots are 1D-degenerate, so the load-bearing
# outputs are:
#   - Across-season repeatability per trait (Pearson + Spearman)
#   - Mean BLUE per genotype per trait
#   - Finlay-Wilkinson regression (genotype slope on environment mean)
#   - Shukla stability variance
#   - Wricke ecovalence
#   - AMMI stability value via metan (treats SC and LC as a combined MET
#     with envs = {S1_SC, S2_SC, S1_LC, S2_LC} where genotype-by-env is
#     block-diagonal)
#   - GGE biplot with all 4 envs (subset to common traits)
#   - Mean x stability scatter (the breeder-actionable plot)
#
# References:
#   Finlay KW, Wilkinson GN. 1963. Aust J Agric Res 14:742-754.
#   Shukla GK. 1972. Heredity 29:237-245.
#   Wricke G. 1962. Z Pflanzenzucht 47:92-96.
#   Eberhart SA, Russell WA. 1966. Crop Sci 6:36-40.
#   Gauch HG. 1992. Statistical analysis of regional yield trials.
#   Yan W, Hunt LA, Sheng Q, Szlavnics Z. 2000. Crop Sci 40:597-605.
#   Lin CS, Binns MR. 1988. Can J Plant Sci 68:193-198.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(metan)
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
blues[, cycle  := substr(env, 4, 5)]   # "SC" or "LC"
blues[, season := substr(env, 1, 2)]   # "S1" or "S2"
cat(sprintf("BLUEs rows: %d\n", nrow(blues)))

# --- Across-season repeatability per trait per cycle -------------------------
wide_per_cycle <- function(cyc) {
  d <- blues[cycle == cyc]
  dcast(d, treatment + accession_canonical + trait ~ season, value.var = "BLUE")
}
repeatab <- list()
for (cyc in c("SC", "LC")) {
  w <- wide_per_cycle(cyc)
  res <- w[, .(
    n_geno  = sum(!is.na(S1) & !is.na(S2)),
    r_Pear  = if (sum(!is.na(S1) & !is.na(S2)) > 5) cor(S1, S2, use = "pairwise") else NA_real_,
    r_Spear = if (sum(!is.na(S1) & !is.na(S2)) > 5) cor(S1, S2, method = "spearman", use = "pairwise") else NA_real_,
    mean_S1 = mean(S1, na.rm = TRUE),
    mean_S2 = mean(S2, na.rm = TRUE)
  ), by = trait]
  res[, cycle := cyc]
  repeatab[[cyc]] <- res
}
repeatab <- rbindlist(repeatab)
setcolorder(repeatab, c("cycle","trait","n_geno","r_Pear","r_Spear","mean_S1","mean_S2"))
fwrite(repeatab, file.path(TAB, "across_season_repeatability.tsv"), sep = "\t")
cat("\n--- across-season repeatability per (cycle, trait) ---\n")
print(repeatab[, .(cycle, trait, n_geno,
                   r_Pear  = round(r_Pear, 3),
                   r_Spear = round(r_Spear, 3))])

# --- Long matrix for metan / GxE analysis ------------------------------------
# metan expects long: ENV, GEN, REP, value. We treat each season as one ENV
# (within cycle), and use BLUE as the replicate-free value with REP = 1.
mk_long <- function(cyc, trait_) {
  d <- blues[cycle == cyc & trait == trait_ & !is.na(BLUE),
             .(ENV = season, GEN = treatment, REP = 1L, value = BLUE)]
  d
}

# Traits to analyse (matched across all four envs in both cycles)
shared_traits <- intersect(
  unique(blues[cycle == "SC", trait]),
  unique(blues[cycle == "LC", trait])
)
cat(sprintf("\nShared traits across SC and LC: %s\n", paste(shared_traits, collapse = ", ")))

# --- Per-cycle stability stats (FW slope, Shukla, Wricke, Lin-Binns) ---------
stability_long <- list()
for (cyc in c("SC", "LC")) {
  for (trait_ in shared_traits) {
    d <- mk_long(cyc, trait_)
    if (nrow(d) < 20 || uniqueN(d$ENV) < 2) next
    # Finlay-Wilkinson regression
    env_mean <- d[, .(env_mean = mean(value)), by = ENV]
    d <- merge(d, env_mean, by = "ENV")
    fw <- d[, {
      if (length(unique(env_mean)) < 2) {
        list(FW_slope = NA_real_, FW_intercept = NA_real_,
             mean_y = mean(value), n = .N)
      } else {
        fit <- coef(lm(value ~ env_mean))
        list(FW_slope = fit[[2]], FW_intercept = fit[[1]],
             mean_y = mean(value), n = .N)
      }
    }, by = GEN]
    # Shukla / Wricke / ASV / Pi from metan::ge_stats
    g <- tryCatch(ge_stats(d, env = ENV, gen = GEN, rep = REP, resp = value,
                           verbose = FALSE),
                  error = function(e) NULL)
    gs <- NULL
    if (!is.null(g)) {
      raw <- g$ge_stats
      if (is.data.frame(raw) && "GEN" %in% colnames(raw)) {
        gs <- as.data.table(raw)
        sel <- intersect(c("GEN","Y","Shukla","Wi_g","Pi_a","ASV"), colnames(gs))
        gs <- gs[, sel, with = FALSE]
      }
    }
    if (is.null(gs) || nrow(gs) == 0 || !"GEN" %in% colnames(gs)) {
      out <- copy(fw)
      out[, `:=`(Shukla = NA_real_, Wi_g = NA_real_,
                 Pi_a = NA_real_, ASV = NA_real_)]
    } else {
      out <- merge(fw, gs, by = "GEN", all.x = TRUE)
    }
    out[, `:=`(cycle = cyc, trait = trait_)]
    stability_long[[length(stability_long) + 1L]] <- out
  }
}
stab <- rbindlist(stability_long, fill = TRUE)
setcolorder(stab, c("cycle","trait","GEN","mean_y","FW_slope","FW_intercept",
                    intersect(c("Shukla","Wi_g","Pi_a","ASV"), colnames(stab))))
# Attach accession names: one canonical name per (cycle, treatment)
acc_map <- unique(blues[, .(cycle, GEN = treatment, accession_canonical)])
acc_map <- acc_map[!is.na(accession_canonical)]
acc_map <- acc_map[, head(.SD, 1), by = .(cycle, GEN)]
stab <- merge(stab, acc_map, by = c("cycle","GEN"), all.x = TRUE)
fwrite(stab, file.path(TAB, "stability_stats.tsv"), sep = "\t")
cat(sprintf("\nstability stats rows: %d (cycle x trait x genotype)\n", nrow(stab)))

# --- Headline tables: top broadly-adapted vs niche-adapted per trait ---------
top_per_trait <- function(cyc, trait_, k = 5) {
  d <- stab[cycle == cyc & trait == trait_]
  if (nrow(d) == 0) return(NULL)
  hi_mean <- d[order(-mean_y)][seq_len(min(k, .N))]
  hi_mean[, rank_class := "top_mean"]
  stable <- d[order(Shukla)][seq_len(min(k, .N))]
  stable[, rank_class := "most_stable"]
  niche <- d[order(-FW_slope)][seq_len(min(k, .N))]
  niche[, rank_class := "niche_adapted_high_slope"]
  bound <- rbindlist(list(hi_mean, stable, niche), use.names = TRUE, fill = TRUE)
  bound[, `:=`(cycle = cyc, trait = trait_)]
  bound[, .(cycle, trait, GEN, accession_canonical, mean_y, FW_slope, Shukla, rank_class)]
}
headlines <- rbindlist(lapply(c("SC","LC"), function(cyc) {
  rbindlist(lapply(shared_traits, function(tr) top_per_trait(cyc, tr)),
            use.names = TRUE, fill = TRUE)
}), use.names = TRUE, fill = TRUE)
fwrite(headlines, file.path(TAB, "top_lines_per_trait.tsv"), sep = "\t")

# --- GGE biplot (combined SC+LC across all 4 envs, per trait) ----------------
# metan::gge() requires balanced data, so subset to genotypes present in every
# ENV. Treating SC and LC as 4 envs, no genotype will be present in all 4
# (since SC/LC are disjoint). Run GGE per cycle (2 envs each) which gives a
# degenerate 1D biplot but still produces ranking outputs.
gge_per_cycle <- function(cyc, trait_) {
  d <- mk_long(cyc, trait_)
  if (uniqueN(d$ENV) < 2 || uniqueN(d$GEN) < 5) return(NULL)
  tryCatch(gge(d, env = ENV, gen = GEN, resp = value),
           error = function(e) NULL)
}

# Pick PHM_cm, PlotPodWgt_g if shared, Hundred_PodWgt_g, SHpct as the
# biplot-worthy yield-relevant traits when present
biplot_traits <- intersect(c("PHM_cm","Hundred_PodWgt_g","PlotPodWgt_g",
                             "PlantPodWgt","DM","SHpct","PL_mm"),
                           shared_traits)
biplot_traits <- head(biplot_traits, 4)

for (cyc in c("SC","LC")) {
  for (tr in biplot_traits) {
    gobj <- gge_per_cycle(cyc, tr)
    if (is.null(gobj)) next
    p <- tryCatch(plot(gobj, type = 2),  # mean-vs-stability view
                  error = function(e) NULL)
    if (!is.null(p)) {
      save_fig(p + ggtitle(sprintf("GGE mean-vs-stability, %s, trait = %s",
                                   cyc, tr)),
               sprintf("fig_gge_mean_stab_%s_%s", cyc, tr), 7, 5.5)
    }
  }
}

# --- AMMI on combined data per cycle -----------------------------------------
for (cyc in c("SC","LC")) {
  for (tr in biplot_traits) {
    d <- mk_long(cyc, tr)
    if (uniqueN(d$ENV) < 2 || uniqueN(d$GEN) < 5) next
    amm <- tryCatch(performs_ammi(d, env = ENV, gen = GEN, rep = REP, resp = value,
                                  verbose = FALSE),
                    error = function(e) NULL)
    if (is.null(amm)) next
    # Save the model summary
    out <- as.data.table(amm$value$ANOVA)
    fwrite(out, file.path(TAB, sprintf("ammi_anova_%s_%s.tsv", cyc, tr)),
           sep = "\t")
  }
}

# --- Mean x stability scatter (the breeder-actionable plot) ------------------
for (cyc in c("SC","LC")) {
  for (tr in biplot_traits) {
    d <- stab[cycle == cyc & trait == tr & !is.na(mean_y) & !is.na(Shukla)]
    if (nrow(d) < 5) next
    # Label top 5 high-mean stable and top 5 high-mean unstable
    d[, hi_mean_lo_shukla := order(order(-mean_y * (Shukla < median(Shukla, na.rm = TRUE)) ))]
    d[, hi_mean_hi_shukla := order(order(-mean_y * (Shukla >= median(Shukla, na.rm = TRUE)) ))]
    d[, label_top := ifelse(hi_mean_lo_shukla <= 5 | hi_mean_hi_shukla <= 5,
                            accession_canonical, "")]
    p <- ggplot(d, aes(mean_y, Shukla)) +
      geom_point(aes(colour = mean_y), size = 2.2, alpha = 0.85) +
      ggrepel::geom_text_repel(aes(label = label_top), size = 2.6,
                               max.overlaps = 12) +
      scale_color_viridis_c(option = "C") +
      geom_vline(xintercept = median(d$mean_y, na.rm = TRUE),
                 linetype = "dashed", colour = "grey60") +
      geom_hline(yintercept = median(d$Shukla, na.rm = TRUE),
                 linetype = "dashed", colour = "grey60") +
      labs(x = sprintf("Mean BLUE (%s, %s, S1+S2)", cyc, tr),
           y = "Shukla stability variance (lower = more stable)",
           title = sprintf("Mean x stability scatter, %s, trait = %s",
                           cyc, tr),
           colour = "Mean") +
      theme_minimal(base_size = 11)
    save_fig(p, sprintf("fig_mean_stab_%s_%s", cyc, tr), 7, 5.5)
  }
}

# --- Heatmap of across-season Pearson r per trait ----------------------------
p_heat <- ggplot(repeatab[!is.na(r_Pear)],
                 aes(cycle, trait, fill = r_Pear)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.2f", r_Pear)), size = 3) +
  scale_fill_gradient2(low = "#b2182b", mid = "white", high = "#2166ac",
                       midpoint = 0, limits = c(-1, 1)) +
  labs(x = NULL, y = NULL, fill = "Pearson r",
       title = "Across-season repeatability (S1 BLUE vs S2 BLUE) per trait") +
  theme_minimal(base_size = 11)
save_fig(p_heat, "fig_across_season_repeatability_heatmap", 7, 5)

cat(sprintf("\nOutputs in: %s\n", OUT))
