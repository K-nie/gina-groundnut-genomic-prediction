# 01_c3_demography.R
# Author: Benjamin Narh-Madey
#
# Demographic-history inference for Cluster 3 (Senegal-isolated) of
# the K = 3 sNMF structure. Two analyses:
#
# 1. Effective population size from LD decay (Sved 1971 / Hayes 2003):
#       E[r2] = 1 / (1 + 4*Ne*c) + 1/n     (Hayes 2003)
#       so   Ne = ( 1/(r2 - 1/n) - 1 ) / (4*c)
#    where c is recombination distance in Morgans and 1/n is the
#    sample-size correction.
#
#    Historical Ne is estimated from short-distance LD (large c maps
#    to recent generations; short c maps to ancient ones), using the
#    relationship Ne_t = 1 / (4 * c) generations back.
#
# 2. f3 (admixture) statistic: f3(C3; C1, C2) = E[(p_C3 - p_C1)(p_C3 - p_C2)]
#    negative value indicates C3 is admixed between C1 and C2 (Patterson 2012).
#
# References:
#   Sved JA. 1971. Linkage disequilibrium and homozygosity of chromosome
#     segments in finite populations. Theor Popul Biol 2:125-141.
#   Hayes BJ et al. 2003. Novel multilocus measure of linkage disequilibrium.
#     Genome Res 13:635-643.
#   Patterson N et al. 2012. Ancient admixture in human history.
#     Genetics 192:1065-1093.
#   Sved JA, Cameron EC, Gilchrist AS. 2013. Estimating effective population
#     size from linkage disequilibrium between unlinked loci. PLoS One 8:e69078.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "c3_demography_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M_full <- gf$genotfinal
indivnames <- gf$accessions

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]

map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M_full), marker)]

# Conversion: physical distance (bp) -> genetic distance (Morgans).
# Peanut estimated recombination rate ~ 2 cM/Mb (Bertioli 2019 reports
# overall genome length 2.8 Gb with ~ 1900 cM total = ~ 0.7 cM/Mb).
# Using 1 cM/Mb as a midpoint convention.
CM_PER_MB <- 1.0  # Morgans per Mb (10^6 bp = 0.01 Morgans = 1 cM)

# --- 1. Ne from LD decay -----------------------------------------------------
# We have per-cluster LD decay pairs (r2 vs distance) from
# ld_decay_2026/02_within_cluster_decay.R. Re-load and bin by distance.
ld_within <- fread(file.path(PROJ, "Aim1", "ld_decay_2026", "per_chr_decay_within_vs_global.tsv"))
ld_within <- ld_within[subset %in% c("C1","C2","C3")]
cat("per-chr within-cluster LD decay loaded:\n")
print(ld_within[, .(subset, chr, n_pairs, r2_max_short, half_decay_bp)][1:8])

# For Ne estimation we need raw r2-vs-distance pairs. The 01_ld_decay.R
# saved ld_pairs_subsample.tsv but only for the GLOBAL panel. For
# within-cluster Ne we need to recompute per-pair r2 within each cluster.
# Use a coarse approximation: bin pairs by physical distance and estimate
# Ne at each bin from the mean r2.
compute_pairwise_r2_by_distance <- function(rows, max_pairs_per_chr = 2500) {
  M_sub <- M_full[rows, , drop = FALSE]
  p <- colMeans(M_sub, na.rm = TRUE) / 2
  maf <- pmin(p, 1 - p)
  keep <- which(maf >= 0.05)
  M_sub <- M_sub[, keep]
  map_sub <- map[keep]
  n_sub <- nrow(M_sub)

  anchored_chrs <- c(paste0("Aradu.A0", 1:9), "Aradu.A10",
                     paste0("Araip.B0", 1:9), "Araip.B10")
  set.seed(20260604)
  all_pairs <- list()
  for (ch in anchored_chrs) {
    idx_ch <- which(map_sub$chr == ch)
    if (length(idx_ch) < 20) next
    pos_ch <- map_sub$pos[idx_ch]
    M_ch <- M_sub[, idx_ch]
    ord <- order(pos_ch); pos_ch <- pos_ch[ord]; M_ch <- M_ch[, ord]
    n_mk <- length(pos_ch)
    pair_rows <- list()
    for (i in seq_len(n_mk - 1)) {
      js <- (i + 1):n_mk
      d <- pos_ch[js] - pos_ch[i]
      js <- js[d <= 5e6]
      if (length(js) == 0) next
      pair_rows[[length(pair_rows) + 1L]] <- data.table(
        i = i, j = js, d = pos_ch[js] - pos_ch[i])
    }
    pairs <- rbindlist(pair_rows)
    if (nrow(pairs) > max_pairs_per_chr) pairs <- pairs[sample.int(nrow(pairs), max_pairs_per_chr)]
    r2 <- numeric(nrow(pairs))
    for (k in seq_len(nrow(pairs))) {
      x <- M_ch[, pairs$i[k]]; y <- M_ch[, pairs$j[k]]
      ok <- !is.na(x) & !is.na(y)
      if (sum(ok) < 20) { r2[k] <- NA_real_; next }
      r2[k] <- suppressWarnings(cor(x[ok], y[ok]))^2
    }
    pairs[, `:=`(r2 = r2, chr = ch)]
    all_pairs[[ch]] <- pairs[!is.na(r2)]
  }
  list(pairs = rbindlist(all_pairs), n = n_sub)
}

cat("\ncomputing pairwise r2 within C1, C2, C3...\n")
t0 <- Sys.time()
res_C1 <- compute_pairwise_r2_by_distance(which(clust == 1))
res_C2 <- compute_pairwise_r2_by_distance(which(clust == 2))
res_C3 <- compute_pairwise_r2_by_distance(which(clust == 3))
cat(sprintf("  %.0fs\n", as.numeric(Sys.time() - t0, units = "secs")))

# Ne estimation per distance bin
estimate_Ne <- function(pairs_dt, n_indiv, label) {
  pairs_dt[, distance_Morgans := (d / 1e6) * (CM_PER_MB / 100)]
  # Distance bins (log-spaced)
  pairs_dt[, dist_bin := cut(distance_Morgans,
                             breaks = c(0, 1e-4, 5e-4, 1e-3, 2e-3, 5e-3,
                                        1e-2, 2e-2, 5e-2, 1e-1),
                             labels = FALSE)]
  bin_stats <- pairs_dt[, .(c_med = median(distance_Morgans),
                             r2_med = median(r2),
                             r2_mean = mean(r2),
                             n_pairs = .N),
                        by = dist_bin]
  bin_stats <- bin_stats[!is.na(dist_bin)]
  bin_stats[, r2_adj := r2_mean - 1 / n_indiv]   # sample size correction
  bin_stats[, Ne := ifelse(r2_adj > 0,
                            ( 1 / r2_adj - 1 ) / (4 * c_med),
                            NA_real_)]
  bin_stats[, generations_back := 1 / (2 * c_med)]
  bin_stats[, cluster := label]
  bin_stats
}
Ne_C1 <- estimate_Ne(res_C1$pairs, res_C1$n, "C1")
Ne_C2 <- estimate_Ne(res_C2$pairs, res_C2$n, "C2")
Ne_C3 <- estimate_Ne(res_C3$pairs, res_C3$n, "C3")
Ne_all <- rbindlist(list(Ne_C1, Ne_C2, Ne_C3))
fwrite(Ne_all, file.path(OUT, "Ne_per_distance_bin.tsv"), sep = "\t")
cat("\n--- Ne per distance bin ---\n")
print(Ne_all[, .(cluster, c_med, r2_mean = round(r2_mean, 3),
                  Ne = round(Ne, 0), generations_back = round(generations_back, 0))])

# Headline median Ne over recent generations (small c) for each cluster
recent_Ne <- Ne_all[generations_back < 1000,
                    .(median_Ne_recent = median(Ne, na.rm = TRUE),
                      median_Ne_ancient = median(Ne[generations_back > 500], na.rm = TRUE),
                      n_bins = .N),
                    by = cluster]
fwrite(recent_Ne, file.path(OUT, "Ne_headline.tsv"), sep = "\t")
print(recent_Ne)

# Figure: Ne over generations back
p1 <- ggplot(Ne_all[!is.na(Ne) & Ne > 0],
             aes(generations_back, Ne, colour = cluster)) +
  geom_point(size = 2) +
  geom_line(linewidth = 0.6) +
  scale_x_log10() + scale_y_log10() +
  scale_colour_manual(values = c(C1 = "#1b6ca8", C2 = "#2ca02c", C3 = "#d62728")) +
  labs(x = "Generations before present (log)",
       y = "Effective population size Ne (log)",
       title = "Effective population size from LD decay (Hayes 2003 / Sved 1971)",
       subtitle = sprintf("Assumed recombination rate = %.1f cM/Mb (Bertioli 2019)", CM_PER_MB)) +
  theme_minimal(base_size = 11)
save_fig(p1, "fig_Ne_over_time", 8, 5)

# --- 2. f3-statistic for admixture -------------------------------------------
# f3(C3; C1, C2) = E[(p_C3 - p_C1) * (p_C3 - p_C2)] over markers
# Negative f3 indicates C3 has both p_C1 and p_C2 contributions.
af_per_cluster <- function(k) colMeans(M_full[clust == k, ], na.rm = TRUE) / 2
p_C1 <- af_per_cluster(1)
p_C2 <- af_per_cluster(2)
p_C3 <- af_per_cluster(3)
f3_C3_C1_C2 <- mean((p_C3 - p_C1) * (p_C3 - p_C2), na.rm = TRUE)
f3_C1_C2_C3 <- mean((p_C1 - p_C2) * (p_C1 - p_C3), na.rm = TRUE)
f3_C2_C1_C3 <- mean((p_C2 - p_C1) * (p_C2 - p_C3), na.rm = TRUE)
cat(sprintf("\nf3(C3; C1, C2) = %.4f  (negative -> C3 is admixed between C1 and C2)\n",
            f3_C3_C1_C2))
cat(sprintf("f3(C1; C2, C3) = %.4f\n", f3_C1_C2_C3))
cat(sprintf("f3(C2; C1, C3) = %.4f\n", f3_C2_C1_C3))

f3_dt <- data.table(
  test = c("f3(C3; C1, C2)", "f3(C1; C2, C3)", "f3(C2; C1, C3)"),
  value = c(f3_C3_C1_C2, f3_C1_C2_C3, f3_C2_C1_C3),
  interpretation = c(
    ifelse(f3_C3_C1_C2 < 0, "C3 admixed from C1 x C2", "C3 distinct from C1 x C2 admixture"),
    ifelse(f3_C1_C2_C3 < 0, "C1 admixed from C2 x C3", "C1 distinct from C2 x C3 admixture"),
    ifelse(f3_C2_C1_C3 < 0, "C2 admixed from C1 x C3", "C2 distinct from C1 x C3 admixture")
  )
)
fwrite(f3_dt, file.path(OUT, "f3_statistics.tsv"), sep = "\t")
print(f3_dt)

# Bootstrap standard error (1000 bootstraps over markers)
set.seed(20260604)
boot_f3 <- function(stat_fun, B = 1000) {
  vals <- replicate(B, {
    idx <- sample.int(length(p_C3), replace = TRUE)
    stat_fun(idx)
  })
  c(se = sd(vals), z = mean(vals) / sd(vals))
}
boot_C3 <- boot_f3(function(idx) mean((p_C3[idx] - p_C1[idx]) * (p_C3[idx] - p_C2[idx]), na.rm = TRUE))
cat(sprintf("\nf3(C3; C1, C2) = %.4f, bootstrap SE = %.4f, Z = %.2f\n",
            f3_C3_C1_C2, boot_C3["se"], f3_C3_C1_C2 / boot_C3["se"]))

cat(sprintf("\nOutputs in: %s\n", OUT))
