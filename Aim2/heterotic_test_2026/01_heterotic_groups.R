# 01_heterotic_groups.R
# Author: Benjamin Narh-Madey
#
# Heterotic-group test using the K = 3 sNMF clusters. Quantifies
# whether the genomic clusters function as breeding heterotic pools
# by comparing within-cluster and between-cluster genetic distance
# and by predicting Mendelian sampling (cross-progeny) variance for
# hypothetical crosses.
#
# Peanut is autogamous and selfing, so "heterotic group" in the
# strict hybrid-crop sense is not the right framing; the practical
# question is whether between-cluster crosses produce wider
# segregating progeny distributions than within-cluster crosses,
# which directly informs Dr. Danso's parent-pair selection for the
# 2025+ programme.
#
# Outputs:
#   within_vs_between_distance.tsv     summary stats
#   recommended_crosses.tsv             top cross pairs per cluster combination
#   figures/fig_within_vs_between.{png,pdf}
#   figures/fig_predicted_progeny_var.{png,pdf}
#
# References:
#   Schnell FW. 1982. A synoptic study of methods and categories of
#     plant breeding. Z Pflanzenzucht 89:1-18 (usefulness criterion).
#   Bonk S et al. 2016. Mendelian sampling covariability. Genetics
#     Selection Evolution 48:43.
#   Lehermeier C et al. 2017. Genomic variance estimates: with or
#     without disequilibrium covariances? J Anim Breed Genet 134:232-241.
#   Allier A et al. 2019. Improving short- and long-term genetic gain
#     by accounting for within-family variance in optimal cross-selection.
#     Front Genet 10:1006.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "heterotic_test_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Inputs
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G_dosage <- gf$genotfinal
indivnames <- gf$accessions

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
stopifnot(!any(is.na(clust)))
cat("accessions per cluster:\n"); print(table(clust))

# Reuse the GS feasibility G matrix where possible; otherwise rebuild on
# the full 1,049-panel for the heterotic comparison.
G_full <- {
  M <- G_dosage
  col_means <- colMeans(M, na.rm = TRUE)
  na_ij <- which(is.na(M), arr.ind = TRUE)
  if (nrow(na_ij) > 0) M[na_ij] <- col_means[na_ij[, 2]]
  p <- colMeans(M) / 2
  denom <- 2 * sum(p * (1 - p))
  P_mat <- matrix(2 * p, nrow = nrow(M), ncol = ncol(M), byrow = TRUE)
  Z <- M - P_mat
  G_mat <- tcrossprod(Z) / denom
  rownames(G_mat) <- colnames(G_mat) <- indivnames
  G_mat
}
cat(sprintf("G matrix on full panel: %d x %d, diagonal median %.2f\n",
            nrow(G_full), ncol(G_full), median(diag(G_full))))

# IBS distance (Manhattan / (2 * markers)) on the dosage matrix
G_dos <- G_dosage
col_means <- colMeans(G_dos, na.rm = TRUE)
na_ij <- which(is.na(G_dos), arr.ind = TRUE)
if (nrow(na_ij) > 0) G_dos[na_ij] <- col_means[na_ij[, 2]]
cat("computing pairwise IBS distance on full panel...\n")
t0 <- Sys.time()
IBS_dist <- as.matrix(dist(G_dos, method = "manhattan")) / (2 * ncol(G_dos))
cat(sprintf("  %.1f s\n", as.numeric(Sys.time() - t0, units = "secs")))

# --- Within vs between cluster distance --------------------------------------
n <- length(indivnames)
pairs_dt <- data.table()
for (c_i in 1:3) {
  for (c_j in c_i:3) {
    idx_i <- which(clust == c_i)
    idx_j <- which(clust == c_j)
    if (c_i == c_j) {
      # Within-cluster: upper-triangle pairs only
      ij <- t(combn(idx_i, 2))
      d  <- IBS_dist[cbind(ij[, 1], ij[, 2])]
    } else {
      # Between-cluster: all pairs
      ij <- expand.grid(idx_i, idx_j)
      d  <- IBS_dist[cbind(ij[, 1], ij[, 2])]
    }
    pairs_dt <- rbind(pairs_dt,
                      data.table(comparison = sprintf("C%d_vs_C%d", c_i, c_j),
                                 within = (c_i == c_j),
                                 distance = d))
  }
}

summary_dt <- pairs_dt[, .(
  n_pairs = .N,
  mean_dist = mean(distance, na.rm = TRUE),
  median_dist = median(distance, na.rm = TRUE),
  sd_dist = sd(distance, na.rm = TRUE)
), by = .(comparison, within)]
fwrite(summary_dt, file.path(OUT, "within_vs_between_distance.tsv"), sep = "\t")
cat("\n--- within vs between cluster pairwise IBS distance ---\n")
print(summary_dt[order(comparison)])

# Figure 1: violin / box of distance by comparison
pairs_for_plot <- pairs_dt[sample.int(nrow(pairs_dt),
                                       min(50000, nrow(pairs_dt)))]
p1 <- ggplot(pairs_for_plot,
             aes(comparison, distance, fill = within)) +
  geom_violin(alpha = 0.65, scale = "width") +
  geom_boxplot(width = 0.15, outlier.size = 0.3, alpha = 0.8) +
  scale_fill_manual(values = c(`TRUE` = "#7fbf7b", `FALSE` = "#d62728"),
                    labels = c("Between-cluster", "Within-cluster"),
                    name = NULL) +
  labs(x = "Cluster comparison", y = "Pairwise IBS distance",
       title = "Within-cluster vs between-cluster genetic distance (K = 3)",
       subtitle = "Each violin is a downsample of all pairs in that comparison") +
  theme_minimal(base_size = 11)
save_fig(p1, "fig_within_vs_between", 9, 5)

# --- Predicted progeny / Mendelian sampling variance per cluster pair --------
# For two parents i, j with VanRaden G matrix entries:
#   Var_MS(F1 -> RIL) = 0.5 * (G_ii + G_jj - 2 * G_ij)
# This is the parental marker-variance contribution to the progeny segregation
# variance ignoring marker effects. Larger values indicate parents that span
# more of the marker space and therefore produce wider segregating progeny.
parents_one_per_cluster <- function(n_per = 30, seed = 20260604) {
  set.seed(seed)
  out <- list()
  for (k in 1:3) {
    ids <- which(clust == k)
    if (length(ids) > n_per) ids <- sample(ids, n_per)
    out[[k]] <- indivnames[ids]
  }
  out
}
parents <- parents_one_per_cluster(n_per = 30)

var_ms_for_pair <- function(name_i, name_j) {
  G_ii <- G_full[name_i, name_i]
  G_jj <- G_full[name_j, name_j]
  G_ij <- G_full[name_i, name_j]
  0.5 * (G_ii + G_jj - 2 * G_ij)
}

cross_rows <- list()
for (a in 1:3) {
  for (b in a:3) {
    pa <- parents[[a]]; pb <- parents[[b]]
    if (a == b && length(pa) < 2) next
    if (a == b) {
      ij <- t(combn(seq_along(pa), 2))
      for (r in seq_len(nrow(ij))) {
        cross_rows[[length(cross_rows) + 1L]] <- data.table(
          cluster_pair = sprintf("C%d x C%d", a, b),
          parent1 = pa[ij[r, 1]], parent2 = pa[ij[r, 2]],
          var_ms = var_ms_for_pair(pa[ij[r, 1]], pa[ij[r, 2]])
        )
      }
    } else {
      for (i in pa) for (j in pb) {
        cross_rows[[length(cross_rows) + 1L]] <- data.table(
          cluster_pair = sprintf("C%d x C%d", a, b),
          parent1 = i, parent2 = j,
          var_ms = var_ms_for_pair(i, j)
        )
      }
    }
  }
}
cross_dt <- rbindlist(cross_rows)
cross_dt[, within := substr(cluster_pair, 1, 2) == substr(cluster_pair, 6, 7)]
fwrite(cross_dt, file.path(OUT, "predicted_progeny_variance.tsv"), sep = "\t")

cross_summary <- cross_dt[, .(
  n_pairs = .N,
  mean_var_ms   = mean(var_ms, na.rm = TRUE),
  median_var_ms = median(var_ms, na.rm = TRUE)
), keyby = .(cluster_pair, within)]
fwrite(cross_summary, file.path(OUT, "progeny_variance_summary.tsv"), sep = "\t")
print(cross_summary)

p2 <- ggplot(cross_dt, aes(cluster_pair, var_ms, fill = within)) +
  geom_boxplot(outlier.size = 0.7, alpha = 0.85) +
  scale_fill_manual(values = c(`TRUE` = "#7fbf7b", `FALSE` = "#d62728"),
                    labels = c("Between-cluster cross", "Within-cluster cross"),
                    name = NULL) +
  labs(x = "Cluster pair", y = "Predicted Mendelian sampling variance",
       title = "Predicted cross-progeny variance per cluster combination",
       subtitle = "30 parents per cluster sampled; Var_MS = 0.5 (G_ii + G_jj - 2 G_ij)") +
  theme_minimal(base_size = 11)
save_fig(p2, "fig_predicted_progeny_var", 9, 5)

# --- Recommended top 10 crosses per cluster combination ----------------------
top_per_cluster_pair <- cross_dt[order(-var_ms), head(.SD, 10),
                                  by = cluster_pair]
fwrite(top_per_cluster_pair, file.path(OUT, "recommended_crosses.tsv"),
       sep = "\t")
cat("\n--- top 5 crosses per cluster combination ---\n")
print(top_per_cluster_pair[, head(.SD, 5), by = cluster_pair][
  , .(cluster_pair, parent1, parent2, var_ms = round(var_ms, 3))])

cat(sprintf("\nOutputs in: %s\n", OUT))
