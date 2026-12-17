# 04_cluster_blocked_cv.R
# Author: Benjamin Narh-Madey
#
# Leave-one-cluster-out CV using the K = 3 sNMF clusters from structure_2026/.
# Train on two clusters, predict the held-out cluster, compute Pearson r.
# Contrasts with the random 5-fold CV in script 03 to surface whether
# prediction accuracy depends on within-cluster training-set sharing.
#
# If accuracy drops near zero when crossing cluster boundaries, the random
# 5-fold accuracy is structure-inflated and the panel is too genetically
# structured for cross-pool GS without explicit kinship modelling.

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gs_feasibility_2026")

bridge <- fread(file.path(OUT, "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]

G_obj <- readRDS(file.path(OUT, "G_matrix.rds"))
G_mat <- G_obj$G

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust_map <- Q3[, .(geno_name = name, dom_cluster)]

blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues_wide <- dcast(blues[, .(cycle, T_code = treatment, trait, season, BLUE)],
                    cycle + T_code + trait ~ season, value.var = "BLUE")
blues_wide <- merge(blues_wide, bridge[, .(cycle, T_code, geno_name)],
                    by = c("cycle","T_code"), all.x = TRUE)
blues_wide <- merge(blues_wide, clust_map, by = "geno_name", all.x = TRUE)
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

cat("\n--- accessions per cluster per cycle ---\n")
print(blues_wide[!is.na(geno_name) & !is.na(dom_cluster),
                 uniqueN(geno_name), by = .(cycle, dom_cluster)])

run_loco <- function(y, g_names, clusters, K_full) {
  ok <- !is.na(y) & g_names %in% rownames(K_full) & !is.na(clusters)
  y <- y[ok]; g_names <- g_names[ok]; clusters <- clusters[ok]
  if (length(y) < 30 || length(unique(clusters)) < 2) return(NULL)
  idx <- match(g_names, rownames(K_full))
  Ks <- K_full[idx, idx]
  rownames(Ks) <- colnames(Ks) <- g_names
  res <- list()
  for (held in sort(unique(clusters))) {
    train_idx <- which(clusters != held)
    test_idx  <- which(clusters == held)
    if (length(train_idx) < 20 || length(test_idx) < 5) next
    y_train <- y; y_train[test_idx] <- NA
    sol <- tryCatch(mixed.solve(y = y_train, K = Ks),
                    error = function(e) NULL)
    if (is.null(sol)) next
    g_hat <- sol$u
    preds <- g_hat[test_idx] + as.numeric(sol$beta)
    obs   <- y[test_idx]
    if (sum(!is.na(preds)) > 5) {
      r <- cor(preds, obs, use = "pairwise.complete.obs")
    } else {
      r <- NA_real_
    }
    res[[length(res) + 1L]] <- data.table(
      cluster_held = held,
      n_train      = length(train_idx),
      n_test       = length(test_idx),
      acc          = r
    )
  }
  rbindlist(res)
}

results <- list()
combos <- unique(blues_wide[!is.na(geno_name) & !is.na(dom_cluster), .(cycle, trait)])
for (i in seq_len(nrow(combos))) {
  cyc <- combos$cycle[i]; tr <- combos$trait[i]
  d <- blues_wide[cycle == cyc & trait == tr]
  res <- run_loco(d$mean_S1S2, d$geno_name, d$dom_cluster, K_full = G_mat)
  if (is.null(res) || nrow(res) == 0) next
  res[, `:=`(cycle = cyc, trait = tr)]
  results[[length(results) + 1L]] <- res
}
res_dt <- rbindlist(results)
fwrite(res_dt, file.path(OUT, "loco_cv_results.tsv"), sep = "\t")

# Aggregate per (cycle, trait): mean accuracy across held-out clusters
agg <- res_dt[, .(loco_acc_median = median(acc, na.rm = TRUE),
                  loco_acc_min    = min(acc,    na.rm = TRUE),
                  loco_acc_max    = max(acc,    na.rm = TRUE),
                  n_held          = .N),
              by = .(cycle, trait)]
fwrite(agg, file.path(OUT, "loco_cv_summary.tsv"), sep = "\t")

# Compare side by side to random 5-fold
rand <- fread(file.path(OUT, "gblup_cv_results.tsv"))
side <- merge(rand[, .(cycle, trait, n_acc = n_acc_S1S2, acc_random = acc_S1S2)],
              agg, by = c("cycle","trait"), all = TRUE)
side[, acc_collapse := acc_random - loco_acc_median]
fwrite(side[order(cycle, -acc_random)],
       file.path(OUT, "random_vs_loco_compare.tsv"), sep = "\t")

cat("\n--- random 5-fold vs leave-one-cluster-out (mean BLUE S1+S2) ---\n")
print(side[order(cycle, -acc_random),
           .(cycle, trait, n_acc,
             rand   = round(acc_random,      3),
             loco   = round(loco_acc_median, 3),
             drop   = round(acc_collapse,    3))])

cat(sprintf("\nWritten: %s\n", file.path(OUT, "loco_cv_summary.tsv")))
