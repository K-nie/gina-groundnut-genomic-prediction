# 03_gblup_cv.R
# Author: Benjamin Narh-Madey
#
# GBLUP genomic-prediction feasibility on the APGCORSET phenotype panel.
# Per cycle (SC, LC) and per trait:
#   - Build response y_i = mean BLUE across S1 and S2 per matched accession
#   - 5-fold CV (random split, seed 20260604, 20 repetitions for CI)
#   - rrBLUP::mixed.solve with K = G matrix from script 02
#   - Pearson correlation between predicted and observed BLUEs per fold
#   - Report median accuracy + 5th/95th percentile across repetitions
#
# Also reports the Daetwyler 2008 deterministic accuracy ceiling
# r_max = sqrt(h^2 * N / (N + N_e * L / (2 * N_e + 1)))
# using the trait's Cullis H2 (from script 02 in phenotype_met_2026),
# Ne = 100 as a conservative effective population size for African
# groundnut breeding programmes, and L = 8429 markers.
#
# Output:
#   gblup_cv_results.tsv : per (cycle, trait): n_acc, mean_acc, se, r_S1,
#                          r_S1+S2, ceiling_H2_S1, ceiling_H2_S2
#
# References:
#   VanRaden PM. 2008. Efficient methods to compute genomic predictions.
#     J Dairy Sci 91:4414-4423.
#   Daetwyler HD, Villanueva B, Woolliams JA. 2008. Accuracy of
#     predicting the genetic risk of disease using a genome-wide
#     approach. PLoS One 3:e3395.
#   Endelman JB. 2011. Ridge regression and other kernels for genomic
#     selection with R package rrBLUP. Plant Genome 4:250-255.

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

blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]

her <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "heritability_cullis.tsv"))

SEED  <- 20260604L
K_FOLD <- 5L
N_REPS <- 20L

# Wide BLUEs: one row per (cycle, T_code, trait); columns S1, S2
blues_wide <- dcast(blues[, .(cycle, T_code = treatment, trait,
                              season, BLUE)],
                    cycle + T_code + trait ~ season,
                    value.var = "BLUE")
blues_wide <- merge(blues_wide,
                    bridge[, .(cycle, T_code, geno_name)],
                    by = c("cycle", "T_code"), all.x = TRUE)
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE),
           .SDcols = c("S1", "S2")]

# Daetwyler ceiling helper
daetwyler <- function(h2, N, Ne = 100, L = 8429) {
  if (is.na(h2) || h2 <= 0) return(NA_real_)
  Me <- Ne * L / (2 * Ne + 1)   # effective number of independent loci
  sqrt(h2 * N / (N + Me))
}

# Per-trait CV loop
run_cv <- function(y, g_names, K_full, seed = SEED, n_reps = N_REPS) {
  ok <- !is.na(y) & g_names %in% rownames(K_full)
  y <- y[ok]; g_names <- g_names[ok]
  if (length(y) < 30) return(NULL)
  idx <- match(g_names, rownames(K_full))
  Ks <- K_full[idx, idx]
  rownames(Ks) <- colnames(Ks) <- g_names
  set.seed(seed)
  accs <- numeric(n_reps)
  for (rep in seq_len(n_reps)) {
    fold <- sample(rep(seq_len(K_FOLD), length.out = length(y)))
    preds <- numeric(length(y))
    for (k in seq_len(K_FOLD)) {
      train <- which(fold != k)
      test  <- which(fold == k)
      y_train <- y; y_train[test] <- NA
      sol <- tryCatch(mixed.solve(y = y_train, K = Ks),
                      error = function(e) NULL)
      if (is.null(sol)) { preds[test] <- NA; next }
      g_hat <- sol$u
      preds[test] <- g_hat[test] + as.numeric(sol$beta)
    }
    if (sum(!is.na(preds)) > 5) {
      accs[rep] <- cor(preds, y, use = "pairwise.complete.obs")
    } else {
      accs[rep] <- NA_real_
    }
  }
  list(median_acc = median(accs, na.rm = TRUE),
       p05 = quantile(accs, 0.05, na.rm = TRUE),
       p95 = quantile(accs, 0.95, na.rm = TRUE),
       n_acc = length(y),
       n_reps_ok = sum(!is.na(accs)))
}

results <- list()
combos <- unique(blues_wide[!is.na(geno_name), .(cycle, trait)])
for (i in seq_len(nrow(combos))) {
  cyc <- combos$cycle[i]; tr <- combos$trait[i]
  d <- blues_wide[cycle == cyc & trait == tr]
  res_S1   <- run_cv(d$S1,        d$geno_name, K_full = G_mat)
  res_S1S2 <- run_cv(d$mean_S1S2, d$geno_name, K_full = G_mat)
  if (is.null(res_S1) && is.null(res_S1S2)) next
  # Daetwyler ceiling per env
  her_S1 <- her[env == paste0("S1_", cyc) & trait == tr, H2_cullis]
  her_S2 <- her[env == paste0("S2_", cyc) & trait == tr, H2_cullis]
  her_S1 <- if (length(her_S1) > 0) her_S1[1] else NA_real_
  her_S2 <- if (length(her_S2) > 0) her_S2[1] else NA_real_
  N_S1   <- if (!is.null(res_S1)) res_S1$n_acc else NA_integer_
  N_S1S2 <- if (!is.null(res_S1S2)) res_S1S2$n_acc else NA_integer_
  results[[length(results) + 1L]] <- data.table(
    cycle = cyc, trait = tr,
    n_acc_S1     = N_S1,
    n_acc_S1S2   = N_S1S2,
    acc_S1       = if (!is.null(res_S1))   res_S1$median_acc   else NA_real_,
    acc_S1_p05   = if (!is.null(res_S1))   res_S1$p05          else NA_real_,
    acc_S1_p95   = if (!is.null(res_S1))   res_S1$p95          else NA_real_,
    acc_S1S2     = if (!is.null(res_S1S2)) res_S1S2$median_acc else NA_real_,
    acc_S1S2_p05 = if (!is.null(res_S1S2)) res_S1S2$p05        else NA_real_,
    acc_S1S2_p95 = if (!is.null(res_S1S2)) res_S1S2$p95        else NA_real_,
    H2_S1        = her_S1,
    H2_S2        = her_S2,
    daet_S1      = daetwyler(her_S1, N_S1),
    daet_S2      = daetwyler(her_S2, N_S1S2)
  )
}
res_dt <- rbindlist(results)
fwrite(res_dt, file.path(OUT, "gblup_cv_results.tsv"), sep = "\t")

cat("\n--- GBLUP CV accuracy summary ---\n")
print(res_dt[order(cycle, -acc_S1S2),
             .(cycle, trait, n = n_acc_S1S2,
               acc_S1 = round(acc_S1, 3),
               acc_S1S2 = round(acc_S1S2, 3),
               H2_S1 = round(H2_S1, 2),
               daet_S1 = round(daet_S1, 3))])

cat(sprintf("\nWritten: %s\n", file.path(OUT, "gblup_cv_results.tsv")))
