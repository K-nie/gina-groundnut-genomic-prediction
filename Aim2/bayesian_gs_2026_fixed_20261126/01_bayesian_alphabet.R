# 01_bayesian_alphabet.R
# Author: Benjamin Narh-Madey
#
# Bayesian-alphabet genomic prediction (BayesB, BayesC, Bayesian Lasso)
# via BGLR. Compares to GBLUP from gs_feasibility_2026/03_gblup_cv.R.
# Should outperform GBLUP for traits with major-effect QTL (seed weight).
#
# Per (cycle, trait): 5-fold CV with BayesB + BayesC priors; report mean
# accuracy across folds and the gain over GBLUP.

suppressPackageStartupMessages({
  library(data.table)
  library(BGLR)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
IN_DIR <- file.path(PROJ, "Aim2", "bayesian_gs_2026")
OUT  <- file.path(PROJ, "Aim2", "bayesian_gs_2026_fixed_20261126")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno

# Mean impute
col_means <- colMeans(M, na.rm = TRUE)
na_ij <- which(is.na(M), arr.ind = TRUE)
if (nrow(na_ij) > 0) M[na_ij] <- col_means[na_ij[, 2]]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues <- merge(blues, bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle","treatment"))
blues_wide <- dcast(blues[!is.na(geno_name), .(cycle, geno_name, trait, season, BLUE)],
                    cycle + geno_name + trait ~ season, value.var = "BLUE", fun.aggregate = mean)
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

SEED <- 20260604L
K_FOLD <- 5L
N_REPS <- 5L     # BGLR is slower than GBLUP; fewer reps for sweep

run_bayesian_cv <- function(d, model_type, nIter = 5000, burnIn = 1000) {
  d <- d[!is.na(mean_S1S2)]
  if (nrow(d) < 30) return(NULL)
  keep <- match(d$geno_name, rownames(M))
  M_sub <- M[keep, ]
  y <- d$mean_S1S2
  set.seed(SEED)
  accs <- numeric(N_REPS)
  for (rep in seq_len(N_REPS)) {
    fold <- sample(rep(seq_len(K_FOLD), length.out = length(y)))
    preds <- numeric(length(y))
    for (k in seq_len(K_FOLD)) {
      train <- which(fold != k)
      test  <- which(fold == k)
      y_train <- y; y_train[test] <- NA
      fit <- tryCatch(
        BGLR(y = y_train,
             ETA = list(list(X = M_sub, model = model_type)),
             nIter = nIter, burnIn = burnIn, verbose = FALSE,
             saveAt = file.path(OUT, sprintf("tmp_%d_", rep))),
        error = function(e) NULL)
      if (is.null(fit)) { preds[test] <- NA; next }
      preds[test] <- fit$yHat[test]
    }
    if (sum(!is.na(preds)) > 5) {
      accs[rep] <- cor(preds, y, use = "pairwise.complete.obs")
    } else accs[rep] <- NA_real_
  }
  list(median_acc = median(accs, na.rm = TRUE),
       n_acc = length(y), n_reps_ok = sum(!is.na(accs)))
}

results <- list()
combos <- unique(blues_wide[!is.na(mean_S1S2), .(cycle, trait)])
for (i in seq_len(nrow(combos))) {
  cyc <- combos$cycle[i]; tr <- combos$trait[i]
  d <- blues_wide[cycle == cyc & trait == tr]
  cat(sprintf("[%s %s] ", cyc, tr))
  res_BB <- run_bayesian_cv(d, "BayesB")
  res_BC <- run_bayesian_cv(d, "BayesC")
  if (is.null(res_BB) && is.null(res_BC)) { cat("skip\n"); next }
  cat(sprintf("BayesB %.3f, BayesC %.3f\n",
              ifelse(is.null(res_BB), NA, res_BB$median_acc),
              ifelse(is.null(res_BC), NA, res_BC$median_acc)))
  results[[length(results) + 1L]] <- data.table(
    cycle = cyc, trait = tr,
    n_acc = if (!is.null(res_BB)) res_BB$n_acc else res_BC$n_acc,
    BayesB = if (!is.null(res_BB)) res_BB$median_acc else NA_real_,
    BayesC = if (!is.null(res_BC)) res_BC$median_acc else NA_real_
  )
}
res_dt <- rbindlist(results, fill = TRUE)

# Merge with GBLUP for comparison
gblup <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "gblup_cv_results.tsv"))
gblup <- gblup[, .(cycle, trait, GBLUP = acc_S1S2)]
final <- merge(res_dt, gblup, by = c("cycle","trait"), all.x = TRUE)
final[, gain_BayesB_over_GBLUP := BayesB - GBLUP]
final[, gain_BayesC_over_GBLUP := BayesC - GBLUP]
fwrite(final[order(-gain_BayesB_over_GBLUP)],
       file.path(OUT, "bayesian_vs_gblup.tsv"), sep = "\t")
print(final[order(cycle, trait), .(cycle, trait, n_acc,
                                    GBLUP = round(GBLUP, 3),
                                    BayesB = round(BayesB, 3),
                                    BayesC = round(BayesC, 3))])

# Cleanup tmp
file.remove(list.files(OUT, pattern = "^tmp_", full.names = TRUE))
cat(sprintf("\nOutputs in: %s\n", OUT))
