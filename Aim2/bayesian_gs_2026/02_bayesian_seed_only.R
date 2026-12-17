# 02_bayesian_seed_only.R
# Author: Benjamin Narh-Madey
#
# Focused BayesB / BayesC comparison vs GBLUP on the two seed-weight
# traits where a Bayesian alphabet should outperform GBLUP because of
# their documented major-effect QTL architecture (Pa_SS_A03 distal,
# A01 ~7 Mb pleiotropic locus).
#
# Reduced to one BayesB + one BayesC run per (cycle, seed-weight trait).
# 5-fold CV, 5 repetitions per fit. Total: 4 trait-cycle combos.

suppressPackageStartupMessages({
  library(data.table)
  library(BGLR)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "bayesian_gs_2026")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno
col_means <- colMeans(M, na.rm = TRUE)
na_ij <- which(is.na(M), arr.ind = TRUE)
if (nrow(na_ij) > 0) M[na_ij] <- col_means[na_ij[, 2]]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues_S2 <- blues[grepl("^S2_", env)]
blues_S2[, cycle := substr(env, 4, 5)]
ph <- merge(blues_S2[trait %in% c("Hundred_PodWgt_g","Hundred_SeedWgt_g"),
                     .(cycle, T_code = treatment, trait, BLUE)],
            bridge[, .(cycle, T_code, geno_name)],
            by = c("cycle","T_code"))

SEED <- 20260604L
K_FOLD <- 5L
N_REPS <- 5L

run_bayes_cv <- function(d, model_type, nIter = 5000, burnIn = 1000) {
  d <- d[!is.na(BLUE) & geno_name %in% rownames(M)]
  if (nrow(d) < 30) return(NULL)
  keep <- match(d$geno_name, rownames(M))
  M_sub <- M[keep, ]
  y <- d$BLUE
  set.seed(SEED)
  accs <- numeric(N_REPS)
  for (rep in seq_len(N_REPS)) {
    fold <- sample(rep(seq_len(K_FOLD), length.out = length(y)))
    preds <- numeric(length(y))
    for (k in seq_len(K_FOLD)) {
      train <- which(fold != k); test <- which(fold == k)
      y_train <- y; y_train[test] <- NA
      fit <- tryCatch(
        BGLR(y = y_train,
             ETA = list(list(X = M_sub, model = model_type)),
             nIter = nIter, burnIn = burnIn, verbose = FALSE,
             saveAt = file.path(OUT, sprintf("tmp_%s_%d_", model_type, rep))),
        error = function(e) NULL)
      if (is.null(fit)) { preds[test] <- NA; next }
      preds[test] <- fit$yHat[test]
    }
    accs[rep] <- if (sum(!is.na(preds)) > 5)
      cor(preds, y, use = "pairwise.complete.obs") else NA_real_
  }
  list(median_acc = median(accs, na.rm = TRUE), n_acc = length(y))
}

results <- list()
for (cyc in c("SC","LC")) {
  for (tr in c("Hundred_PodWgt_g","Hundred_SeedWgt_g")) {
    d <- ph[cycle == cyc & trait == tr]
    cat(sprintf("[%s %s] ", cyc, tr))
    res_BB <- run_bayes_cv(d, "BayesB")
    res_BC <- run_bayes_cv(d, "BayesC")
    cat(sprintf("BayesB %.3f  BayesC %.3f  (n = %d)\n",
                ifelse(is.null(res_BB), NA, res_BB$median_acc),
                ifelse(is.null(res_BC), NA, res_BC$median_acc),
                ifelse(is.null(res_BB), nrow(d), res_BB$n_acc)))
    results[[length(results) + 1L]] <- data.table(
      cycle = cyc, trait = tr,
      n_acc = if (!is.null(res_BB)) res_BB$n_acc else NA_integer_,
      BayesB = if (!is.null(res_BB)) res_BB$median_acc else NA_real_,
      BayesC = if (!is.null(res_BC)) res_BC$median_acc else NA_real_)
  }
}
res_dt <- rbindlist(results)
gblup <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "gblup_cv_results.tsv"))
gblup <- gblup[trait %in% c("Hundred_PodWgt_g","Hundred_SeedWgt_g"),
               .(cycle, trait, GBLUP = acc_S1S2)]
final <- merge(res_dt, gblup, by = c("cycle","trait"))
final[, gain_BayesB_over_GBLUP := BayesB - GBLUP]
final[, gain_BayesC_over_GBLUP := BayesC - GBLUP]
fwrite(final, file.path(OUT, "bayesian_vs_gblup_seedwgt.tsv"), sep = "\t")
print(final)

# Cleanup
file.remove(list.files(OUT, pattern = "^tmp_", full.names = TRUE))
cat(sprintf("\nOutputs in: %s\n", OUT))
