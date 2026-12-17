# 01_rf_shap.R
# Author: Benjamin Narh-Madey
#
# Random Forest + permutation importance for within-pool traits where
# GBLUP underperformed. Tests for marker x marker epistasis or
# non-linear patterns linear GBLUP misses.

suppressPackageStartupMessages({
  library(data.table)
  library(ranger)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
IN_DIR <- file.path(PROJ, "Aim2", "rf_shap_2026")
OUT  <- file.path(PROJ, "Aim2", "rf_shap_2026_fixed_20261126")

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
blues[, cycle := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues <- merge(blues, bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle","treatment"))
bw <- dcast(blues[!is.na(geno_name), .(cycle, geno_name, trait, season, BLUE)],
            cycle + geno_name + trait ~ season, value.var = "BLUE", fun.aggregate = mean)
bw[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

SEED <- 20260604L
K_FOLD <- 5L
N_REPS <- 5L
N_TREES <- 500L

run_rf_cv <- function(d) {
  d <- d[!is.na(mean_S1S2)]
  if (nrow(d) < 30) return(NULL)
  keep <- match(d$geno_name, rownames(M))
  M_sub <- M[keep, ]
  y <- d$mean_S1S2
  set.seed(SEED)
  accs <- numeric(N_REPS)
  imp_sum <- numeric(ncol(M_sub))
  for (rep in seq_len(N_REPS)) {
    fold <- sample(rep(seq_len(K_FOLD), length.out = length(y)))
    preds <- numeric(length(y))
    for (k in seq_len(K_FOLD)) {
      train <- which(fold != k); test <- which(fold == k)
      fit <- tryCatch(ranger(x = M_sub[train, ], y = y[train],
                              num.trees = N_TREES, importance = "impurity",
                              num.threads = parallel::detectCores() - 1L,
                              seed = SEED + rep),
                      error = function(e) NULL)
      if (is.null(fit)) { preds[test] <- NA; next }
      pr <- predict(fit, data = M_sub[test, , drop = FALSE])
      preds[test] <- pr$predictions
      imp_sum <- imp_sum + fit$variable.importance
    }
    accs[rep] <- cor(preds, y, use = "pairwise.complete.obs")
  }
  list(median_acc = median(accs, na.rm = TRUE),
       n_acc = length(y),
       importance = imp_sum / (K_FOLD * N_REPS))
}

# Run only for cycle SC where GBLUP gave mixed accuracy
target_traits <- c("DM","DFF","PHM_cm","Hundred_PodWgt_g","Hundred_SeedWgt_g",
                   "SHpct","PlotPodWgt_g","PlotSeedWgt_g")
results <- list()
imp_dt <- list()
for (cyc in c("SC","LC")) {
  for (tr in target_traits) {
    d <- bw[cycle == cyc & trait == tr]
    cat(sprintf("[%s %s] ", cyc, tr))
    res <- run_rf_cv(d)
    if (is.null(res)) { cat("skip\n"); next }
    cat(sprintf("RF acc = %.3f (n = %d)\n", res$median_acc, res$n_acc))
    results[[length(results) + 1L]] <- data.table(
      cycle = cyc, trait = tr, n_acc = res$n_acc, RF_acc = res$median_acc)
    # Keep top-50 important markers per (cycle, trait)
    top <- data.table(marker = colnames(M), importance = res$importance,
                       cycle = cyc, trait = tr)
    top <- top[order(-importance)][1:50]
    imp_dt[[length(imp_dt) + 1L]] <- top
  }
}
res_dt <- rbindlist(results)
imp_all <- rbindlist(imp_dt)
fwrite(res_dt, file.path(OUT, "rf_cv_results.tsv"), sep = "\t")
fwrite(imp_all, file.path(OUT, "rf_top_markers.tsv"), sep = "\t")

# Compare against GBLUP
gblup <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "gblup_cv_results.tsv"))
gblup <- gblup[, .(cycle, trait, GBLUP = acc_S1S2)]
cmp <- merge(res_dt, gblup, by = c("cycle","trait"))
cmp[, gain_RF_over_GBLUP := RF_acc - GBLUP]
fwrite(cmp[order(-gain_RF_over_GBLUP)],
       file.path(OUT, "rf_vs_gblup.tsv"), sep = "\t")
print(cmp[order(-gain_RF_over_GBLUP)])

cat(sprintf("\nOutputs in: %s\n", OUT))
