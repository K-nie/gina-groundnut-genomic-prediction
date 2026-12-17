# 04_pooled_vs_within_matched.R
# Author: Benjamin Narh-Madey
#
# Round-4 review (brutal-critic M2): in 01, the 'pooled' arm trained on ALL
# remaining target-subspecies folds plus the other subspecies, but was compared
# with a 'within' arm subsampled to the cross-arm size. The gain from pooling
# was therefore confounded with extra own-subspecies lines.
# Here, on the same test folds (same seed and fold scheme as 01):
#   within_full : train on all remaining target folds (wi)
#   pooled      : wi + all lines of the other subspecies, cycle as fixed effect
#   pooled_sub  : as pooled, plus a subspecies fixed effect (C2 indicator)
# Paired differences pooled - within_full and pooled_sub - within_full, tested
# with the corrected resampled t-test (Nadeau & Bengio 2003; variance
# (1/J + n_test/n_train) s^2, J - 1 df, J = 100), Holm across the 26 tests.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_structure_aware_20261126")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
NREP <- 20; K <- 5
pred <- function(tr_ids, te_ids, y, Xall) {
  X <- Xall[tr_ids, , drop = FALSE]; X <- X[, apply(X, 2, function(z) length(unique(z)) > 1) | seq_len(ncol(X)) == 1, drop = FALSE]
  ms <- mixed.solve(y[tr_ids], X = X, K = G[tr_ids, tr_ids])
  as.vector(G[te_ids, tr_ids] %*% solve(G[tr_ids, tr_ids] + diag(1e-6, length(tr_ids)), ms$u))
}
acc <- function(a, b) suppressWarnings(cor(a, b))
out <- list()
for (tr in TRAITS) {
  d <- ph[trait == tr & is.finite(y_c) & cluster %in% c("C1", "C2")][order(geno, cycle == "LC")][!duplicated(geno)]
  y <- setNames(d$y_c, d$geno)
  X1 <- cbind(1, as.numeric(d$cycle == "LC")); rownames(X1) <- d$geno
  X2 <- cbind(X1, as.numeric(d$cluster == "C2")); rownames(X2) <- d$geno
  ids <- split(d$geno, d$cluster)
  for (tgt in c("C1", "C2")) {
    T_ids <- ids[[tgt]]; O_ids <- ids[[setdiff(c("C1", "C2"), tgt)]]
    for (r in seq_len(NREP)) {
      f <- sample(rep(1:K, length.out = length(T_ids)))
      for (k in 1:K) {
        te <- T_ids[f == k]; wi <- T_ids[f != k]
        out[[length(out) + 1]] <- data.table(trait = tr, target = tgt, rep = r, fold = k, n_test = length(te), n_train = length(wi),
          within_full = acc(pred(wi, te, y, X1), y[te]),
          pooled      = acc(pred(c(wi, O_ids), te, y, X1), y[te]),
          pooled_sub  = acc(pred(c(wi, O_ids), te, y, X2), y[te]))
      }
    }
  }
  cat(tr, "done\n")
}
fo <- rbindlist(out); fwrite(fo, file.path(OUT, "pooled_vs_within_matched_folds.tsv"), sep = "\t")
nb <- function(d, nte, ntr) { J <- length(d); m <- mean(d); v <- (1 / J + nte / ntr) * var(d)
  tt <- m / sqrt(v); c(mean = m, lo = m - qt(.975, J - 1) * sqrt(v), hi = m + qt(.975, J - 1) * sqrt(v), p = 2 * pt(-abs(tt), J - 1)) }
res <- rbindlist(lapply(c("pooled", "pooled_sub"), function(arm) fo[, {
  dd <- get(arm) - within_full; ok <- is.finite(dd); z <- nb(dd[ok], mean(n_test), mean(n_train))
  .(arm = arm, within_full = mean(within_full, na.rm = TRUE), arm_acc = mean(get(arm), na.rm = TRUE), J = sum(ok),
    d = z[["mean"]], lo = z[["lo"]], hi = z[["hi"]], p = z[["p"]]) }, by = .(trait, target)]))
res[, p_holm := p.adjust(p, "holm"), by = arm]
fwrite(res, file.path(OUT, "pooled_vs_within_matched.tsv"), sep = "\t")
options(width = 200); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
print(res[, .(n = .N, positive = sum(d > 0), ci_above0 = sum(lo > 0), ci_below0 = sum(hi < 0), holm05 = sum(p_holm < 0.05), mean_d = round(mean(d), 3)), by = arm])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_04.txt"))
