# 01_structure_aware_gs.R
# Author: Benjamin Narh-Madey
#
# Question (H1): does the hypogaea / fastigiata boundary limit genomic
# prediction? Specifically, is a GBLUP model trained on the other subspecies
# less accurate than one trained within the target subspecies, at the same
# training-set size and on the same test lines?
#
# Inputs: Aim2/analysis_inputs_20261126 (283 lines; y_c = trait standardised
# within cycle; VanRaden G). Subspecies = K = 3 sNMF cluster (C1 hypogaea,
# C2 fastigiata); no C3 (Precol) line is phenotyped. SC and LC are pooled with
# cycle as a fixed effect, giving ~98 C1 and ~186 C2 lines.
#
# GBLUP: rrBLUP::mixed.solve(y, X = [1, cycle], K = G_train); test-line GEBVs
# from the joint G (train + test) via the BLUP of the test lines given the
# training lines (kinship-based prediction, g_test = G_tr' G_rr^-1 u_train).
#
# Schemes (20 repeats x 5 folds, folds drawn within the target subspecies):
#   within   : train on the other folds of the target subspecies
#   cross    : train on a random sample of the other subspecies, same size as
#              'within'
#   pooled   : train on the other target folds + all lines of the other
#              subspecies
# The three schemes predict the SAME test fold, so differences are paired.
# Accuracy = Pearson r(GEBV, y_c) in the test fold; per repeat, the mean over
# folds; 95% interval = 2.5/97.5 percentiles over repeats. A paired difference
# (within - cross) whose repeat-interval excludes 0 is taken as evidence that
# the subspecies boundary limits prediction.
# Also: standard random 5-fold CV on the pooled panel (20 repeats).
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_structure_aware_20261126")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
NREP <- 20; K <- 5

predict_gblup <- function(tr_ids, te_ids, y, cyc) {
  yt <- y[tr_ids]; X <- cbind(1, cyc[tr_ids])
  ms <- mixed.solve(yt, X = X, K = G[tr_ids, tr_ids])
  Grr <- G[tr_ids, tr_ids] + diag(1e-6, length(tr_ids))
  as.vector(G[te_ids, tr_ids] %*% solve(Grr, ms$u))
}
acc <- function(a, b) suppressWarnings(cor(a, b))

all_out <- list(); rcv_out <- list()
for (tr in TRAITS) {
  d <- ph[trait == tr & is.finite(y_c) & cluster %in% c("C1", "C2")][order(geno, cycle == "LC")][!duplicated(geno)]
  y <- setNames(d$y_c, d$geno); cyc <- setNames(as.numeric(d$cycle == "LC"), d$geno)
  ids <- split(d$geno, d$cluster)
  for (tgt in c("C1", "C2")) {
    oth <- setdiff(c("C1", "C2"), tgt); T_ids <- ids[[tgt]]; O_ids <- ids[[oth]]
    for (r in seq_len(NREP)) {
      f <- sample(rep(1:K, length.out = length(T_ids)))
      for (k in 1:K) {
        te <- T_ids[f == k]; wi <- T_ids[f != k]
        ntr <- min(length(wi), length(O_ids))
        wi_m <- sample(wi, ntr); cr <- sample(O_ids, ntr)
        all_out[[length(all_out) + 1]] <- data.table(trait = tr, target = tgt, rep = r, fold = k, n_test = length(te), n_train = ntr,
          within = acc(predict_gblup(wi_m, te, y, cyc), y[te]),
          cross  = acc(predict_gblup(cr,   te, y, cyc), y[te]),
          pooled = acc(predict_gblup(c(wi, O_ids), te, y, cyc), y[te]))
      }
    }
  }
  allid <- d$geno
  for (r in seq_len(NREP)) {
    f <- sample(rep(1:K, length.out = length(allid)))
    rr <- sapply(1:K, function(k) acc(predict_gblup(allid[f != k], allid[f == k], y, cyc), y[allid[f == k]]))
    rcv_out[[length(rcv_out) + 1]] <- data.table(trait = tr, rep = r, n = length(allid), r_random_cv = mean(rr, na.rm = TRUE))
  }
  cat(tr, "done\n")
}
fo <- rbindlist(all_out); rcv <- rbindlist(rcv_out)
fwrite(fo, file.path(OUT, "structure_aware_cv_folds.tsv"), sep = "\t")
fwrite(rcv, file.path(OUT, "random_cv_pooled_repeats.tsv"), sep = "\t")
per_rep <- fo[, .(within = mean(within, na.rm = TRUE), cross = mean(cross, na.rm = TRUE), pooled = mean(pooled, na.rm = TRUE),
                  n_train = round(mean(n_train)), n_test = round(mean(n_test))), by = .(trait, target, rep)]
per_rep[, `:=`(d_within_cross = within - cross, d_pooled_within = pooled - within)]
q <- function(x, p) quantile(x, p, na.rm = TRUE)
summ <- per_rep[, .(n_train = n_train[1], n_test = n_test[1],
  within = mean(within), within_lo = q(within, .025), within_hi = q(within, .975),
  cross = mean(cross), cross_lo = q(cross, .025), cross_hi = q(cross, .975),
  pooled = mean(pooled), pooled_lo = q(pooled, .025), pooled_hi = q(pooled, .975),
  d_within_cross = mean(d_within_cross), d_wc_lo = q(d_within_cross, .025), d_wc_hi = q(d_within_cross, .975),
  d_pooled_within = mean(d_pooled_within), d_pw_lo = q(d_pooled_within, .025), d_pw_hi = q(d_pooled_within, .975)), by = .(trait, target)]
rsum <- rcv[, .(n = n[1], r_random_cv = mean(r_random_cv), lo = q(r_random_cv, .025), hi = q(r_random_cv, .975)), by = trait]
fwrite(summ, file.path(OUT, "structure_aware_cv_summary.tsv"), sep = "\t")
fwrite(rsum, file.path(OUT, "random_cv_pooled_summary.tsv"), sep = "\t")
options(width = 220)
print(summ[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(rsum[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
