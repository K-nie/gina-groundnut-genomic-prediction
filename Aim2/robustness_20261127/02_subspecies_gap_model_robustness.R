# 02_subspecies_gap_model_robustness.R
# Author: Benjamin Narh-Madey
#
# Robustness of finding 2 (prediction is less accurate when trained on the
# other subspecies). Primary result: GBLUP, paired within vs cross with matched
# training size (Aim2/gs_structure_aware_20261126/01). Complementary checks on
# the same design:
#  (a) BayesB (BGLR; sparse marker-effect prior; 3,000 iterations, 1,000
#      burn-in): does a model that can concentrate on a few loci transfer better?
#  (b) RKHS with a Gaussian kernel K = exp(-D^2 / median(D^2)) on marker
#      distance (BGLR; 3,000 / 1,000): a non-additive similarity model.
#  (c) GBLUP restricted to non-admixed lines (K = 3 max Q >= 0.7), so the
#      result does not depend on admixed lines' subspecies labels.
# Traits: seed weight, pod weight, seed width, shelling %, plant height, rust,
# ELS. (a) and (b): 5 repeats x 5 folds; (c): 20 repeats x 5 folds.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP); library(BGLR) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "robustness_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); G <- gx$G; M <- gx$M
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv")); q3[, qmax := pmax(Q1, Q2, Q3)]
D2 <- as.matrix(dist(M))^2; KG <- exp(-D2 / median(D2[upper.tri(D2)]))
tmp <- file.path(OUT, "bglr_tmp_02"); dir.create(tmp, showWarnings = FALSE)
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "SW_mm", "SHpct", "PHM_cm", "RS_SV", "ELS_SV")
pred <- function(model, tr, te, y) {
  if (model == "GBLUP") { ms <- mixed.solve(y[tr], K = G[tr, tr]); return(as.vector(G[te, tr] %*% solve(G[tr, tr] + diag(1e-6, length(tr)), ms$u))) }
  yy <- y[c(tr, te)]; yy[(length(tr) + 1):length(yy)] <- NA; ids <- c(tr, te)
  ETA <- if (model == "BayesB") list(list(X = M[ids, ], model = "BayesB")) else list(list(K = KG[ids, ids], model = "RKHS"))
  f <- BGLR(y = yy, ETA = ETA, nIter = 3000, burnIn = 1000, verbose = FALSE, saveAt = file.path(tmp, paste0(sample.int(1e9, 1), "_")))
  f$yHat[(length(tr) + 1):length(yy)]
}
run <- function(model, nrep, restrict = FALSE) {
  out <- list()
  for (tr_ in TRAITS) {
    d <- ph[trait == tr_ & is.finite(y_c) & cluster %in% c("C1", "C2")][order(geno, cycle == "LC")][!duplicated(geno)]
    if (restrict) d <- d[geno %in% q3[qmax >= 0.7]$name]
    y <- setNames(d$y_c, d$geno); ids <- split(d$geno, d$cluster)
    for (tgt in c("C1", "C2")) { T_ids <- ids[[tgt]]; O_ids <- ids[[setdiff(c("C1", "C2"), tgt)]]
      for (r in seq_len(nrep)) { f <- sample(rep(1:5, length.out = length(T_ids)))
        for (k in 1:5) { te <- T_ids[f == k]; wi <- T_ids[f != k]; ntr <- min(length(wi), length(O_ids))
          out[[length(out) + 1]] <- data.table(model = if (restrict) "GBLUP_nonadmixed" else model, trait = tr_, target = tgt, rep = r, n_train = ntr,
            within = cor(pred(model, sample(wi, ntr), te, y), y[te]), cross = cor(pred(model, sample(O_ids, ntr), te, y), y[te])) } } }
    cat(model, restrict, tr_, "\n")
  }
  rbindlist(out)
}
res <- rbind(run("GBLUP", 20, restrict = TRUE), run("RKHS", 5), run("BayesB", 5))
fwrite(res, file.path(OUT, "subspecies_gap_models_folds.tsv"), sep = "\t")
pr <- res[, .(within = mean(within, na.rm = TRUE), cross = mean(cross, na.rm = TRUE), n_train = n_train[1]), by = .(model, trait, target, rep)][, d := within - cross]
s <- pr[, .(n_train = n_train[1], within = mean(within), cross = mean(cross), d = mean(d), d_lo = quantile(d, .025), d_hi = quantile(d, .975)), by = .(model, trait, target)]
prim <- fread(file.path(P, "Aim2", "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))[trait %in% TRAITS, .(trait, target, d_GBLUP_primary = d_within_cross)]
s <- merge(s, prim, by = c("trait", "target"))
fwrite(s, file.path(OUT, "subspecies_gap_models_summary.tsv"), sep = "\t")
options(width = 200); print(s[order(model, trait, target), lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(s[, .(n = .N, d_pos = sum(d > 0), mean_d = round(mean(d), 3)), by = model])
unlink(tmp, recursive = TRUE)
