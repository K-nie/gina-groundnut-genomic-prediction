# 05_qcont_valid_nulls.R
# Author: Benjamin Narh-Madey
#
# Round-3 review (M2): 04 coded subspecies as a 0/1 hard-cluster label, which
# misclassifies admixed lines. This version uses continuous K = 3 sNMF ancestry
# (Q1, Q2; Q3 dropped because Q1 + Q2 + Q3 = 1 with the intercept) as fixed
# effects. Thresholds are re-derived under both valid nulls. Otherwise
# identical to 04, same seed. Header of 04 follows.
#
# 04_qk_valid_nulls.R
# Author: Benjamin Narh-Madey
#
# Q+K version of 03 (round-2 review): adds the K = 3 subspecies (C2 vs C1)
# as a fixed effect, because every top marker is near-private to one
# subspecies and kinship alone may not absorb the subspecies mean difference.
# Otherwise identical to 03. Original header of 03 follows.
#
# Replaces the genome-wide threshold of 01_pooled_gwas.R. That script shuffled
# the raw phenotype and reused the variance components fitted on the real
# phenotype. Shuffling destroys the polygenic (kinship) covariance the
# whitening assumes, so its null max-statistic is too narrow and the
# threshold is anti-conservative.
#
# Two valid nulls, same EMMAX P3D F-test, same lines, markers and covariates:
#  (a) parametric bootstrap: y* = X b_hat + L e, e ~ N(0, I), L L' = V_hat
#      (V_hat = s2u G + s2e I from the ML null fit);
#  (b) whitened-residual permutation (Abney 2015): permute the whitened null
#      residuals, map back with V_hat^(1/2); keeps kinship covariance and does
#      not assume Gaussian errors.
# 10,000 draws each (1,000 before 14 Dec 2026). Genome-wide p = (1 + #{null max >= observed max}) / (NS + 1).
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261128)
P   <- "."
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
OUT <- file.path(P, "Aim2", "gwas_pooled_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; G <- gx$G
NS <- 10000;  # 10,000 draws (14 Dec 2026, round 8: 1,000 left suggestive calls at Monte Carlo noise)
 res <- list()
for (tr in c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")) {
  set.seed(20261128 + match(tr, c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")))  # common random numbers: same draws for a trait in all three models
  d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
  L <- d$geno; y <- d$y_c; Gs <- G[L, L]; Ms <- M[L, ]
  Ms <- Ms[, apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 })]
  qq <- as.matrix(q3[match(L, name), .(Q1, Q2)]); stopifnot(!anyNA(qq))
  X <- cbind(1, as.numeric(d$cycle == "LC"), qq)
  ms <- mixed.solve(y, X = X, K = Gs, method = "ML")
  V <- ms$Vu * Gs + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
  Wt <- t(ev$vectors) / sqrt(ev$values); Vh <- ev$vectors %*% diag(sqrt(ev$values)); Xs <- Wt %*% X
  Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs)); RM <- Q %*% (Wt %*% Ms); ss <- colSums(RM^2); dfr <- length(y) - ncol(X) - 1
  stat <- function(yy) { ry <- Q %*% (Wt %*% yy); num <- as.vector(crossprod(RM, ry))^2 / ss; Fv <- num / ((sum(ry^2) - num) / dfr); -log10(pf(Fv, 1, dfr, lower.tail = FALSE)) }
  obs <- stat(y); Xb <- as.vector(X %*% ms$beta); ew <- as.vector(Wt %*% (y - Xb))
  para <- replicate(NS, max(stat(Xb + as.vector(Vh %*% rnorm(length(y))))))
  wperm <- replicate(NS, max(stat(Xb + as.vector(Vh %*% sample(ew)))))
  pg <- function(nl) (1 + sum(nl >= max(obs))) / (NS + 1)
  res[[tr]] <- data.table(trait = tr, n = length(y), m = ncol(Ms), top_marker = colnames(Ms)[which.max(obs)], obs_max = max(obs),
                          thr_parametric95 = quantile(para, .95), p_parametric = pg(para),
                          thr_whitened_perm95 = quantile(wperm, .95), p_whitened_perm = pg(wperm))
  print(res[[tr]])
}
r <- rbindlist(res)
r[, `:=`(p_parametric_x5 = pmin(1, 5 * p_parametric), p_whitened_perm_x5 = pmin(1, 5 * p_whitened_perm))]
fwrite(r, file.path(OUT, "qcont_valid_null_thresholds.tsv"), sep = "\t")
options(width = 200); print(r[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_05.txt"))
