# 01_drop_oneseason_lines.R
# Author: Benjamin Narh-Madey
#
# Review round 8 sensitivity check. Ten lines have disease scores from season 1
# only (their entries were unscored on every season-2 plot). Season 2 carries
# almost no genetic variance for rust and for long-cycle ELS, so the
# season-adjusted mean puts these ten lines on a larger genetic scale than the
# two-season lines. This script drops them, re-standardises each disease trait
# within cycle, and repeats the pooled EMMAX P3D scan under the three subspecies
# codings used in the paper (none, K = 3 cluster label, continuous ancestry
# Q1 + Q2), each with both valid nulls (parametric bootstrap and whitened-residual
# permutation, 1,000 draws, as in Aim2/gwas_pooled_20261126/03-05).
# Run from this folder: Rscript 01_drop_oneseason_lines.R
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261214)
P   <- normalizePath(file.path("..", ".."))
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))
gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; G <- gx$G
dis  <- unique(ph[trait %in% c("ELS_SV", "LLS_SV", "RS_SV") & is.finite(y_c), geno])
s2   <- unique(ph[trait == "Hundred_SeedWgt_g" & is.finite(y_c), geno])   # scored in S2 only
drop <- setdiff(dis, s2); cat("one-season disease lines dropped:", length(drop), "\n"); print(drop)
stopifnot(length(drop) == 10)
NS <- 1000; res <- list()
for (tr in c("ELS_SV", "LLS_SV", "RS_SV")) {
  d <- ph[trait == tr & is.finite(y_c) & !(geno %in% drop)]
  d[, y_c := (y - mean(y)) / sd(y), by = cycle]
  d <- d[order(geno, cycle == "LC")][!duplicated(geno)]
  L <- d$geno; y <- d$y_c; Gs <- G[L, L]; Ms <- M[L, ]
  Ms <- Ms[, apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 })]
  lc <- as.numeric(d$cycle == "LC")
  qq <- as.matrix(q3[match(L, name), .(Q1, Q2)]); stopifnot(!anyNA(qq))
  lab <- as.numeric(d$cluster == "C2")
  for (model in c("K", "Q_label+K", "Q_ancestry+K")) {
    X <- switch(model, "K" = cbind(1, lc), "Q_label+K" = cbind(1, lc, lab), "Q_ancestry+K" = cbind(1, lc, qq))
    ms <- mixed.solve(y, X = X, K = Gs, method = "ML")
    V <- ms$Vu * Gs + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
    Wt <- t(ev$vectors) / sqrt(ev$values); Vh <- ev$vectors %*% diag(sqrt(ev$values)); Xs <- Wt %*% X
    Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs)); RM <- Q %*% (Wt %*% Ms); ss <- colSums(RM^2); dfr <- length(y) - ncol(X) - 1
    stat <- function(yy) { ry <- Q %*% (Wt %*% yy); num <- as.vector(crossprod(RM, ry))^2 / ss; Fv <- num / ((sum(ry^2) - num) / dfr); -log10(pf(Fv, 1, dfr, lower.tail = FALSE)) }
    obs <- stat(y); Xb <- as.vector(X %*% ms$beta); ew <- as.vector(Wt %*% (y - Xb))
    para  <- replicate(NS, max(stat(Xb + as.vector(Vh %*% rnorm(length(y))))))
    wperm <- replicate(NS, max(stat(Xb + as.vector(Vh %*% sample(ew)))))
    pg <- function(nl) (1 + sum(nl >= max(obs))) / (NS + 1)
    res[[paste(tr, model)]] <- data.table(trait = tr, model = model, n = length(y), m = ncol(Ms),
      h2_snp = ms$Vu / (ms$Vu + ms$Ve), top_marker = colnames(Ms)[which.max(obs)], obs_max = max(obs),
      thr_parametric95 = quantile(para, .95), p_parametric = pg(para),
      thr_whitened_perm95 = quantile(wperm, .95), p_whitened_perm = pg(wperm))
    print(res[[paste(tr, model)]])
  }
}
fwrite(rbindlist(res), "disease_drop_oneseason_valid_nulls.tsv", sep = "\t")
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
