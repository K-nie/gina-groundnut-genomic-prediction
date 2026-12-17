# 06_gls_power.R
# Author: Benjamin Narh-Madey
#
# Round-3 review (math-stats M3): the earlier power figure (~8.7% PVE for 80%
# power) used the OLS non-centrality n * PVE / (1 - PVE), ignoring what the
# kinship covariance and the subspecies term absorb. Here the non-centrality is
# computed for the actual EMMAX/P3D GLS test used in 04/05:
#   NCP_m = b^2 * x_m' W' Q W x_m            (W = V^-1/2, Q projects out X)
# Required PVE for 80% power at the higher of the trait's two Q+K thresholds
# (round-5 fix). On the background scale (var(y) = sample variance of y_c):
#   PVE_bg = NCP_80 * var(x_m) / (var(y) * x_m' W' Q W x_m)
# reported as the share of total variance, PVE = PVE_bg / (1 + PVE_bg) (round 5).
# NCP_80 is the noncentrality giving 80% power for the F(1, n - p - 1) test the
# scans use (round 7; rounds 5-6 used a 1-df chi-square approximation).
# Reported per trait as the median and 10-90% range over markers, for the
# hard-label (04) and continuous-ancestry (05) Q+K models.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
P   <- "."
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126"); OUT <- file.path(P, "Aim2", "gwas_pooled_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; G <- gx$G
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))
thr <- list(hard = fread(file.path(OUT, "qk_valid_null_thresholds.tsv")), continuous = fread(file.path(OUT, "qcont_valid_null_thresholds.tsv")))
res <- list()
for (tr in c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")) for (cod in names(thr)) {
  d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
  L <- d$geno; y <- d$y_c; Gs <- G[L, L]; Ms <- M[L, ]
  Ms <- Ms[, apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 })]
  X <- if (cod == "hard") cbind(1, as.numeric(d$cycle == "LC"), as.numeric(d$cluster == "C2")) else
    cbind(1, as.numeric(d$cycle == "LC"), as.matrix(q3[match(L, name), .(Q1, Q2)]))
  ms <- mixed.solve(y, X = X, K = Gs, method = "ML")
  V <- ms$Vu * Gs + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
  Wt <- t(ev$vectors) / sqrt(ev$values); Xs <- Wt %*% X
  Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs)); ss <- colSums((Q %*% (Wt %*% Ms))^2)
  # round-5 fix (math-stats m6): the inference rule needs BOTH nulls, so power is at the higher threshold
  t80 <- thr[[cod]][trait == tr, max(thr_parametric95, thr_whitened_perm95)]
  # round-7 fix (math-stats m1): the scans (03/04/05/07) test F(1, n - p - 1), so power uses the noncentral F, not chi-square
  dfr <- length(y) - ncol(X) - 1
  a <- 10^-t80; ncp80 <- uniroot(function(n) pf(qf(1 - a, 1, dfr), 1, dfr, ncp = n, lower.tail = FALSE) - 0.8, c(1, 200))$root
  pve_bg <- ncp80 * apply(Ms, 2, var) / (var(y) * ss)   # b^2 var(x) / background var(y)
  pve <- pve_bg / (1 + pve_bg)                           # share of TOTAL variance, same scale as the OLS figure (round-5 fix)
  res[[length(res) + 1]] <- data.table(trait = tr, coding = cod, n = length(y), threshold = t80, ncp80 = ncp80,
    pve_req_median = median(pve), pve_req_q10 = quantile(pve, .1), pve_req_q90 = quantile(pve, .9),
    pve_req_OLS = ncp80 / (length(y) + ncp80))
}
r <- rbindlist(res); fwrite(r, file.path(OUT, "gls_power.tsv"), sep = "\t")
print(r[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_06.txt"))
