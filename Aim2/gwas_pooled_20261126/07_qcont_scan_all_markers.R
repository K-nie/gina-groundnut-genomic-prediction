# 07_qcont_scan_all_markers.R
# Author: Benjamin Narh-Madey
#
# Per-marker -log10 p under the continuous-ancestry Q+K model of 05 (same
# model, lines and markers; no null draws). Feeds the Manhattan panels of
# Figure 5. Thresholds come from qcont_valid_null_thresholds.tsv.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
P   <- "."
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
OUT <- file.path(P, "Aim2", "gwas_pooled_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; G <- gx$G
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))
res <- list()
for (tr in c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")) {
  d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
  L <- d$geno; y <- d$y_c; Gs <- G[L, L]; Ms <- M[L, ]
  Ms <- Ms[, apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 })]
  qq <- as.matrix(q3[match(L, name), .(Q1, Q2)]); stopifnot(!anyNA(qq))
  X <- cbind(1, as.numeric(d$cycle == "LC"), qq)
  ms <- mixed.solve(y, X = X, K = Gs, method = "ML")
  V <- ms$Vu * Gs + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
  Wt <- t(ev$vectors) / sqrt(ev$values); Xs <- Wt %*% X
  Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs)); RM <- Q %*% (Wt %*% Ms); ss <- colSums(RM^2); dfr <- length(y) - ncol(X) - 1
  ry <- Q %*% (Wt %*% y); num <- as.vector(crossprod(RM, ry))^2 / ss; Fv <- num / ((sum(ry^2) - num) / dfr)
  res[[tr]] <- data.table(trait = tr, marker = colnames(Ms), nlogp = -log10(pf(Fv, 1, dfr, lower.tail = FALSE)))
}
r <- merge(rbindlist(res), map[, .(marker, chr, pos)], by = "marker", all.x = TRUE)
fwrite(r, file.path(OUT, "qcont_scan_all_markers.tsv"), sep = "\t")
print(r[, .(top = marker[which.max(nlogp)], max = max(nlogp), n = .N), by = trait])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_07.txt"))
