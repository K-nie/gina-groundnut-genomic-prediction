# 01_semisim_cross_subspecies.R
# Author: Benjamin Narh-Madey
#
# Simulation 1: can genotype structure alone (which loci segregate in each
# subspecies, and LD phase) produce the observed loss of genomic-prediction
# accuracy across the hypogaea (C1) / fastigiata (C2) boundary?
# Semi-simulation on the REAL genotypes of the 283 phenotyped lines:
#  - causal loci: nQTL markers drawn at random from the 7,681 markers and then
#    REMOVED from the predictor set, so prediction relies on LD with the
#    remaining markers, as in real data
#  - effects: b_C1 and b_C2 drawn from a bivariate normal with correlation rho
#    (rho = 1: identical effects in both subspecies; 0.5; 0: unrelated)
#  - genetic value g_i = x_i' b_(subspecies of i); phenotype y = g + e with
#    var(e) set so that heritability = h2 within each subspecies
#  - the SAME design as Aim2/gs_structure_aware_20261126/01: 5 folds of the
#    target subspecies; 'within' trains on the other target folds subsampled
#    to n_train; 'cross' trains on n_train random lines of the other
#    subspecies; both predict the same fold; GBLUP (rrBLUP::mixed.solve) on G
#    built from the predictor markers.
# Grid: nQTL {10, 50, 200, 1000} x h2 {0.3, 0.6} x rho {1, 0.5, 0}, 20
# replicates each (new causal set and effects per replicate).
# Output: expected within, cross, and the cross/within ratio per scenario;
# the observed traits are placed against this reference in 02.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M
ph <- fread(file.path(IN, "phenotypes_long.tsv"))
cl <- unique(ph[cluster %in% c("C1", "C2"), .(geno, cluster)])[!duplicated(geno)]
M <- M[cl$geno, ]; sub <- setNames(cl$cluster, cl$geno); ids <- cl$geno
cat("lines:", length(ids), " C1:", sum(sub == "C1"), " C2:", sum(sub == "C2"), " markers:", ncol(M), "\n")
vanraden <- function(X) { p <- colMeans(X) / 2; W <- sweep(X, 2, 2 * p); tcrossprod(W) / (2 * sum(p * (1 - p))) }
predict_gblup <- function(G, y, tr, te) { ms <- mixed.solve(y[tr], K = G[tr, tr]); as.vector(G[te, tr] %*% solve(G[tr, tr] + diag(1e-6, length(tr)), ms$u)) }
grid <- CJ(nQTL = c(10, 50, 200, 1000), h2 = c(0.3, 0.6), rho = c(1, 0.5, 0))
out <- list()
for (s in seq_len(nrow(grid))) for (r in 1:20) {
  nq <- grid$nQTL[s]; h2 <- grid$h2[s]; rho <- grid$rho[s]
  q <- sample.int(ncol(M), nq); Xq <- M[, q, drop = FALSE]; Xp <- M[, -q]
  z1 <- rnorm(nq); z2 <- rho * z1 + sqrt(1 - rho^2) * rnorm(nq)
  Xc <- sweep(Xq, 2, colMeans(Xq))
  g <- ifelse(sub == "C1", as.vector(Xc %*% z1), as.vector(Xc %*% z2))
  y <- g
  for (k in c("C1", "C2")) { i <- sub == k; vg <- var(g[i]); if (vg < 1e-12) vg <- 1e-12; y[i] <- g[i] + rnorm(sum(i), 0, sqrt(vg * (1 - h2) / h2)) }
  names(y) <- ids; G <- vanraden(Xp); dimnames(G) <- list(ids, ids)
  for (tgt in c("C1", "C2")) {
    T_ids <- ids[sub == tgt]; O_ids <- ids[sub != tgt]; f <- sample(rep(1:5, length.out = length(T_ids)))
    acc <- sapply(1:5, function(k) { te <- T_ids[f == k]; wi <- T_ids[f != k]; ntr <- min(length(wi), length(O_ids))
      c(within = cor(predict_gblup(G, y, sample(wi, ntr), te), y[te]), cross = cor(predict_gblup(G, y, sample(O_ids, ntr), te), y[te])) })
    out[[length(out) + 1]] <- data.table(grid[s], rep = r, target = tgt, within = mean(acc["within", ], na.rm = TRUE), cross = mean(acc["cross", ], na.rm = TRUE))
  }
  if (r == 20) cat(sprintf("nQTL=%d h2=%.1f rho=%.1f done\n", nq, h2, rho))
}
out <- rbindlist(out); fwrite(out, file.path(OUT, "semisim_replicates.tsv"), sep = "\t")
s <- out[, .(within = mean(within), cross = mean(cross), ratio = mean(cross) / mean(within),
             gap = mean(within - cross), gap_lo = quantile(within - cross, .025), gap_hi = quantile(within - cross, .975)), by = .(nQTL, h2, rho, target)]
fwrite(s, file.path(OUT, "semisim_summary.tsv"), sep = "\t")
options(width = 200); print(s[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_01.txt"))
