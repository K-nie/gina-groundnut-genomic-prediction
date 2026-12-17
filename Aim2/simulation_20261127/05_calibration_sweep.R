# 05_calibration_sweep.R
# Author: Benjamin Narh-Madey
#
# 04 gave founder predictive ability at N_train = 143 of 0.49-0.50 against the
# observed 0.32 (fastigiata seed weight), i.e. GS was still too easy with
# nQTL = 50. This sweep finds the number of causal panel markers that
# reproduces 0.32 under the same variance model (H2 0.98, genomic h2 0.46;
# the 'other genetic' component behaves the same for this check in both
# scenarios because the founders are phenotyped once).
# 10 replicates per setting; 5-fold CV, N_train = 143 per fold.
# Part 2 (after nQTL proved irrelevant: 0.48-0.52 for 50-3,000): sweep the
# marker-captured genomic h2 at nQTL = 50, holding entry-mean H2 at 0.98.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP); library(parallel) })
RNGkind("L'Ecuyer-CMRG"); set.seed(20261130)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
gf  <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(gf$genotfinal), marker)]
keep <- !is.na(map$chr) & !grepl("scaffold", map$chr); Gm <- gf$genotfinal[, keep]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(gf$accessions, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max); bad <- grepl("Preco|12CS", gf$accessions)
fix_inbred <- function(X) { X[is.na(X)] <- 2 * rbinom(sum(is.na(X)), 1, 0.5); h <- X == 1; X[h] <- 2 * rbinom(sum(h), 1, 0.5); X / 2 }
F2 <- fix_inbred(Gm[cl == 2 & !bad, ]); p2 <- colMeans(F2); F2 <- F2[, p2 > 0.02 & p2 < 0.98]
H2 <- 0.98
one <- function(nq, h2m = 0.46) { Tot <- 1 / h2m; Ve <- (1 - H2) * Tot; Vo <- Tot - 1 - Ve; qtl <- sample.int(ncol(F2), nq); snp <- setdiff(seq_len(ncol(F2)), qtl); b <- rnorm(nq)
  a <- as.vector(F2[, qtl, drop = FALSE] %*% b); a <- (a - mean(a)) / sd(a)
  y <- a + rnorm(nrow(F2), 0, sqrt(Vo)) + rnorm(nrow(F2), 0, sqrt(Ve)); f <- sample(rep(1:5, length.out = nrow(F2)))
  mean(sapply(1:5, function(k) { te <- which(f == k); tr <- sample(which(f != k), 143); ms <- mixed.solve(y[tr], Z = F2[tr, snp]); cor(as.vector(F2[te, snp] %*% ms$u), y[te]) })) }
grid <- CJ(nQTL = c(50, 200, 1000, 3000), rep = 1:10)
grid[, PA143 := unlist(mclapply(nQTL, one, mc.cores = 8))]
s <- grid[, .(PA143 = mean(PA143), lo = min(PA143), hi = max(PA143), observed = 0.32), by = nQTL]
fwrite(s, file.path(OUT, "calibration_sweep_nQTL.tsv"), sep = "\t"); print(s)
g2 <- CJ(h2m = c(0.10, 0.15, 0.20, 0.25, 0.30), rep = 1:10)
g2[, PA143 := unlist(mclapply(seq_len(.N), function(i) one(50, h2m[i]), mc.cores = 8))]
s2 <- g2[, .(PA143 = mean(PA143), lo = min(PA143), hi = max(PA143), observed = 0.32), by = h2m]
fwrite(s2, file.path(OUT, "calibration_sweep_h2.tsv"), sep = "\t"); print(s2)
