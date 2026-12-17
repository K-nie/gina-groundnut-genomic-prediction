# 03_gwas_robustness.R
# Author: Benjamin Narh-Madey
#
# Robustness of finding 3 (candidate loci from the pooled EMMAX scan,
# Aim2/gwas_pooled_20261126). For each candidate marker:
#  (a) LOCO kinship: G rebuilt from markers on all OTHER chromosomes, so the
#      tested marker's own chromosome cannot absorb its signal (proximal
#      contamination); -log10 p for the candidate under LOCO.
#  (b) cycle-split replication: EMMAX within SC only and within LC only;
#      direction and nominal p of the candidate in each.
#  (c) subsampling stability: 200 random 80% subsamples of lines; share of
#      subsamples in which a marker within +/- 1 Mb of the candidate is the
#      genome-wide top marker, and share in which the candidate itself has
#      -log10 p >= 3.
#  (d) phenotype transformation: rank-based inverse-normal y_c, and raw
#      genotype BLUE with cycle as covariate (no within-cycle scaling).
# Test: EMMAX-type P3D F-test as in the primary scan (kinship only; BIC chose
# 0 PCs for every trait).
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "robustness_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; map <- gx$map; G <- gx$G
# Loci = top marker per trait in the primary model (Q+K, continuous ancestry;
# gwas_pooled_20261126/qcont_scan_all_markers.tsv) and in the kinship-only scan
# (emmax_pooled_all.tsv); data-driven since the post-cleaning re-run (26 Nov 2026).
.qs <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "qcont_scan_all_markers.tsv"))
.ek <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "emmax_pooled_all.tsv"))
.pcol <- intersect(c("neglog10p", "nlogp", "log10p", "mlog10p"), names(.ek))[1]
loci <- unique(rbind(.qs[, .SD[which.max(nlogp)], by = trait][, .(marker, trait, source = "EMMAX Q+K (ancestry)")],
                     .ek[, .SD[which.max(get(.pcol))], by = trait][, .(marker, trait, source = "EMMAX K")]), by = c("marker", "trait"))
vanraden <- function(X) { p <- colMeans(X) / 2; W <- sweep(X, 2, 2 * p); tcrossprod(W) / (2 * sum(p * (1 - p))) }
emmax <- function(y, X, K, Ms) {
  ms <- mixed.solve(y, X = X, K = K, method = "ML"); V <- ms$Vu * K + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
  Wt <- t(ev$vectors) / sqrt(pmax(ev$values, 1e-10)); ys <- Wt %*% y; Xs <- Wt %*% X; Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs))
  RM <- Q %*% (Wt %*% Ms); ry <- Q %*% ys; ss <- colSums(RM^2); num <- as.vector(crossprod(RM, ry))^2 / ss; dfr <- length(y) - ncol(X) - 1
  Fv <- num / ((sum(ry^2) - num) / dfr); setNames(-log10(pf(Fv, 1, dfr, lower.tail = FALSE)), colnames(Ms))
}
getd <- function(tr) ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
inv_norm <- function(x) qnorm((rank(x) - 0.5) / length(x))
out <- list()
for (i in seq_len(nrow(loci))) {
  mk <- loci$marker[i]; tr <- loci$trait[i]; d <- getd(tr); L <- d$geno; cyc <- as.numeric(d$cycle == "LC"); X <- cbind(1, cyc)
  chr <- map[marker == mk]$chr
  prim <- emmax(d$y_c, X, G[L, L], M[L, mk, drop = FALSE])
  Gloco <- vanraden(M[L, map$chr != chr]); loco <- emmax(d$y_c, X, Gloco, M[L, mk, drop = FALSE])
  rep_c <- sapply(c("SC", "LC"), function(cc) { j <- d$cycle == cc; Lj <- L[j]; if (sd(M[Lj, mk]) == 0) return(c(NA, NA))
    p <- emmax(d$y_c[j], matrix(1, sum(j)), G[Lj, Lj], M[Lj, mk, drop = FALSE])
    b <- coef(lm(d$y_c[j] ~ M[Lj, mk]))[2]; c(p, sign(b)) })
  b_all <- sign(coef(lm(d$y_c ~ M[L, mk] + cyc))[2])
  inn <- emmax(inv_norm(d$y_c), X, G[L, L], M[L, mk, drop = FALSE])
  raw <- emmax(d$y, X, G[L, L], M[L, mk, drop = FALSE])
  mp <- map[match(colnames(M), marker)]; same <- mp$chr == chr & abs(mp$pos - map[marker == mk]$pos) <= 1e6
  sub <- replicate(200, { k <- sample.int(length(L), round(0.8 * length(L))); Lk <- L[k]
    pv <- emmax(d$y_c[k], X[k, , drop = FALSE], G[Lk, Lk], M[Lk, ]); c(top_in_window = same[which.max(pv)], cand_ge3 = pv[[mk]] >= 3) })
  out[[i]] <- data.table(loci[i], chr = chr, nlogp_primary = prim, nlogp_LOCO = loco,
    nlogp_SC = rep_c[1, "SC"], dir_SC_matches = rep_c[2, "SC"] == b_all, nlogp_LC = rep_c[1, "LC"], dir_LC_matches = rep_c[2, "LC"] == b_all,
    nlogp_invnorm = inn, nlogp_rawBLUE = raw, subsample_top_within_1Mb = mean(sub[1, ]), subsample_cand_nlogp_ge3 = mean(sub[2, ]))
  cat(mk, tr, "done\n")
}
out <- rbindlist(out); fwrite(out, file.path(OUT, "gwas_robustness.tsv"), sep = "\t")
options(width = 220); print(out[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
