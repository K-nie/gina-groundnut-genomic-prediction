# 01_pooled_gwas.R
# Author: Benjamin Narh-Madey
#
# Question (H3): which loci control seed and pod weight (and foliar disease)
# in the GINA African panel once the two maturity-cycle trials are pooled,
# and do they coincide with seed-size QTL mapped in other populations?
#
# Inputs: Aim2/analysis_inputs_20261126 (283 phenotyped lines, 7,681 markers,
# VanRaden G; phenotype y_c = trait standardised within cycle). One genotype
# was entered in both cycles; its LC record is dropped so each line appears once.
#
# Single-locus scan: EMMAX-type mixed model (P3D). Null model
# y = X b + g + e, g ~ N(0, s2g G), fitted by ML with rrBLUP::mixed.solve;
# X = intercept + cycle + k PCs of G, k in 0..5 chosen by BIC of the null
# model. Each marker is tested by an F test after GLS whitening with the null
# covariance V = s2g G + s2e I.
# Thresholds: (i) Bonferroni over tested markers, (ii) genome-wide 5% threshold
# from 1,000 phenotype permutations (max-statistic), (iii) Benjamini-Hochberg
# FDR across all markers x traits.
# Multi-locus check: GAPIT 4.1 BLINK and FarmCPU with the same covariates.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim2", "gwas_pooled_20261126")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv"))
gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))
M <- gx$M; map <- gx$map; G <- gx$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")
NPERM <- 1000
eg <- eigen(G, symmetric = TRUE); PCs <- eg$vectors[, 1:5] %*% diag(sqrt(pmax(eg$values[1:5], 0)))
rownames(PCs) <- rownames(G)

emmax <- function(y, X, Gs, Ms, nperm = 0) {
  ms <- mixed.solve(y, X = X, K = Gs, method = "ML")
  V <- ms$Vu * Gs + ms$Ve * diag(length(y)); ev <- eigen(V, symmetric = TRUE)
  Wt <- t(ev$vectors) / sqrt(ev$values)
  ys <- Wt %*% y; Xs <- Wt %*% X; Mst <- Wt %*% Ms
  Q <- diag(length(y)) - Xs %*% solve(crossprod(Xs), t(Xs))
  RM <- Q %*% Mst; ss <- colSums(RM^2); dfr <- length(y) - ncol(X) - 1
  stat <- function(yy) { ry <- Q %*% yy; num <- as.vector(crossprod(RM, ry))^2 / ss; rss <- sum(ry^2) - num; (num) / (rss / dfr) }
  Fv <- stat(ys); pv <- pf(Fv, 1, dfr, lower.tail = FALSE)
  beta <- as.vector(crossprod(RM, Q %*% ys)) / ss
  mx <- if (nperm > 0) replicate(nperm, max(-log10(pf(stat(Wt %*% sample(y)), 1, dfr, lower.tail = FALSE)))) else NA
  list(p = pv, beta = beta, LL = ms$LL, h2 = ms$Vu / (ms$Vu + ms$Ve), permmax = mx)
}

res <- list(); summ <- list()
for (tr in TRAITS) {
  d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
  lines <- d$geno; y <- d$y_c; Gs <- G[lines, lines]; Ms <- M[lines, ]
  Ms <- Ms[, apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 })]
  cyc <- as.numeric(d$cycle == "LC")
  bic <- sapply(0:5, function(k) { X <- cbind(1, cyc, if (k) PCs[lines, 1:k, drop = FALSE]); ms <- mixed.solve(y, X = X, K = Gs, method = "ML"); -2 * ms$LL + (ncol(X) + 2) * log(length(y)) })
  k <- which.min(bic) - 1
  X <- cbind(1, cyc, if (k) PCs[lines, 1:k, drop = FALSE])
  e <- emmax(y, X, Gs, Ms, nperm = NPERM)
  mp <- map[match(colnames(Ms), marker)]
  r <- data.table(trait = tr, marker = colnames(Ms), chr = mp$chr, pos = mp$pos,
                  MAF = apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) }),
                  beta = e$beta, p = e$p, nlogp = -log10(e$p))
  chi <- qchisq(e$p, 1, lower.tail = FALSE); lam <- median(chi) / qchisq(0.5, 1)
  thr_perm <- quantile(e$permmax, 0.95)
  summ[[tr]] <- data.table(trait = tr, n = length(y), n_LC = sum(cyc), n_markers = ncol(Ms), PCs_BIC = k,
                           h2_snp = e$h2, lambda_GC = lam, bonferroni = -log10(0.05 / ncol(Ms)),
                           perm95 = thr_perm, top_marker = r[which.max(nlogp)]$marker, top_chr = r[which.max(nlogp)]$chr,
                           top_pos = r[which.max(nlogp)]$pos, top_nlogp = max(r$nlogp),
                           genomewide_perm_p = (1 + sum(e$permmax >= max(r$nlogp))) / (NPERM + 1))
  res[[tr]] <- r
  cat(sprintf("%s n=%d PCs=%d lambda=%.2f top %s %.2f perm95 %.2f\n", tr, length(y), k, lam, r[which.max(nlogp)]$marker, max(r$nlogp), thr_perm))
}
res <- rbindlist(res); summ <- rbindlist(summ)
res[, q_BH_all := p.adjust(p, "BH")]
fwrite(res, file.path(OUT, "emmax_pooled_all.tsv"), sep = "\t")
fwrite(summ, file.path(OUT, "emmax_pooled_summary.tsv"), sep = "\t")
fwrite(res[nlogp >= 4 | q_BH_all < 0.1][order(trait, -nlogp)], file.path(OUT, "emmax_pooled_top.tsv"), sep = "\t")

## GAPIT BLINK / FarmCPU ---------------------------------------------------------
gapit_ok <- requireNamespace("GAPIT", quietly = TRUE)
if (gapit_ok) {
  suppressPackageStartupMessages(library(GAPIT))
  chr_num <- function(ch) { s <- sub("^Ara(du|ip)\\.", "", ch); as.integer(sub("^[AB]", "", s)) + ifelse(substr(s, 1, 1) == "B", 10L, 0L) }
  gres <- list(); owd <- getwd()
  for (tr in TRAITS) {
    d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
    lines <- d$geno; Ms <- M[lines, ]; keepm <- apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 }); Ms <- Ms[, keepm]
    mp <- map[match(colnames(Ms), marker)]
    GD <- data.frame(taxa = lines, Ms, check.names = FALSE)
    GM <- data.frame(SNP = colnames(Ms), Chromosome = chr_num(mp$chr), Position = mp$pos)
    Y  <- data.frame(taxa = lines, y = d$y_c)
    CV <- data.frame(taxa = lines, cycle = as.numeric(d$cycle == "LC"))
    k  <- summ[trait == tr]$PCs_BIC
    for (mdl in c("BLINK", "FarmCPU")) {
      wd <- file.path(OUT, "gapit", paste(tr, mdl, sep = "_")); dir.create(wd, recursive = TRUE, showWarnings = FALSE); setwd(wd)
      g <- tryCatch(GAPIT(Y = Y, GD = GD, GM = GM, CV = CV, PCA.total = k, model = mdl, file.output = FALSE),
                    error = function(e) { cat("GAPIT error", tr, mdl, conditionMessage(e), "\n"); NULL })
      setwd(owd)
      if (!is.null(g) && !is.null(g$GWAS)) {
        gw <- as.data.table(g$GWAS); pcol <- grep("^P\\.value$", names(gw), value = TRUE)[1]
        gres[[paste(tr, mdl)]] <- gw[, .(trait = tr, model = mdl, marker = SNP, chr_num = Chromosome, pos = Position, p = get(pcol))]
      }
    }
  }
  if (length(gres)) {
    gres <- rbindlist(gres, fill = TRUE); gres[, nlogp := -log10(p)]
    fwrite(gres, file.path(OUT, "gapit_blink_farmcpu_all.tsv"), sep = "\t")
    top <- gres[, .SD[order(-nlogp)][1:3], by = .(trait, model)]
    fwrite(top, file.path(OUT, "gapit_top3.tsv"), sep = "\t"); print(top)
  }
}
print(summ)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
