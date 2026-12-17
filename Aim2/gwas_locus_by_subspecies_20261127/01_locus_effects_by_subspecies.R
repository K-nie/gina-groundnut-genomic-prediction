# 01_locus_effects_by_subspecies.R
# Author: Benjamin Narh-Madey
#
# Analysis 2 (links H1 and H3): for each candidate locus from the pooled GWAS
# (Aim2/gwas_pooled_20261126), how common is it, and how large is its effect,
# in each subspecies? A locus that segregates in only one subspecies, or whose
# effect differs between them, cannot be learnt by a model trained on the other.
#  - allele frequency of the trait-increasing allele (sign of the pooled EMMAX
#    effect) in C1, C2 and C3 using all 1,049 genotyped lines
#  - effect within C1, within C2 and pooled: y_c ~ cycle + marker + g, g ~ N(0,
#    s2g G_sub), by rrBLUP::mixed.solve (REML) with SE of the marker effect
#  - heterogeneity: z = (b_C1 - b_C2) / sqrt(se_C1^2 + se_C2^2)
#  - variance explained within subspecies = 2 p q b^2 / var(y_c)
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
P   <- "."
OUT <- file.path(P, "Aim2", "gwas_locus_by_subspecies_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); G <- gx$G; M <- gx$M
em <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "emmax_pooled_all.tsv"))
# Loci = top marker per trait in the primary model (Q+K, continuous ancestry;
# gwas_pooled_20261126/qcont_scan_all_markers.tsv) and in the kinship-only scan
# (emmax_pooled_all.tsv); data-driven since the post-cleaning re-run (26 Nov 2026).
.qs <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "qcont_scan_all_markers.tsv"))
.ek <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "emmax_pooled_all.tsv"))
.pcol <- intersect(c("neglog10p", "nlogp", "log10p", "mlog10p"), names(.ek))[1]
loci <- unique(rbind(.qs[, .SD[which.max(nlogp)], by = trait][, .(marker, trait, source = "EMMAX Q+K (ancestry)")],
                     .ek[, .SD[which.max(get(.pcol))], by = trait][, .(marker, trait, source = "EMMAX K")]), by = c("marker", "trait"))
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(gf$accessions, name)]
cl_all <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max)
fit <- function(d, mk) {
  if (nrow(d) < 15 || sd(M[d$geno, mk]) == 0) return(c(b = NA, se = NA, pve = NA, n = nrow(d), maf = NA))
  x <- M[d$geno, mk]; X <- cbind(1, as.numeric(d$cycle == "LC"), x); if (sd(X[, 2]) == 0) X <- X[, -2]
  ms <- mixed.solve(d$y_c, X = X, K = G[d$geno, d$geno], SE = TRUE)
  k <- ncol(X); p <- mean(x) / 2
  c(b = unname(ms$beta[k]), se = unname(ms$beta.SE[k]), pve = unname(2 * p * (1 - p) * ms$beta[k]^2 / var(d$y_c)), n = nrow(d), maf = min(p, 1 - p))
}
out <- list()
for (i in seq_len(nrow(loci))) {
  mk <- loci$marker[i]; tr <- loci$trait[i]
  d <- ph[trait == tr & is.finite(y_c) & cluster %in% c("C1", "C2")][order(geno, cycle == "LC")][!duplicated(geno)]
  b_pool <- em[trait == tr & marker == mk]$beta; inc <- if (length(b_pool) && b_pool < 0) 0 else 2   # trait-increasing allele dosage
  gcol <- gf$genotfinal[, mk]; frq <- function(k) { g <- gcol[cl_all == k]; f <- mean(g, na.rm = TRUE) / 2; if (inc == 2) f else 1 - f }
  r1 <- fit(d[cluster == "C1"], mk); r2 <- fit(d[cluster == "C2"], mk); rp <- fit(d, mk)
  out[[i]] <- data.table(loci[i], chr = em[marker == mk]$chr[1], pos = em[marker == mk]$pos[1],
    freq_inc_C1 = frq(1), freq_inc_C2 = frq(2), freq_inc_C3 = frq(3),
    b_pooled = rp["b"], se_pooled = rp["se"], b_C1 = r1["b"], se_C1 = r1["se"], n_C1 = r1["n"], pve_C1 = r1["pve"],
    b_C2 = r2["b"], se_C2 = r2["se"], n_C2 = r2["n"], pve_C2 = r2["pve"],
    z_het = (r1["b"] - r2["b"]) / sqrt(r1["se"]^2 + r2["se"]^2))
}
out <- rbindlist(out); out[, p_het := 2 * pnorm(-abs(z_het))]
fwrite(out, file.path(OUT, "locus_effects_by_subspecies.tsv"), sep = "\t")
options(width = 250); print(out[, lapply(.SD, function(z) if (is.numeric(z)) signif(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
