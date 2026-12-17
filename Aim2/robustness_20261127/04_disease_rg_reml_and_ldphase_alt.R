# 04_disease_rg_reml_and_ldphase_alt.R
# Author: Benjamin Narh-Madey
#
# (a) Robustness of the disease genetic correlations (primary: Bayesian
#     4-trait BGLR::Multitrait, Aim2/gs_multitrait_20261127). Here: REML
#     bivariate GBLUP per trait pair (sommer::mmer, unstructured genetic and
#     residual covariance, VanRaden G), r_g = cov_g / sqrt(var_g1 var_g2) with
#     a delta-method SE (sommer::vpredict).
# (b) Robustness of LD-phase consistency (primary: C1 vs size-matched C2
#     subsets, MAF >= 0.05 in both; Aim2/gs_mechanism_20261127). Here:
#     MAF >= 0.10 in both groups, and all C1 vs all C2 lines (no subsampling),
#     plus a reference of C1 vs C1 (two random halves of C1).
suppressPackageStartupMessages({ library(data.table); library(sommer) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "robustness_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
TR <- c("ELS_SV", "LLS_SV", "RS_SV", "Hundred_SeedWgt_g")
w <- dcast(ph[trait %in% TR][order(geno, cycle == "LC")][, .SD[1], by = .(geno, trait)], geno ~ trait, value.var = "y_c")
w[, id := factor(geno, levels = rownames(G))]
pairs <- combn(TR, 2, simplify = FALSE); ra <- list()
for (pp in pairs) {
  dd <- as.data.frame(w[, c("id", pp), with = FALSE]); names(dd) <- c("id", "t1", "t2")
  m <- tryCatch(mmer(cbind(t1, t2) ~ 1, random = ~ vsr(id, Gu = G, Gtc = unsm(2)), rcov = ~ vsr(units, Gtc = unsm(2)), data = dd, verbose = FALSE, dateWarning = FALSE),
                error = function(e) { cat("err", pp, conditionMessage(e), "\n"); NULL })
  if (is.null(m)) next
  vc <- summary(m)$varcomp; nm <- rownames(vc); g <- vc$VarComp[grepl("^u:id", nm)]
  rg <- tryCatch(vpredict(m, rg ~ V2 / sqrt(V1 * V3)), error = function(e) data.frame(Estimate = g[2] / sqrt(g[1] * g[3]), SE = NA))
  ra[[length(ra) + 1]] <- data.table(trait1 = pp[1], trait2 = pp[2], rg_REML = rg$Estimate, se = rg$SE)
}
ra <- rbindlist(ra)
bay <- fread(file.path(P, "Aim2", "gs_multitrait_20261127", "disease_seedweight_genetic_correlations.tsv"))[, .(trait1, trait2, rg_Bayes = r_g, lo_Bayes = lo, hi_Bayes = hi)]
ra <- merge(ra, bay, by = c("trait1", "trait2"), all = TRUE)
fwrite(ra, file.path(OUT, "disease_rg_reml_vs_bayes.tsv"), sep = "\t"); print(ra)

gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds")); Gm <- gf$genotfinal; nm <- gf$accessions
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(Gm), marker)]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(nm, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max); ok <- !grepl("Preco|12CS", nm)
c1 <- which(cl == 1 & ok); c2 <- which(cl == 2 & ok); h <- sample(c1, floor(length(c1) / 2)); c1a <- h; c1b <- setdiff(c1, h)
maf <- function(idx) { p <- colMeans(Gm[idx, ], na.rm = TRUE) / 2; pmin(p, 1 - p) }
keep <- which(maf(c1) >= 0.10 & maf(c2) >= 0.10 & !grepl("scaffold", map$chr))
mp <- map[keep][, j := keep][order(chr, pos)]
prs <- mp[, { o <- list(); for (a in seq_len(.N)) { b <- which(pos > pos[a] & pos - pos[a] <= 2e6); if (length(b)) o[[a]] <- data.table(j1 = j[a], j2 = j[b], d = pos[b] - pos[a]) }; rbindlist(o) }, by = chr]
ldr <- function(idx) { X <- Gm[idx, ]; mapply(function(a, b) suppressWarnings(cor(X[, a], X[, b], use = "pairwise.complete.obs")), prs$j1, prs$j2) }
prs[, `:=`(rC1 = ldr(c1), rC2 = ldr(c2), rC1a = ldr(c1a), rC1b = ldr(c1b))]
prs[, bin := cut(d, c(0, 1e5, 2.5e5, 5e5, 1e6, 2e6), labels = c("0-100kb", "100-250kb", "250-500kb", "0.5-1Mb", "1-2Mb"))]
ph_alt <- prs[is.finite(rC1) & is.finite(rC2) & is.finite(rC1a) & is.finite(rC1b), .(n_pairs = .N, phase_allC1_vs_allC2 = cor(rC1, rC2), phase_C1a_vs_C1b = cor(rC1a, rC1b)), by = bin][order(bin)]
fwrite(ph_alt, file.path(OUT, "ld_phase_alt_maf010.tsv"), sep = "\t")
cat("markers MAF>=0.10 both:", length(keep), " C1:", length(c1), " C2:", length(c2), "\n"); print(ph_alt)
