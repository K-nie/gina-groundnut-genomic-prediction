# 01_multitrait_seedweight_and_disease_rg.R
# Author: Benjamin Narh-Madey
#
# Analysis 6: can cheap season-1 measurements stand in for season-2 seed and
#   pod weight? Hundred-seed and hundred-pod weight were scored only in S2.
#   Secondary traits scored in S1 on single plants: seed length (SL_mm), seed
#   width (SW_mm), plant seed weight (PlantSeedWgt). Focal trait masked for the
#   test fold; three predictors are compared on the same folds:
#     ST    single-trait GBLUP (focal only; test lines have no records)
#     MT    multi-trait GBLUP (BGLR::Multitrait, UN genetic and residual
#           covariance); test lines keep their S1 secondary records (CV2-type)
#     PHEN  phenotype-only: linear regression of the focal trait on the three
#           S1 secondary traits, fitted on the training lines
#   5 folds x 3 repeats; accuracy = r(prediction, observed y_c) in the fold.
# Analysis 7: genetic correlations among ELS, LLS, rust severity and
#   hundred-seed weight (BGLR::Multitrait, 4 traits, 20,000 iterations,
#   5,000 burn-in, thin 10), with 95% posterior intervals; phenotypic
#   correlations for comparison.
# All phenotypes are y_c (standardised within cycle), pooled over cycles; one
# record per genotype.
suppressPackageStartupMessages({ library(data.table); library(BGLR); library(rrBLUP) })
set.seed(20261127)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_multitrait_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
tmp <- file.path(OUT, "bglr_tmp"); dir.create(tmp, showWarnings = FALSE)
br <- fread(file.path(P, "Aim2", "accession_bridge_corrected_20261126", "accession_bridge_corrected.tsv"))[geno_name_corrected != ""]
b1 <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_blues.tsv"))
b1[, `:=`(season = substr(env, 1, 2), cycle = substr(env, 4, 5))]
b1 <- merge(b1[season == "S1"], br[, .(cycle, treatment = T_code, geno = geno_name_corrected)], by = c("cycle", "treatment"))
b1[, z := (BLUE - mean(BLUE)) / sd(BLUE), by = .(env, trait)]
s1 <- dcast(b1[trait %in% c("SL_mm", "SW_mm", "PlantSeedWgt")][order(geno, cycle == "LC")][, .SD[1], by = .(geno, trait)], geno ~ trait, value.var = "z")
setnames(s1, c("SL_mm", "SW_mm", "PlantSeedWgt"), c("S1_SL", "S1_SW", "S1_PlantSeedWgt"))

mt_pred <- function(Y, K, tag, nIter = 6000, burnIn = 1500) {
  f <- Multitrait(y = Y, ETA = list(list(K = K, model = "RKHS", Cov = list(type = "UN"))), nIter = nIter, burnIn = burnIn, thin = 10,
                  saveAt = file.path(tmp, paste0(tag, "_")), verbose = FALSE)
  f$ETAHat + matrix(f$mu, nrow(Y), ncol(Y), byrow = TRUE)
}
st_pred <- function(y, ids, tr, te) { ms <- mixed.solve(y[tr], K = G[ids[tr], ids[tr]]); as.vector(G[ids[te], ids[tr]] %*% solve(G[ids[tr], ids[tr]] + diag(1e-6, length(tr)), ms$u)) + ms$beta }

## Analysis 6 --------------------------------------------------------------------
a6 <- list()
for (foc in c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")) {
  d <- ph[trait == foc & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno), .(geno, focal = y_c)]
  d <- merge(d, s1, by = "geno"); d <- d[complete.cases(d)]
  ids <- d$geno; K <- G[ids, ids]
  for (r in 1:3) { f <- sample(rep(1:5, length.out = nrow(d)))
    for (k in 1:5) { te <- which(f == k); tr <- which(f != k)
      Y <- as.matrix(d[, .(focal, S1_SL, S1_SW, S1_PlantSeedWgt)]); Y[te, 1] <- NA
      pm <- mt_pred(Y, K, paste(foc, r, k, sep = "_"))[te, 1]
      ps <- st_pred(d$focal, ids, tr, te)
      lmf <- lm(focal ~ S1_SL + S1_SW + S1_PlantSeedWgt, data = d[tr]); pp <- predict(lmf, d[te])
      a6[[length(a6) + 1]] <- data.table(focal = foc, rep = r, fold = k, n = nrow(d), ST = cor(ps, d$focal[te]), MT = cor(pm, d$focal[te]), PHEN = cor(pp, d$focal[te]))
    } }
  cat(foc, "done\n")
}
a6 <- rbindlist(a6); fwrite(a6, file.path(OUT, "mt_seedweight_cv_folds.tsv"), sep = "\t")
a6r <- a6[, .(ST = mean(ST), MT = mean(MT), PHEN = mean(PHEN)), by = .(focal, rep, n)]
a6s <- a6r[, .(n = n[1], ST = mean(ST), MT = mean(MT), PHEN = mean(PHEN), MT_minus_ST = mean(MT - ST),
               MT_minus_ST_min = min(MT - ST), MT_minus_ST_max = max(MT - ST)), by = focal]
fwrite(a6s, file.path(OUT, "mt_seedweight_cv_summary.tsv"), sep = "\t")
print(a6s)

## Analysis 7 --------------------------------------------------------------------
TR7 <- c("ELS_SV", "LLS_SV", "RS_SV", "Hundred_SeedWgt_g")
w <- dcast(ph[trait %in% TR7][order(geno, cycle == "LC")][, .SD[1], by = .(geno, trait)], geno ~ trait, value.var = "y_c")
Y <- as.matrix(w[, ..TR7]); K <- G[w$geno, w$geno]
f <- Multitrait(y = Y, ETA = list(list(K = K, model = "RKHS", Cov = list(type = "UN"))), nIter = 20000, burnIn = 5000, thin = 10,
                saveAt = file.path(tmp, "rg7_"), verbose = FALSE)
om <- as.matrix(read.table(file.path(tmp, "rg7_Omega_1.dat")))[-(1:(5000 / 10)), ]
nt <- length(TR7); idx <- matrix(0, nt, nt); idx[lower.tri(idx, diag = TRUE)] <- seq_len(ncol(om)); idx[upper.tri(idx)] <- t(idx)[upper.tri(idx)]
rg <- list()
for (i in 1:(nt - 1)) for (j in (i + 1):nt) {
  r <- om[, idx[i, j]] / sqrt(om[, idx[i, i]] * om[, idx[j, j]])
  rg[[length(rg) + 1]] <- data.table(trait1 = TR7[i], trait2 = TR7[j], r_g = mean(r), lo = quantile(r, .025), hi = quantile(r, .975),
                                     r_p = cor(Y[, i], Y[, j], use = "pairwise.complete.obs"), n_pairs = sum(complete.cases(Y[, c(i, j)])))
}
h2 <- sapply(1:nt, function(i) mean(om[, idx[i, i]]))
rg <- rbindlist(rg); fwrite(rg, file.path(OUT, "disease_seedweight_genetic_correlations.tsv"), sep = "\t")
fwrite(data.table(trait = TR7, genetic_var_posterior_mean = h2), file.path(OUT, "multitrait_genetic_variances.tsv"), sep = "\t")
options(width = 200); print(rg[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
unlink(tmp, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
