# 01_two_season_mixed_models.R
# Author: Benjamin Narh-Madey
#
# Question (H2): does season-to-season variation swamp genotype for the
# agronomic traits of the GINA panel trialled in Ghana?
#
# Design: two seasons (S1, S2) = two environments; in each, a short-cycle
# (SC, 192 entries) and a long-cycle (LC, 108 entries) trial; alpha-lattice,
# 3 replicates, incomplete blocks within replicates. SC and LC share one
# genotype, so every model is fitted within a cycle.
#
# Models (lme4, REML):
#  (a) single trial, genotype random   y ~ 1 + (1|G) + (1|rep) + (1|rep:block)
#      -> sigma2_G, Cullis H2 from the full PEV matrix of the genotype BLUPs
#  (b) single trial, genotype fixed    y ~ G + (1|rep) + (1|rep:block)
#      -> genotype BLUE and SE (emmeans)
#  (c) two seasons, genotype random    y ~ season + (1|G) + (1|G:season)
#                                          + (1|season:rep) + (1|season:rep:block)
#      -> sigma2_G, sigma2_GxS, sigma2_e, across-season Cullis H2,
#         type-B genetic correlation r_B = s2G / (s2G + s2GxS)
#  (d) two seasons, genotype fixed     y ~ season + G + (1|G:season) + ...
#      -> across-season genotype BLUE and SE (emmeans, averaged over season)
#
# Cullis H2 = 1 - vbar_delta / (2 sigma2_G), vbar_delta = mean variance of the
# difference between two genotype BLUPs, from the inverse of the mixed-model
# coefficient matrix (Cullis, Smith & Coombes 2006).
#
# Data rules: plots whose every scored trait is 0 are unscored (same rule as
# Aim2/phenotype_met_2026); non-numeric values dropped. LC T39 carries two
# different accession labels across seasons and is excluded from (c)/(d).
suppressPackageStartupMessages({ library(data.table); library(lme4); library(emmeans); library(Matrix) })
emm_options(lmer.df = "asymptotic")
P   <- "."
OUT <- file.path(P, "Aim2", "phenotype_twostage_20261126")
d <- fread(file.path(P, "Aim2", "phenotype_met_2026", "long_agronomic.tsv"))
d[, value := suppressWarnings(as.numeric(value))]
d[, env := paste(season, cycle, sep = "_")]
pm <- d[, .(m = mean(value, na.rm = TRUE)), by = .(env, plot)]
d <- merge(d, pm, by = c("env", "plot"))
d <- d[is.finite(value) & !(is.finite(m) & m == 0)]
d[, `:=`(G = factor(treatment), rep = factor(rep), block = factor(paste(rep, block)), season = factor(season))]
cat("plot-trait rows kept:", nrow(d), "\n")

ctrl <- lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4))

cullis <- function(m, term = "G") {
  vc <- as.data.frame(VarCorr(m)); s2e <- sigma(m)^2
  s2g <- vc$vcov[vc$grp == term]; if (!length(s2g) || s2g <= 1e-10) return(c(s2g = max(0, s2g), H2 = NA_real_, vdelta = NA_real_))
  X <- getME(m, "X"); Z <- t(getME(m, "Zt")); Gp <- getME(m, "Gp"); fn <- names(getME(m, "cnms"))
  dvec <- numeric(ncol(Z))
  for (k in seq_along(fn)) dvec[(Gp[k] + 1):Gp[k + 1]] <- vc$vcov[vc$grp == fn[k]][1]
  dvec <- pmax(dvec, 1e-10)
  C <- rbind(cbind(crossprod(X), crossprod(X, Z)), cbind(crossprod(Z, X), crossprod(Z) + Diagonal(x = s2e / dvec)))
  Ci <- solve(as.matrix(C))
  k <- which(fn == term); idx <- ncol(X) + ((Gp[k] + 1):Gp[k + 1])
  PEV <- s2e * Ci[idx, idx]; n <- nrow(PEV)
  vdelta <- (n * sum(diag(PEV)) - sum(PEV)) / (n * (n - 1) / 2)
  c(s2g = s2g, H2 = 1 - vdelta / (2 * s2g), vdelta = vdelta)
}

## single-trial fits -----------------------------------------------------------
single <- list(); blues1 <- list()
for (e in unique(d$env)) for (tr in unique(d[env == e]$trait)) {
  x <- d[env == e & trait == tr]; if (uniqueN(x$G) < 20) next
  mr <- tryCatch(lmer(value ~ 1 + (1|G) + (1|rep) + (1|block), x, REML = TRUE, control = ctrl), error = function(z) NULL)
  mf <- tryCatch(lmer(value ~ G + (1|rep) + (1|block), x, REML = TRUE, control = ctrl), error = function(z) NULL)
  if (is.null(mr) || is.null(mf)) next
  cu <- cullis(mr); vc <- as.data.frame(VarCorr(mr))
  single[[length(single) + 1]] <- data.table(env = e, trait = tr, n_geno = uniqueN(x$G), n_plots = nrow(x),
    s2G = cu["s2g"], s2block = vc$vcov[vc$grp == "block"], s2rep = vc$vcov[vc$grp == "rep"], s2e = sigma(mr)^2,
    H2_cullis = cu["H2"], vbar_delta = cu["vdelta"])
  em <- as.data.table(emmeans(mf, ~ G))
  blues1[[length(blues1) + 1]] <- em[, .(env = e, trait = tr, treatment = as.character(G), BLUE = emmean, SE)]
}
single <- rbindlist(single); blues1 <- rbindlist(blues1)
fwrite(single, file.path(OUT, "single_trial_variance_H2.tsv"), sep = "\t")
fwrite(blues1, file.path(OUT, "single_trial_blues.tsv"), sep = "\t")

## two-season fits --------------------------------------------------------------
shared <- d[, .(ns = uniqueN(season)), by = .(cycle, trait)][ns == 2]
two <- list(); blues2 <- list()
for (i in seq_len(nrow(shared))) {
  cy <- shared$cycle[i]; tr <- shared$trait[i]
  x <- d[cycle == cy & trait == tr]; if (cy == "LC") x <- x[treatment != "T39"]
  x[, `:=`(GS = interaction(G, season, drop = TRUE), srep = interaction(season, rep, drop = TRUE),
           sblk = interaction(season, block, drop = TRUE))]
  mr <- tryCatch(lmer(value ~ season + (1|G) + (1|GS) + (1|srep) + (1|sblk), x, REML = TRUE, control = ctrl), error = function(z) NULL)
  mf <- tryCatch(lmer(value ~ season + G + (1|GS) + (1|srep) + (1|sblk), x, REML = TRUE, control = ctrl), error = function(z) NULL)
  if (is.null(mr) || is.null(mf)) next
  vc <- as.data.frame(VarCorr(mr)); cu <- cullis(mr)
  s2G <- vc$vcov[vc$grp == "G"]; s2GS <- vc$vcov[vc$grp == "GS"]
  # likelihood-ratio test for sigma2_GxS = 0 (boundary: p halved)
  m0 <- tryCatch(lmer(value ~ season + (1|G) + (1|srep) + (1|sblk), x, REML = TRUE, control = ctrl), error = function(z) NULL)
  lrt <- if (!is.null(m0)) as.numeric(2 * (logLik(mr) - logLik(m0))) else NA_real_
  two[[length(two) + 1]] <- data.table(cycle = cy, trait = tr, n_geno = uniqueN(x$G), n_plots = nrow(x),
    s2G = s2G, s2GxS = s2GS, s2e = sigma(mr)^2, r_B = s2G / (s2G + s2GS),
    GxS_to_G = s2GS / s2G, H2_cullis_across = cu["H2"],
    LRT_GxS = lrt, p_GxS = 0.5 * pchisq(max(lrt, 0), 1, lower.tail = FALSE))
  em <- as.data.table(emmeans(mf, ~ G))
  blues2[[length(blues2) + 1]] <- em[, .(cycle = cy, trait = tr, treatment = as.character(G), BLUE = emmean, SE)]
}
two <- rbindlist(two); blues2 <- rbindlist(blues2)
fwrite(two, file.path(OUT, "two_season_variance_components.tsv"), sep = "\t")
fwrite(blues2, file.path(OUT, "two_season_blues.tsv"), sep = "\t")

## per-cycle genotype BLUE for downstream use -----------------------------------
# two-season traits -> across-season BLUE; S2-only traits -> S2 single-trial BLUE
s2only <- blues1[grepl("^S2_", env) & !paste(substr(env, 4, 5), trait) %in% paste(shared$cycle, shared$trait)]
s2only[, `:=`(cycle = substr(env, 4, 5), source = "S2_single_trial")]
blues2[, source := "two_season"]
s1only <- blues1[grepl("^S1_", env) & !paste(substr(env, 4, 5), trait) %in% paste(shared$cycle, shared$trait)]
s1only[, `:=`(cycle = substr(env, 4, 5), source = "S1_single_trial")]
final <- rbind(blues2[, .(cycle, trait, treatment, BLUE, SE, source)],
               s2only[, .(cycle, trait, treatment, BLUE, SE, source)],
               s1only[, .(cycle, trait, treatment, BLUE, SE, source)])
fwrite(final, file.path(OUT, "genotype_blues_per_cycle.tsv"), sep = "\t")

cat("\n== single-trial Cullis H2 (median by env) ==\n"); print(single[, .(n = .N, median_H2 = round(median(H2_cullis, na.rm = TRUE), 3), min = round(min(H2_cullis, na.rm = TRUE), 3), max = round(max(H2_cullis, na.rm = TRUE), 3)), by = env])
cat("\n== two-season variance components ==\n"); print(two[, .(cycle, trait, n_geno, s2G = signif(s2G, 3), s2GxS = signif(s2GxS, 3), s2e = signif(s2e, 3), r_B = round(r_B, 2), H2_across = round(H2_cullis_across, 2), p_GxS = signif(p_GxS, 2))])
cat("\nrows in genotype_blues_per_cycle:", nrow(final), "\n"); print(final[, .N, by = .(cycle, source)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
