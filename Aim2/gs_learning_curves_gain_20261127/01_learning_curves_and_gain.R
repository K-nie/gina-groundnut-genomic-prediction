# 01_learning_curves_and_gain.R
# Author: Benjamin Narh-Madey
#
# Analysis 3: how many training lines does genomic prediction need within each
#   subspecies? Learning curves of predictive ability (Pearson r between GEBV
#   and y_c in a fixed held-out set) against training size, 30 repeats per
#   size. The deterministic Daetwyler et al. (2008, 2010) expectation
#     PA(N) = h * sqrt( N h2 / (N h2 + Me) )
#   (accuracy of GEBVs times h, the square root of the heritability of the
#   records) is fitted to the mean curve by nonlinear least squares for the
#   effective number of independent segments Me; h2 = genomic heritability of
#   y_c within the subspecies (REML, rrBLUP::mixed.solve). The fitted curve is
#   extrapolated to N = 150, 300, 500.
# Analysis 4: is genomic selection (GS) worth it against phenotypic selection
#   (PS)? Response per year R = i r sigma_A / L for each method. With equal
#   selection intensity and the same additive SD, the ratio is
#     R_GS / R_PS = (r_GS / r_PS) * (L_PS / L_GS).
#   r_PS = sqrt(H2) of the entry-mean phenotype a breeder selects on (Cullis H2,
#   two-season value for traits scored in both seasons, single-trial value for
#   season-2 traits; mean of the two cycles). r_GS = within-subspecies
#   predictive ability / sqrt(H2) (accuracy of GEBVs against true breeding
#   value; Legarra et al. 2008 style correction), from random 5-fold CV within
#   the subspecies at full training size. The break-even cycle-length ratio is
#   L_PS / L_GS = r_PS / r_GS; GS wins when it shortens the cycle by more.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261127)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_learning_curves_gain_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
NREP <- 30
pred <- function(tr, te, y, cyc) { X <- cbind(1, cyc[tr]); if (sd(X[, 2]) == 0) X <- X[, 1, drop = FALSE]
  ms <- mixed.solve(y[tr], X = X, K = G[tr, tr]); as.vector(G[te, tr] %*% solve(G[tr, tr] + diag(1e-6, length(tr)), ms$u)) }
lc <- list(); h2t <- list(); cvfull <- list()
for (trt in TRAITS) for (sub in c("C1", "C2")) {
  d <- ph[trait == trt & is.finite(y_c) & cluster == sub][order(geno, cycle == "LC")][!duplicated(geno)]
  y <- setNames(d$y_c, d$geno); cyc <- setNames(as.numeric(d$cycle == "LC"), d$geno); ids <- d$geno
  X <- cbind(1, cyc); if (sd(cyc) == 0) X <- X[, 1, drop = FALSE]
  ms <- mixed.solve(y, X = X, K = G[ids, ids]); h2 <- ms$Vu * mean(diag(G[ids, ids])) / (ms$Vu * mean(diag(G[ids, ids])) + ms$Ve)
  h2t[[length(h2t) + 1]] <- data.table(trait = trt, subspecies = sub, n = length(ids), h2_genomic = h2)
  ntest <- if (sub == "C1") 20 else 40
  sizes <- if (sub == "C1") c(15, 25, 35, 50, 65, length(ids) - ntest) else c(15, 25, 40, 60, 90, 120, length(ids) - ntest)
  for (r in 1:NREP) { te <- sample(ids, ntest); pool <- setdiff(ids, te)
    for (N in sizes) { tr <- sample(pool, N); lc[[length(lc) + 1]] <- data.table(trait = trt, subspecies = sub, rep = r, N = N, r = cor(pred(tr, te, y, cyc), y[te])) } }
  for (r in 1:10) { f <- sample(rep(1:5, length.out = length(ids)))
    cvfull[[length(cvfull) + 1]] <- data.table(trait = trt, subspecies = sub, rep = r,
      r = mean(sapply(1:5, function(k) cor(pred(ids[f != k], ids[f == k], y, cyc), y[ids[f == k]])), na.rm = TRUE)) }
  cat(trt, sub, "\n")
}
lc <- rbindlist(lc); h2t <- rbindlist(h2t); cvfull <- rbindlist(cvfull)
fwrite(lc, file.path(OUT, "learning_curve_raw.tsv"), sep = "\t")
lcm <- lc[, .(PA = mean(r, na.rm = TRUE), lo = quantile(r, .025, na.rm = TRUE), hi = quantile(r, .975, na.rm = TRUE)), by = .(trait, subspecies, N)]
fwrite(lcm, file.path(OUT, "learning_curve_summary.tsv"), sep = "\t")

fits <- list()
for (k in seq_len(nrow(h2t))) {
  tt <- h2t$trait[k]; ss <- h2t$subspecies[k]; h2 <- h2t$h2_genomic[k]; dd <- lcm[trait == tt & subspecies == ss]
  f <- tryCatch(nls(PA ~ sqrt(h2) * sqrt(N * h2 / (N * h2 + Me)), data = dd, start = list(Me = 100), lower = list(Me = 1), upper = list(Me = 1e6), algorithm = "port"), error = function(e) NULL)
  Me <- if (is.null(f)) NA_real_ else coef(f)[["Me"]]
  ex <- function(N) sqrt(h2) * sqrt(N * h2 / (N * h2 + Me))
  fits[[k]] <- data.table(trait = tt, subspecies = ss, h2_genomic = h2, Me = Me, PA_obs_max = dd[which.max(N)]$PA, N_obs_max = max(dd$N),
                          PA_150 = ex(150), PA_300 = ex(300), PA_500 = ex(500), PA_ceiling = sqrt(h2))
}
fits <- rbindlist(fits); fwrite(fits, file.path(OUT, "daetwyler_fit_extrapolation.tsv"), sep = "\t")

## Analysis 4: GS vs PS response per year ---------------------------------------
two <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "two_season_variance_components.tsv"))
one <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_variance_H2.tsv"))
H2_two <- two[, .(H2 = mean(H2_cullis_across, na.rm = TRUE)), by = trait]
H2_s2  <- one[grepl("^S2_", env), .(H2 = mean(H2_cullis, na.rm = TRUE)), by = trait][!trait %in% H2_two$trait]
dz <- fread(file.path(P, "Aim2", "disease_gwas_2026", "disease_heritability.tsv"))
cat("disease heritability columns:", paste(names(dz), collapse = ","), "\n")
H2 <- rbind(H2_two[, source := "two-season Cullis"], H2_s2[, source := "S2 single-trial Cullis"])
cvs <- cvfull[, .(PA_cv = mean(r, na.rm = TRUE)), by = .(trait, subspecies)]
g <- merge(cvs, H2, by = "trait", all.x = TRUE)
g[, `:=`(r_PS = sqrt(H2), r_GS = PA_cv / sqrt(H2))]
g[, breakeven_Lratio := r_PS / r_GS]
for (L in c(1, 1.5, 2, 3)) g[, paste0("RGS_over_RPS_at_L", L) := (r_GS / r_PS) * L]
fwrite(g, file.path(OUT, "gs_vs_ps_response_ratio.tsv"), sep = "\t")
fwrite(h2t, file.path(OUT, "genomic_h2_by_subspecies.tsv"), sep = "\t")
options(width = 220)
print(fits[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(g[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
