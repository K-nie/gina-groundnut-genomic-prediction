# 02_country_perm_fast.R
# Author: Benjamin Narh-Madey
#
# Same partial RDA and country-level permutation test as 01_country_climate_and_rda.R,
# computed in closed form so it runs in minutes instead of hours.
#
# Why it is exact: climate takes one value per country, so every permuted climate
# matrix is E = D c, with D the n x 9 country-indicator matrix and c a 9 x 3 table.
# After centring and partialling out ancestry (Condition(Q)), the constrained sum of
# squares is tr(Yr' P_Er Yr), with Yr and Er the residuals of Y and E on [1, Q].
# With Dr = residual of D, A = Dr' Yr and B = Dr' Dr, this equals
# tr((c'A)' (c'Bc)^-1 (c'A)). Scaling c (scale() in script 01) does not change the
# projection. The script reproduces script 01's random-number stream (same seed,
# same SNP draw, the same anova() call before each loop, same sample.int(9) calls),
# so its permutations are the same as script 01's, and checks the observed
# statistic against vegan.
suppressPackageStartupMessages({ library(data.table); library(vegan) })
P   <- "."
OUT <- file.path(P, "Aim1", "climate_worldclim_20261202")
cl_all <- fread(file.path(OUT, "country_climate_worldclim.tsv"))
clim <- cl_all[zone == "rainfed_ge400mm"]; clim_whole <- cl_all[zone == "whole_country"]

set.seed(20261126)
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; acc <- gf$accessions
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(acc, name)]
meta <- fread(file.path(P, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name"); meta <- meta[match(acc, name)]
cc <- c(Gh1 = "Ghana", Gh2 = "Ghana", Ml = "Mali", Mlw = "Malawi", Mz = "Mozambique",
        Ng = "Niger", Sn = "Senegal", Tg = "Togo", Ug = "Uganda", Zam = "Zambia")
acc_country <- unname(cc[meta$Country]); stopifnot(!anyNA(acc_country))
Gi <- G; cm <- colMeans(Gi, na.rm = TRUE); na <- which(is.na(Gi), arr.ind = TRUE)
if (nrow(na)) Gi[na] <- cm[na[, 2]]
Gi <- Gi[, apply(Gi, 2, sd) > 1e-8]
Y <- Gi[, sample.int(ncol(Gi), 2000)]
Qm <- as.matrix(q3[, .(Q1, Q2, Q3)])

n <- nrow(Y); X0 <- cbind(1, Qm); res <- function(M) M - X0 %*% qr.solve(X0, M)
Yr <- res(Y); ctry_levels <- sort(unique(acc_country))
D <- sapply(ctry_levels, function(k) as.numeric(acc_country == k)); Dr <- res(D)
A <- crossprod(Dr, Yr); B <- crossprod(Dr)
ss_fast <- function(cl) { cmat <- as.matrix(cl[match(ctry_levels, country), .(rainfall_mm, mean_temp_C, latitude_deg)])
  CA <- crossprod(cmat, A); sum(CA * solve(crossprod(cmat, B %*% cmat), CA)) / (n - 1) }

perms <- function(k) { if (k == 1) return(matrix(1L, 1, 1)); q <- perms(k - 1)
  do.call(rbind, lapply(seq_len(k), function(i) cbind(i, matrix(c(seq_len(k)[-i])[q], nrow(q))))) }
run_rda <- function(cl, label) {
  env_of <- function(cl) { e <- cl[match(acc_country, cl$country)]; scale(as.matrix(e[, .(rainfall_mm, mean_temp_C, latitude_deg)])) }
  E0 <- env_of(cl); r0 <- rda(Y ~ E0 + Condition(Qm)); obs <- r0$CCA$tot.chi
  obs_fast <- ss_fast(cl); stopifnot(abs(obs_fast - obs) / obs < 1e-8)
  naive <- anova(r0, permutations = 999)
  null <- numeric(999)
  for (b in seq_len(999)) { x <- copy(cl); idx <- sample.int(9)
    x[, `:=`(rainfall_mm = rainfall_mm[idx], mean_temp_C = mean_temp_C[idx], latitude_deg = latitude_deg[idx])]; null[b] <- ss_fast(x) }
  # spot check: three permutations refitted with vegan
  fixed_perms <- list(c(2:9, 1), 9:1, c(5, 3, 9, 1, 7, 2, 8, 4, 6))  # fixed, so no random numbers are used
  for (b in 1:3) { x <- copy(cl); idx <- fixed_perms[[b]]
    x[, `:=`(rainfall_mm = rainfall_mm[idx], mean_temp_C = mean_temp_C[idx], latitude_deg = latitude_deg[idx])]
    Ex <- env_of(x); v <- rda(Y ~ Ex + Condition(Qm))$CCA$tot.chi; stopifnot(abs(ss_fast(x) - v) / v < 1e-8) }
  # Exact country-level p (14 Dec 2026, review round 8): enumerate all 9! orderings
  # of the country climate rows instead of sampling 999 of them.
  allp <- perms(length(ctry_levels)); cm0 <- as.matrix(cl[match(ctry_levels, country), .(rainfall_mm, mean_temp_C, latitude_deg)])
  ss_all <- apply(allp, 1, function(ix) { CA <- crossprod(cm0[ix, , drop = FALSE], A); sum(CA * solve(crossprod(cm0[ix, , drop = FALSE], B %*% cm0[ix, , drop = FALSE]), CA)) / (n - 1) })
  p_exact <- mean(ss_all >= obs - 1e-12)
  data.table(climate = label, n_accessions = n, n_countries = 9, pct_constrained = 100 * obs / r0$tot.chi,
             F = naive$F[1], p_accession_perm = naive$`Pr(>F)`[1], p_country_exact = p_exact, p_country_mc999 = (1 + sum(null >= obs - 1e-12)) / 1000, n_perm_mc = 999,
             n_distinct_country_perms = 362880)
}
res_tab <- rbind(run_rda(clim, "WorldClim v2.1, rain-fed zone (>= 400 mm)"), run_rda(clim_whole, "WorldClim v2.1, whole country"))
fwrite(res_tab, file.path(OUT, "rda_all1049_worldclim_fast.tsv"), sep = "\t")
print(res_tab)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_02.txt"))
