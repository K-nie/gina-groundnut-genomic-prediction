# 01_multi_env_gs.R
# Author: Benjamin Narh-Madey
#
# Multi-environment genomic prediction via the Jarquin 2014
# reaction-norm kernel. Predicts S2 BLUEs from S1 BLUEs (and vice
# versa) per cycle per trait. The reaction-norm model:
#
#   y_ij = mu + E_j + g_i + ge_ij + e_ij
#
# with covariance structure cov(y) = sigma_E * Z_E Z_E' +
#   sigma_G * Z_G G Z_G' + sigma_GE * (Z_G G Z_G') odot (Z_E Z_E') + I sigma_e
#
# Implemented in BGLR via two RKHS kernels: K_G (genomic) and
# K_GE = K_G * Z_E Z_E' (Hadamard product with environment incidence).
#
# References:
#   Jarquin D et al. 2014. A reaction norm model for genomic selection
#     using high-dimensional genomic and environmental data.
#     Theor Appl Genet 127:595-607.
#   Burgueno J et al. 2012. Genomic prediction of breeding values when
#     modeling genotype x environment interaction using pedigree and dense
#     molecular markers. Crop Sci 52:707-719.
#   Perez P, de los Campos G. 2014. BGLR statistical inference.
#     Genetics 198:483-495.

suppressPackageStartupMessages({
  library(data.table)
  library(BGLR)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "multi_env_gs_2026")

# Genotype + kinship
G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
G_mat <- G_obj$G
matched_geno <- G_obj$accessions

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues <- merge(blues,
               bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle","treatment"))

# Subset of traits that exist in both seasons (so we can test cross-season prediction)
in_both_seasons <- blues[, .(in_S1 = any(season == "S1"),
                              in_S2 = any(season == "S2")), by = trait]
cross_season_traits <- in_both_seasons[in_S1 & in_S2, trait]
cat(sprintf("traits in both seasons: %d\n", length(cross_season_traits)))
print(cross_season_traits)

SEED <- 20260604L

# Multi-env GS per (cycle, trait): predict S2 from S1 and vice versa
run_jarquin <- function(cyc, trait_, nIter = 6000, burnIn = 1500) {
  d <- blues[cycle == cyc & trait == trait_,
             .(geno_name, season, BLUE)]
  d <- d[!is.na(BLUE) & geno_name %in% rownames(G_mat)]
  # Need genotype phenotyped in BOTH seasons
  n_per_geno <- d[, .N, by = geno_name]
  full_geno  <- n_per_geno[N == 2, geno_name]
  d <- d[geno_name %in% full_geno]
  if (length(full_geno) < 30) return(NULL)
  cat(sprintf("  [%s %s] n full = %d (both seasons)\n", cyc, trait_, length(full_geno)))

  # Build incidence + kernels
  geno_order <- unique(d$geno_name)
  Z_G <- model.matrix(~ -1 + factor(d$geno_name, levels = geno_order))
  K_G <- Z_G %*% G_mat[geno_order, geno_order] %*% t(Z_G)
  K_E <- outer(d$season, d$season, FUN = function(a, b) as.integer(a == b))
  K_GE <- K_G * K_E

  # Predict S2 BLUEs from S1 (mask S2)
  predict_one_direction <- function(holdout_season) {
    y <- d$BLUE
    obs <- d$season != holdout_season
    y_train <- y; y_train[!obs] <- NA
    fit <- tryCatch(
      BGLR(y = y_train,
           ETA = list(list(K = K_G,  model = "RKHS"),
                      list(K = K_GE, model = "RKHS")),
           response_type = "gaussian",
           nIter = nIter, burnIn = burnIn, verbose = FALSE,
           saveAt = file.path(OUT, "tmp_")),
      error = function(e) NULL)
    if (is.null(fit)) return(NULL)
    yhat <- fit$yHat
    cor_held <- cor(yhat[!obs], y[!obs], use = "pairwise")
    data.table(cycle = cyc, trait = trait_,
               held_season = holdout_season,
               n_held = sum(!obs),
               acc = cor_held)
  }

  set.seed(SEED)
  res <- list()
  for (h in c("S1", "S2")) {
    r <- predict_one_direction(h)
    if (!is.null(r)) res[[length(res) + 1L]] <- r
  }
  rbindlist(res)
}

results <- list()
for (cyc in c("SC", "LC")) {
  for (tr in cross_season_traits) {
    r <- run_jarquin(cyc, tr)
    if (!is.null(r) && nrow(r) > 0) {
      results[[length(results) + 1L]] <- r
    }
  }
}
res_dt <- rbindlist(results, fill = TRUE)
fwrite(res_dt, file.path(OUT, "multi_env_gs_results.tsv"), sep = "\t")

# Compare against single-env GS baselines from gs_feasibility
single_env <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "gblup_cv_results.tsv"))
single_env <- single_env[, .(cycle, trait, single_env_acc = acc_S1S2)]
compare <- merge(res_dt[, .(mean_jarquin_acc = mean(acc, na.rm = TRUE)),
                         by = .(cycle, trait)],
                 single_env, by = c("cycle","trait"), all = TRUE)
compare[, gain_over_single_env := mean_jarquin_acc - single_env_acc]
fwrite(compare[order(-gain_over_single_env)],
       file.path(OUT, "jarquin_vs_single_env.tsv"), sep = "\t")

cat("\n--- Jarquin reaction-norm GS accuracy ---\n")
print(res_dt[order(cycle, -acc)])

cat("\n--- gain over single-env GS (gs_feasibility) ---\n")
print(compare[order(-gain_over_single_env)])

# Cleanup BGLR temp files
file.remove(list.files(OUT, pattern = "^tmp_", full.names = TRUE))
cat(sprintf("\nOutputs in: %s\n", OUT))
