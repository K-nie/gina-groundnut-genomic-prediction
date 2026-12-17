# 01_reaction_norm_cv1_cv2.R
# Author: Benjamin Narh-Madey
#
# Analysis 5 (links H2 to prediction): how much of the season-to-season
# re-ranking can a genomic reaction-norm model recover?
# Data: season-specific genotype BLUEs (single-trial BLUEs from
# Aim2/phenotype_twostage_20261126) for the 8 traits scored in both seasons,
# per cycle (SC 183 lines, LC 101 lines after the corrected bridge),
# standardised within trial.
# Models (BGLR, RKHS kernels, 5,000 iterations, 1,000 burn-in):
#   M1  y = season + Z g,                       g ~ N(0, s2g G)
#   M2  y = season + Z g + (g x season),        K_GxS = (Z G Z') o (Zs Zs')
#       (Jarquin et al. 2014 reaction norm with a season incidence kernel)
# Cross-validation (Burgueño et al. 2012):
#   CV1  new lines: 5 folds of genotypes, all records of the fold masked
#   CV2  known lines, missing season: for fold genotypes one season's record
#        (chosen at random) is masked and the other season is kept
# Accuracy = Pearson r between prediction and observed BLUE among masked
# records, computed within each season, then averaged. 2 repeats x 5 folds.
suppressPackageStartupMessages({ library(data.table); library(BGLR) })
set.seed(20261127)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_reaction_norm_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
br <- fread(file.path(P, "Aim2", "accession_bridge_corrected_20261126", "accession_bridge_corrected.tsv"))[geno_name_corrected != ""]
b1 <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_blues.tsv"))
b1[, `:=`(season = substr(env, 1, 2), cycle = substr(env, 4, 5))]
b1 <- merge(b1, br[, .(cycle, treatment = T_code, geno = geno_name_corrected)], by = c("cycle", "treatment"))
b1 <- b1[!(cycle == "LC" & treatment == "T39")]
b1[, y := (BLUE - mean(BLUE)) / sd(BLUE), by = .(env, trait)]
TRAITS <- c("DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct")
tmp <- file.path(OUT, "bglr_tmp"); dir.create(tmp, showWarnings = FALSE)
fit_pred <- function(d, ymask, model) {
  Zg <- model.matrix(~ 0 + factor(geno, levels = unique(d$geno)), d); lv <- unique(d$geno)
  Kg <- Zg %*% G[lv, lv] %*% t(Zg); Zs <- model.matrix(~ 0 + season, d)
  ETA <- list(S = list(X = model.matrix(~ season, d)[, -1, drop = FALSE], model = "FIXED"), G = list(K = Kg, model = "RKHS"))
  if (model == "M2") ETA$GS <- list(K = Kg * tcrossprod(Zs), model = "RKHS")
  f <- BGLR(y = ymask, ETA = ETA, nIter = 5000, burnIn = 1000, saveAt = file.path(tmp, paste0(sample.int(1e9, 1), "_")), verbose = FALSE)
  f$yHat
}
res <- list()
for (trt in TRAITS) for (cy in c("SC", "LC")) {
  d <- b1[trait == trt & cycle == cy][order(geno, season)]
  d <- d[geno %in% d[, .N, by = geno][N == 2]$geno]     # lines with both seasons
  lines <- unique(d$geno)
  for (r in 1:2) { f <- setNames(sample(rep(1:5, length.out = length(lines))), lines)
    for (k in 1:5) for (cv in c("CV1", "CV2")) {
      fold <- names(f)[f == k]
      mask <- if (cv == "CV1") d$geno %in% fold else {
        pick <- setNames(sample(c("S1", "S2"), length(fold), replace = TRUE), fold)
        d$geno %in% fold & d$season == pick[d$geno] }
      ym <- d$y; ym[mask] <- NA
      for (m in c("M1", "M2")) {
        yh <- fit_pred(d, ym, m)
        acc <- sapply(c("S1", "S2"), function(s) { ii <- mask & d$season == s; if (sum(ii) > 4) cor(yh[ii], d$y[ii]) else NA })
        res[[length(res) + 1]] <- data.table(trait = trt, cycle = cy, rep = r, fold = k, cv = cv, model = m,
                                             n_lines = length(lines), acc_S1 = acc[1], acc_S2 = acc[2], acc = mean(acc, na.rm = TRUE))
      }
    }
  }
  cat(trt, cy, "\n")
}
res <- rbindlist(res); fwrite(res, file.path(OUT, "reaction_norm_cv_folds.tsv"), sep = "\t")
s <- res[, .(acc = mean(acc, na.rm = TRUE), sd_folds = sd(acc, na.rm = TRUE)), by = .(trait, cycle, cv, model, n_lines)]
w <- dcast(s, trait + cycle + n_lines + cv ~ model, value.var = "acc"); w[, gain_M2 := M2 - M1]
fwrite(s, file.path(OUT, "reaction_norm_cv_summary_long.tsv"), sep = "\t"); fwrite(w, file.path(OUT, "reaction_norm_cv_summary.tsv"), sep = "\t")
options(width = 200); print(w[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
unlink(tmp, recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
