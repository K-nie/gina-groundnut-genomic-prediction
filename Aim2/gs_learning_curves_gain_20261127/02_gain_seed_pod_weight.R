# 02_gain_seed_pod_weight.R
# Author: Benjamin Narh-Madey
#
# Analysis 4, restricted to hundred-seed and hundred-pod weight.
# Why restricted: for the eight traits scored in both seasons, genotype x season
# variance is as large as or larger than genotype variance
# (phenotype_twostage_20261126). The across-season entry mean then mixes
# genotype and shared season response, and the correction r_GS = PA / sqrt(H2)
# returns impossible values (e.g. 1.47 for plant height in 01). Seed and pod
# weight were scored in season 2 only (single-trial Cullis H2 0.95-0.98), so
# r_PS = sqrt(H2) and r_GS = PA / sqrt(H2) are both defined against the same
# entry-mean phenotype.
# Response per year: R = i r sigma_A / L. With equal i and sigma_A,
#   R_GS / R_PS = (r_GS / r_PS) * (L_PS / L_GS);  break-even L_PS / L_GS = r_PS / r_GS.
# H2 per subspecies = mean of the S2_SC and S2_LC single-trial H2 weighted by
# the subspecies' line counts in each cycle (C1: 81 LC / 17 SC; C2: 20 LC /
# 166 SC; seed/pod-weight counts used where available).
# r_GS at the current training size (random 5-fold CV within subspecies, from
# 01) and at N = 300 and 500 (Daetwyler extrapolation from 01).
suppressPackageStartupMessages(library(data.table))
P   <- "."
OUT <- file.path(P, "Aim2", "gs_learning_curves_gain_20261127")
one <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_variance_H2.tsv"))
ph  <- fread(file.path(P, "Aim2", "analysis_inputs_20261126", "phenotypes_long.tsv"))
cv  <- fread(file.path(OUT, "learning_curve_raw.tsv"))
fit <- fread(file.path(OUT, "daetwyler_fit_extrapolation.tsv"))
rr  <- fread(file.path(OUT, "gs_vs_ps_response_ratio.tsv"))
out <- list()
for (tr in c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")) for (sub in c("C1", "C2")) {
  n <- ph[trait == tr & cluster == sub, .N, by = cycle]
  h <- one[trait == tr & env %in% c("S2_SC", "S2_LC"), .(cycle = substr(env, 4, 5), H2 = H2_cullis)]
  h <- merge(h, n, by = "cycle"); H2 <- sum(h$H2 * h$N) / sum(h$N)
  pa_now <- rr[trait == tr & subspecies == sub]$PA_cv
  f <- fit[trait == tr & subspecies == sub]
  r_ps <- sqrt(H2)
  for (lab in c("current", "N300", "N500")) {
    pa <- switch(lab, current = pa_now, N300 = f$PA_300, N500 = f$PA_500)
    r_gs <- pa / sqrt(H2)
    out[[length(out) + 1]] <- data.table(trait = tr, subspecies = sub, training = lab,
      N = switch(lab, current = round(0.8 * sum(n$N)), N300 = 300, N500 = 500), H2 = H2, PA = pa, r_PS = r_ps, r_GS = r_gs,
      breakeven_Lratio = r_ps / r_gs, ratio_L1.5 = r_gs / r_ps * 1.5, ratio_L2 = r_gs / r_ps * 2, ratio_L3 = r_gs / r_ps * 3)
  }
}
out <- rbindlist(out); fwrite(out, file.path(OUT, "gain_seed_pod_weight.tsv"), sep = "\t")
options(width = 200); print(out[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
