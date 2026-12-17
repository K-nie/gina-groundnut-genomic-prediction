# 06_pooled_ratio_vs_kappa.R
# Author: Benjamin Narh-Madey
#
# Round-2 review showed that a single trait's cross/within ratio is too noisy
# to classify against the semi-simulation (per-replicate 95% ranges at rho = 1
# and rho = 0 overlap almost entirely). This script replaces the per-trait
# classes with one pooled comparison:
#   observed pooled ratio = mean(cross) / mean(within) over the 26 paired-design
#   tests (structure_aware_cv_summary.tsv), and the same for the 4 seed and pod
#   weight tests;
#   reference distributions of the same pooled statistic, built by drawing one
#   simulated replicate per observed test (same target subspecies), from all
#   architectures at rho = 1 and at rho = 0, 10,000 draws.
# Caveat: observed traits share lines and are correlated; simulated draws are
# independent, so the reference intervals are narrower than a fully faithful
# null would give. Treat the comparison as descriptive.
suppressPackageStartupMessages(library(data.table))
set.seed(20261130)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
obs <- fread(file.path(P, "Aim2", "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))
sim <- fread(file.path(OUT, "semisim_replicates.tsv"))
pooled <- function(w, x) mean(x) / mean(w)
sets <- list(all_26 = obs, seed_pod_4 = obs[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")])
res <- rbindlist(lapply(names(sets), function(s) {
  o <- sets[[s]]; ob <- pooled(o$within, o$cross)
  rbindlist(lapply(c(1, 0), function(rh) {
    pool <- split(sim[rho == rh], by = "target")
    d <- replicate(10000, { w <- x <- numeric(nrow(o))
      for (i in seq_len(nrow(o))) { p <- pool[[o$target[i]]]; j <- sample.int(nrow(p), 1); w[i] <- p$within[j]; x[i] <- p$cross[j] }
      pooled(w, x) })
    data.table(set = s, n_tests = nrow(o), observed_pooled_ratio = ob, rho = rh,
      sim_mean = mean(d), sim_lo95 = quantile(d, .025), sim_hi95 = quantile(d, .975),
      share_sim_below_obs = mean(d <= ob))
  }))
}))
fwrite(res, file.path(OUT, "pooled_ratio_vs_kappa.tsv"), sep = "\t")
print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_06.txt"))
