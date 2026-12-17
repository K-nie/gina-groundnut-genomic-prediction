# 07_pooled_ratio_dependent.R
# Author: Benjamin Narh-Madey
#
# Round-3 review (math-stats M1, stat-gen M1, brutal M1). 06 drew every observed
# test independently, which ignores two dependencies:
#   (1) a trait's C1 and C2 targets come from one phenotype -> here both targets
#       are taken from the SAME simulated replicate (paired draw);
#   (2) the 13 traits are correlated (effective number of traits ~8-11; seed and
#       pod weight r ~0.75-0.8) -> here each draw uses n_eff independent paired
#       replicates, each standing for 13 / n_eff traits (n_eff = 8 and 11; seed
#       and pod weight are treated as ONE effective trait, n_eff = 1).
# Adds the rho = 0.5 reference, and a sensitivity restricted to h2 = 0.3 (the
# simulated h2 closest to the observed within-subspecies accuracy).
# Remaining limits (stated in the manuscript): no genotype x trial term in the
# simulation; causal loci drawn from markers with MAF >= 0.05 in the pooled
# lines; one CV split per simulated replicate vs 20 observed.
suppressPackageStartupMessages(library(data.table))
set.seed(20261201)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
obs <- fread(file.path(P, "Aim2", "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))
sim <- fread(file.path(OUT, "semisim_replicates.tsv"))
w <- dcast(sim, nQTL + h2 + rho + rep ~ target, value.var = c("within", "cross"))   # one row = paired replicate
obs_ratio <- function(o) mean(o$cross) / mean(o$within)
sets <- list(all_26 = list(o = obs, neff = c(8, 11)),
             seed_pod_4 = list(o = obs[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")], neff = 1))
res <- list()
for (s in names(sets)) for (ne in sets[[s]]$neff) for (rh in c(1, 0.5, 0)) for (hset in c("all", "h2_0.3")) {
  pool <- w[rho == rh & (hset == "all" | h2 == 0.3)]
  d <- replicate(10000, { k <- pool[sample.int(nrow(pool), ne, replace = TRUE)]
    (mean(c(k$cross_C1, k$cross_C2))) / (mean(c(k$within_C1, k$within_C2))) })
  ob <- obs_ratio(sets[[s]]$o)
  res[[length(res) + 1]] <- data.table(set = s, n_eff_traits = ne, rho = rh, h2_set = hset, observed = ob,
    sim_mean = mean(d), lo95 = quantile(d, .025), hi95 = quantile(d, .975), pct_obs = mean(d <= ob))
}
r <- rbindlist(res); fwrite(r, file.path(OUT, "pooled_ratio_dependent.tsv"), sep = "\t")
options(width = 200); print(r[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_07.txt"))
