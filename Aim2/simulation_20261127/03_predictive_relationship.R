# 03_predictive_relationship.R
# Author: Benjamin Narh-Madey
#
# Predictive relationship from Simulation 1. Across the semi-simulated
# scenarios the expected ratio of cross- to within-subspecies accuracy is
#   E[cross / within] = kappa * rho
# where rho is the between-subspecies correlation of causal effects and kappa
# is the structural transfer factor (the accuracy retained when effects are
# identical, rho = 1), set by which loci segregate in each subspecies and by
# LD phase. kappa is estimated by least squares through the origin on the
# scenario-level ratios (ratio of mean cross to mean within over the 20
# replicates), with a bootstrap over replicates for its 95% interval. The fit
# is checked by the intercept and by R^2 of ratio ~ rho.
# The observed traits (Aim2/gs_structure_aware_20261126) are then inverted:
#   implied rho = observed ratio / kappa
# with a 95% interval from the 20 observed repeats (ratio of repeat means)
# combined with the kappa bootstrap.
suppressPackageStartupMessages(library(data.table))
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
sim <- fread(file.path(OUT, "semisim_replicates.tsv"))
scen <- function(x) x[, .(ratio = mean(cross) / mean(within)), by = .(nQTL, h2, rho, target)]
s <- scen(sim)
fit0 <- lm(ratio ~ 0 + rho, data = s); fit1 <- lm(ratio ~ rho, data = s)
kappa <- coef(fit0)[["rho"]]
kb <- replicate(1000, { b <- sim[, .SD[sample.int(.N, .N, replace = TRUE)], by = .(nQTL, h2, rho, target)]; coef(lm(ratio ~ 0 + rho, data = scen(b)))[["rho"]] })
kap <- data.table(kappa = kappa, kappa_lo = quantile(kb, .025), kappa_hi = quantile(kb, .975),
                  intercept_free = coef(fit1)[1], slope_free = coef(fit1)[2], R2_free = summary(fit1)$r.squared,
                  kappa_by_nQTL = paste(s[rho == 1, .(k = round(mean(ratio), 2)), by = nQTL][, paste0(nQTL, ":", k)], collapse = " "))
fwrite(kap, file.path(OUT, "kappa_fit.tsv"), sep = "\t"); print(kap)

fo <- fread(file.path(P, "Aim2", "gs_structure_aware_20261126", "structure_aware_cv_folds.tsv"))
pr <- fo[, .(within = mean(within, na.rm = TRUE), cross = mean(cross, na.rm = TRUE)), by = .(trait, target, rep)]
obs <- pr[, { r <- mean(cross) / mean(within)
  rb <- replicate(1000, { i <- sample.int(.N, .N, replace = TRUE); mean(cross[i]) / mean(within[i]) })
  kk <- sample(kb, 1000, replace = TRUE); rho_b <- rb / kk
  .(within = mean(within), cross = mean(cross), ratio = r, implied_rho = r / kappa,
    rho_lo = quantile(rho_b, .025), rho_hi = quantile(rho_b, .975)) }, by = .(trait, target)]
obs[, class := fifelse(rho_lo > 0.6, "effects largely shared", fifelse(rho_hi < 0.5, "effects largely different", "intermediate / uncertain"))]
fwrite(obs, file.path(OUT, "implied_rho_observed_traits.tsv"), sep = "\t")
options(width = 200); print(obs[order(-implied_rho), lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
