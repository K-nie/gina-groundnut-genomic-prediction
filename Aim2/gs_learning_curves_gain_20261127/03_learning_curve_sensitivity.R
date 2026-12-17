# 03_learning_curve_sensitivity.R
# Author: Benjamin Narh-Madey
#
# Round-1 review: the Daetwyler fit in 01 fixed h2 at the REML genomic h2 and
# fitted only Me; with flat observed curves the ceiling, not the data, set
# the extrapolation. Here, for seed and pod weight in each subspecies:
#   (a) fixed-h2 fit (as in 01), (b) free fit of h2 and Me (h2 in [0.01, 1]),
# each with a bootstrap over the 30 learning-curve repeats (500 resamples)
# for PA at N = 300 and 500, and the break-even L_PS/L_GS = H2 / PA
# (r_PS = sqrt(H2), r_GS = PA / sqrt(H2)), H2 as in 02.
suppressPackageStartupMessages(library(data.table))
set.seed(20261129)
P <- "./Aim2/gs_learning_curves_gain_20261127"
raw <- fread(file.path(P, "learning_curve_raw.tsv"))[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g")]
fx <- fread(file.path(P, "daetwyler_fit_extrapolation.tsv")); H2t <- unique(fread(file.path(P, "gain_seed_pod_weight.tsv"))[, .(trait, subspecies, H2)])
curve <- function(N, h2, Me) sqrt(h2) * sqrt(N * h2 / (N * h2 + Me))
fitone <- function(dd, h2fix) {
  a <- tryCatch(coef(nls(PA ~ curve(N, h2fix, Me), dd, start = list(Me = 100), lower = list(Me = 1), upper = list(Me = 1e6), algorithm = "port")), error = function(e) c(Me = NA))
  b <- tryCatch(coef(nls(PA ~ curve(N, h2, Me), dd, start = list(h2 = h2fix, Me = 100), lower = list(h2 = 0.01, Me = 1), upper = list(h2 = 1, Me = 1e6), algorithm = "port")), error = function(e) c(h2 = NA, Me = NA))
  c(fix300 = curve(300, h2fix, a[["Me"]]), fix500 = curve(500, h2fix, a[["Me"]]), free300 = curve(300, b[["h2"]], b[["Me"]]), free500 = curve(500, b[["h2"]], b[["Me"]]), h2_free = b[["h2"]], Me_free = b[["Me"]], Me_fix = a[["Me"]])
}
out <- list()
for (k in seq_len(nrow(fx[trait %in% raw$trait]))) {
  f <- fx[trait %in% raw$trait][k]; d <- raw[trait == f$trait & subspecies == f$subspecies]; H2 <- H2t[trait == f$trait & subspecies == f$subspecies]$H2
  pt <- fitone(d[, .(PA = mean(r, na.rm = TRUE)), by = N], f$h2_genomic)
  reps <- unique(d$rep)
  bs <- t(replicate(500, { s <- sample(reps, replace = TRUE); db <- rbindlist(lapply(s, function(x) d[rep == x])); fitone(db[, .(PA = mean(r, na.rm = TRUE)), by = N], f$h2_genomic) }))
  q <- function(v) quantile(v, c(.025, .975), na.rm = TRUE)
  row <- data.table(trait = f$trait, subspecies = f$subspecies, H2 = H2, PA_now = f$PA_obs_max, N_now = f$N_obs_max, h2_fixed = f$h2_genomic, h2_free = pt[["h2_free"]], Me_fixed = pt[["Me_fix"]], Me_free = pt[["Me_free"]])
  for (nm in c("fix300", "fix500", "free300", "free500")) { ci <- q(bs[, nm]); row[, paste0("PA_", nm) := pt[[nm]]]; row[, paste0("PA_", nm, "_lo") := ci[1]]; row[, paste0("PA_", nm, "_hi") := ci[2]]
    row[, paste0("breakeven_", nm) := H2 / pt[[nm]]]; row[, paste0("breakeven_", nm, "_lo") := H2 / ci[2]]; row[, paste0("breakeven_", nm, "_hi") := H2 / ci[1]] }
  row[, `:=`(breakeven_now = H2 / PA_now)]
  out[[k]] <- row
}
out <- rbindlist(out); fwrite(out, file.path(P, "learning_curve_sensitivity.tsv"), sep = "\t")
options(width = 250); print(out[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
