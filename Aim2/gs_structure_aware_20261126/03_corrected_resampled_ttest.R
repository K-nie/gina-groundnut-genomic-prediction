# 03_corrected_resampled_ttest.R
# Author: Benjamin Narh-Madey
#
# The 95% intervals in 01 and 02 are percentiles over CV repeats. Repeats
# re-split the same lines, so their spread omits between-sample variance and
# the intervals are too narrow (pseudoreplication). This script applies the
# corrected resampled t-test (Nadeau & Bengio 2003; Bouckaert & Frank 2004)
# to the fold-level paired difference d = within - cross:
#   var_corr = (1/J + n_test/n_train) * s^2,  J = repeats x folds,
#   t = mean(d) / sqrt(var_corr),  df = J - 1.
# Two-sided p, corrected 95% CI, and Holm adjustment within each design.
suppressPackageStartupMessages(library(data.table))
P <- "./Aim2/gs_structure_aware_20261126"
nb <- function(d, nte, ntr) { d <- d[is.finite(d)]; J <- length(d); v <- (1 / J + mean(nte) / mean(ntr)) * var(d)
  m <- mean(d); se <- sqrt(v); t <- m / se; q <- qt(.975, J - 1)
  list(J = J, mean_d = m, ci_lo = m - q * se, ci_hi = m + q * se, p = 2 * pt(-abs(t), J - 1)) }
a <- fread(file.path(P, "structure_aware_cv_folds.tsv"))[, nb(within - cross, n_test, n_train), by = .(trait, target)][, design := "paired_pooled_cycles"]
b <- fread(file.path(P, "within_cycle_deconfounded_folds.tsv"))[, nb(within - cross, n_test, n_train), by = .(trait, cycle, target)][, design := "within_one_trial"]
r <- rbind(a, b, fill = TRUE)
r[, p_holm := p.adjust(p, "holm"), by = design]
fwrite(r, file.path(P, "corrected_resampled_ttest.tsv"), sep = "\t")
print(r[, .(tests = .N, d_pos = sum(mean_d > 0), ci_excl0 = sum(ci_lo > 0), holm_lt05 = sum(p_holm < .05), mean_d = round(mean(mean_d), 3)), by = design])
options(width = 200); print(r[ci_lo > 0, .(design, trait, cycle, target, mean_d = round(mean_d, 2), ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2), p = signif(p, 2), p_holm = signif(p_holm, 2))])
