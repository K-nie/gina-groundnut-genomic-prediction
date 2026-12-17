# 02_within_cycle_deconfounded.R
# Author: Benjamin Narh-Madey
#
# Control for 01_structure_aware_gs.R. Subspecies and trial are confounded
# (LC: 81 C1 / 20 C2; SC: 17 C1 / 166 C2), so a cross-subspecies training set
# in 01 is also mostly a different-trial training set. Here every training and
# test line comes from the SAME cycle:
#   LC: target C1 (81 lines); within = 20 random other C1-LC lines,
#       cross = the 20 C2-LC lines
#   SC: target C2 (166 lines); within = 17 random other C2-SC lines,
#       cross = the 17 C1-SC lines
# Test lines: 5 folds of the target group x 50 repeats; within and cross
# predict the same fold. Accuracy = Pearson r(GEBV, y_c) per fold, averaged per
# repeat; 95% interval = percentiles over repeats.
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261127)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_structure_aware_20261126")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); G <- readRDS(file.path(IN, "geno_phenotyped_lines.rds"))$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
pred <- function(tr, te, y) { ms <- mixed.solve(y[tr], K = G[tr, tr]); as.vector(G[te, tr] %*% solve(G[tr, tr] + diag(1e-6, length(tr)), ms$u)) }
out <- list()
for (trt in TRAITS) for (cy in c("LC", "SC")) {
  d <- ph[trait == trt & cycle == cy & is.finite(y_c) & cluster %in% c("C1", "C2")]
  y <- setNames(d$y_c, d$geno)
  tgt <- if (cy == "LC") "C1" else "C2"; T_ids <- d[cluster == tgt]$geno; O_ids <- d[cluster != tgt]$geno
  ntr <- length(O_ids)
  for (r in 1:50) { f <- sample(rep(1:5, length.out = length(T_ids)))
    for (k in 1:5) { te <- T_ids[f == k]; wi <- sample(T_ids[f != k], ntr)
      out[[length(out) + 1]] <- data.table(trait = trt, cycle = cy, target = tgt, rep = r, n_train = ntr, n_test = length(te),
        within = cor(pred(wi, te, y), y[te]), cross = cor(pred(O_ids, te, y), y[te])) } }
}
o <- rbindlist(out); pr <- o[, .(within = mean(within, na.rm = TRUE), cross = mean(cross, na.rm = TRUE)), by = .(trait, cycle, target, rep, n_train)]
pr[, d := within - cross]
s <- pr[, .(n_train = n_train[1], within = mean(within), cross = mean(cross), d = mean(d),
            d_lo = quantile(d, .025), d_hi = quantile(d, .975)), by = .(trait, cycle, target)]
fwrite(o, file.path(OUT, "within_cycle_deconfounded_folds.tsv"), sep = "\t")
fwrite(s, file.path(OUT, "within_cycle_deconfounded_summary.tsv"), sep = "\t")
options(width = 200); print(s[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
cat("d > 0 with interval excluding 0:", s[d_lo > 0, .N], "of", nrow(s), "\n")
