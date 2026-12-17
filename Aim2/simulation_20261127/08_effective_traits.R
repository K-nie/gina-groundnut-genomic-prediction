# 08_effective_traits.R
# Author: Benjamin Narh-Madey
# Effective number of independent traits among the 13 traits in the pooled ratio
# (Li & Ji 2005; Nyholt 2004), from within-subspecies phenotypic correlations of y_c
# on the cleaned data (round-5 review: the 8-11 used in 07 had no script).
suppressPackageStartupMessages(library(data.table))
P <- "."
TR <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
p <- fread(file.path(P, "Aim2", "analysis_inputs_20261126", "phenotypes_long.tsv"))[cluster %in% c("C1", "C2") & trait %in% TR]
p <- p[order(geno, cycle == "LC")][, .SD[1], by = .(geno, trait)]
out <- rbindlist(lapply(c("C1", "C2"), function(cl) {
  w <- dcast(p[cluster == cl], geno ~ trait, value.var = "y_c"); R <- cor(as.matrix(w[, -1]), use = "pairwise.complete.obs")
  ev <- eigen(R, only.values = TRUE)$values; M <- ncol(R)
  data.table(cluster = cl, n_traits = M, li_ji = sum((ev >= 1) + (abs(ev) - floor(abs(ev)))), nyholt = 1 + (M - 1) * (1 - var(ev) / M)) }))
print(out); fwrite(out, file.path(P, "Aim2", "simulation_20261127", "effective_traits.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(P, "Aim2", "simulation_20261127", "sessionInfo_08.txt"))
