# 01_season_effect_robustness.R
# Author: Benjamin Narh-Madey
#
# Robustness of finding 1 (genotype x season variance >= genotype variance).
# Primary result: lme4 two-season model with a common residual
# (Aim2/phenotype_twostage_20261126). Complementary checks:
#  (a) sommer REML with a separate residual variance per season, so a noisier
#      season cannot inflate s2GxS; random G, G:season, season:rep,
#      season:rep:block. r_B = s2G / (s2G + s2GxS).
#  (b) model-free: Spearman rank correlation between S1 and S2 single-trial
#      BLUEs of the same lines, with 1,000-line bootstrap 95% CI; and top-20%
#      retention = share of the S1 top 20% still in the S2 top 20% (0.20 is
#      the expectation if seasons were unrelated), with bootstrap CI.
suppressPackageStartupMessages({ library(data.table); library(sommer) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "robustness_20261127")
d <- fread(file.path(P, "Aim2", "phenotype_met_2026", "long_agronomic.tsv"))
d[, value := suppressWarnings(as.numeric(value))]; d[, env := paste(season, cycle, sep = "_")]
pm <- d[, .(m = mean(value, na.rm = TRUE)), by = .(env, plot)]; d <- merge(d, pm, by = c("env", "plot"))
d <- d[is.finite(value) & !(is.finite(m) & m == 0)]
d <- d[!(cycle == "LC" & treatment == "T39")]
TR <- c("DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct")
res_a <- list()
for (cy in c("SC", "LC")) for (tr in TR) {
  x <- d[cycle == cy & trait == tr]
  x[, `:=`(G = factor(treatment), season = factor(season), GS = factor(paste(treatment, season)), srep = factor(paste(season, rep)), sblk = factor(paste(season, rep, block)))]
  x[, value_s := value / sd(value)]
  m <- tryCatch(mmer(value_s ~ season, random = ~ G + GS + srep + sblk, rcov = ~ vsr(dsr(season), units), data = x, verbose = FALSE, dateWarning = FALSE),
                error = function(e) { cat("sommer error", cy, tr, conditionMessage(e), "\n"); NULL })
  if (is.null(m)) next
  vc <- summary(m)$varcomp; nm <- rownames(vc)
  g <- vc[grepl("^G\\.", nm), "VarComp"][1]; gs <- vc[grepl("^GS\\.", nm), "VarComp"][1]
  e1 <- vc[grepl("S1:units", nm), "VarComp"][1]; e2 <- vc[grepl("S2:units", nm), "VarComp"][1]
  res_a[[length(res_a) + 1]] <- data.table(cycle = cy, trait = tr, s2G = g, s2GxS = gs, s2e_S1 = e1, s2e_S2 = e2, r_B_hetres = g / (g + gs))
}
res_a <- rbindlist(res_a)
prim <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "two_season_variance_components.tsv"))[, .(cycle, trait, r_B_lme4 = r_B)]
res_a <- merge(res_a, prim, by = c("cycle", "trait"))
fwrite(res_a, file.path(OUT, "season_hetres_sommer.tsv"), sep = "\t")

b1 <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_blues.tsv"))
b1[, `:=`(season = substr(env, 1, 2), cycle = substr(env, 4, 5))]
w <- dcast(b1[trait %in% TR & !(cycle == "LC" & treatment == "T39")], cycle + trait + treatment ~ season, value.var = "BLUE")[complete.cases(S1, S2)]
top_ret <- function(a, b) { k <- ceiling(0.2 * length(a)); length(intersect(order(-a)[1:k], order(-b)[1:k])) / k }
res_b <- w[, { n <- .N; sp <- cor(S1, S2, method = "spearman"); tr <- top_ret(S1, S2)
  bs <- replicate(1000, { i <- sample.int(n, n, replace = TRUE); c(cor(S1[i], S2[i], method = "spearman"), top_ret(S1[i], S2[i])) })
  .(n = n, spearman = sp, sp_lo = quantile(bs[1, ], .025), sp_hi = quantile(bs[1, ], .975),
    top20_retention = tr, top_lo = quantile(bs[2, ], .025), top_hi = quantile(bs[2, ], .975)) }, by = .(cycle, trait)]
fwrite(res_b, file.path(OUT, "season_rank_retention.tsv"), sep = "\t")
options(width = 200)
print(res_a[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
print(res_b[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_01.txt"))
