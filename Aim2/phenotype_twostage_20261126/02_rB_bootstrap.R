# Parametric-bootstrap 95% intervals for the type-B genetic correlation r_B = s2G / (s2G + s2GxS)
# from the same two-season model as 01_two_season_mixed_models.R. Run from this folder.
suppressPackageStartupMessages({library(data.table); library(lme4)})
set.seed(20261215); NSIM <- 500
d <- fread("../phenotype_met_2026/long_agronomic.tsv")
d[, value := suppressWarnings(as.numeric(value))]
d[, env := paste(season, cycle, sep = "_")]
pm <- d[, .(m = mean(value, na.rm = TRUE)), by = .(env, plot)]
d <- merge(d, pm, by = c("env", "plot"))
d <- d[is.finite(value) & !(is.finite(m) & m == 0)]
d[, `:=`(G = factor(treatment), rep = factor(rep), block = factor(paste(rep, block)), season = factor(season))]
ctrl <- lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4))
vc0 <- fread("two_season_variance_components.tsv")
rb <- function(m) { v <- as.data.frame(VarCorr(m)); g <- v$vcov[v$grp == "G"]; gs <- v$vcov[v$grp == "GS"]
  if (g + gs <= 0) 0 else g / (g + gs) }
out <- list()
for (i in seq_len(nrow(vc0))) {
  cy <- vc0$cycle[i]; tr <- vc0$trait[i]
  x <- d[cycle == cy & trait == tr]; if (cy == "LC") x <- x[treatment != "T39"]
  x[, `:=`(GS = interaction(G, season, drop = TRUE), srep = interaction(season, rep, drop = TRUE),
           sblk = interaction(season, block, drop = TRUE))]
  mr <- lmer(value ~ season + (1|G) + (1|GS) + (1|srep) + (1|sblk), x, REML = TRUE, control = ctrl)
  b <- bootMer(mr, rb, nsim = NSIM, type = "parametric", use.u = FALSE)
  ci <- quantile(b$t[, 1], c(0.025, 0.975), na.rm = TRUE)
  out[[i]] <- data.table(cycle = cy, trait = tr, r_B = rb(mr), r_B_file = vc0$r_B[i], lo = ci[[1]], hi = ci[[2]],
                         n_ok = sum(is.finite(b$t[, 1])))
  print(out[[i]])
}
res <- rbindlist(out)
fwrite(res, "rB_bootstrap_ci.tsv", sep = "\t")
writeLines(capture.output(sessionInfo()), "sessionInfo_02.txt")
