# 04_breeding_sim_calibrated.R
# Author: Benjamin Narh-Madey
#
# Simulation 2, rebuilt. Reported only as an illustration (Supplementary
# Note 3); see README for its four structural limits.
# Supersedes 02_breeding_program_sim.R, which was
# stopped: it set entry-mean H2 = 0.96 with every genetic effect on panel
# markers, so simulated GS accuracy was far above the observed 0.34.
#
# Calibration targets (fastigiata, hundred-seed weight; real data):
#   entry-mean H2 within a trial            0.98 (phenotype_twostage_20261126)
#   marker-captured h2 h2m = 0.25 (REML 0.46 over-predicts accuracy: PA143
#   0.50; 0.25 reproduces the observed 0.32, see 05_calibration_sweep.R)
#   predictive ability at N_train = 143     0.32 (same source)
# The gap between H2 (0.98) and marker-captured h2 (0.25) is genotype variance the
# markers do not capture. Its nature is unknown, so two scenarios:
#   A "untagged_heritable": an additive component not tagged by the panel,
#     transmitted under the infinitesimal model: RIL = (parent1 + parent2)/2
#     + N(0, Vu/2). Phenotypic selection can use it; GS cannot.
#   B "non_transmissible": a genotype-specific deviation redrawn at every
#     phenotyping event (genotype x season-like). Neither method can use it.
# Variance on the single-season phenotype scale (founders):
#   tagged additive Vt = 1 (nQTL = 50 causal panel markers, removed from the
#   SNP set, effects N(0,1), scaled); other genotype variance Vo; error Ve with
#   Vt / (Vt + Vo + Ve) = h2m = 0.25 and (Vt + Vo) / (Vt + Vo + Ve) = 0.98.
# Founders: 633 C2 lines (Precol, 12CS excluded), hets resolved at random,
#   markers with founder frequency 0.02-0.98 (7,358 in the reported run). 1 cM/Mb, Poisson
#   crossovers, no interference; RILs after five selfing generations.
# Cycle: 20 parents, 40 random crosses x 10 RILs = 400 candidates.
# Schemes (10 cycles):
#   PS         phenotype all 400 candidates, select top 20 on phenotype
#   GS143      GBLUP trained once on 143 random founders (today's C2 size)
#   GS633      GBLUP trained once on all 633 founders
#   GS633_upd  GS633 + 100 random phenotyped candidates added per cycle
#   GS_C1      GBLUP trained once on the 293 C1 lines (cross-subspecies; C1
#              phenotypes simulated with the same effects, i.e. rho = 1, best case)
# Response measured as the mean TRANSMISSIBLE genetic value of candidates
#   (tagged + untagged in A; tagged only in B), in founder SD units of that value.
# Calibration check per replicate: 5-fold CV predictive ability r(GEBV, y)
#   in the founders at N_train = 143 (compare with the observed 0.32).
# Equal-time comparison: with L_PS = k * L_GS, GS completes k cycles per PS
#   cycle; the break-even k is the smallest k at which GS gain after
#   k * c cycles reaches PS gain after c cycles (reported for c = 5).
suppressPackageStartupMessages({ library(data.table); library(rrBLUP); library(parallel) })
RNGkind("L'Ecuyer-CMRG"); set.seed(20261129)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
gf  <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(gf$genotfinal), marker)]
keep <- !is.na(map$chr) & !grepl("scaffold", map$chr)
Gm <- gf$genotfinal[, keep]; map <- map[keep]; o <- order(map$chr, map$pos); Gm <- Gm[, o]; map <- map[o]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(gf$accessions, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max); bad <- grepl("Preco|12CS", gf$accessions)
fix_inbred <- function(X) { X[is.na(X)] <- 2 * rbinom(sum(is.na(X)), 1, 0.5); h <- X == 1; X[h] <- 2 * rbinom(sum(h), 1, 0.5); X / 2 }
set.seed(20261129)
F2 <- fix_inbred(Gm[cl == 2 & !bad, ]); F1 <- fix_inbred(Gm[cl == 1 & !bad, ])
p2 <- colMeans(F2); ok <- p2 > 0.02 & p2 < 0.98; F2 <- F2[, ok]; F1 <- F1[, ok]; map <- map[ok]
chr_idx <- split(seq_len(nrow(map)), map$chr); posM <- map$pos / 1e8
cat("founders C2:", nrow(F2), " C1:", nrow(F1), " markers:", ncol(F2), "\n")
gamete <- function(h1, h2) { g <- h1
  for (ix in chr_idx) { pm <- posM[ix]; k <- rpois(1, max(pm) - min(pm))
    if (k == 0) { if (runif(1) < 0.5) g[ix] <- h2[ix]; next }
    br <- sort(runif(k, min(pm), max(pm))); seg <- findInterval(pm, br); use2 <- (seg %% 2 == 0) == (runif(1) < 0.5); g[ix][use2] <- h2[ix][use2] }
  g }
ril <- function(pa, pb) { a <- pa; b <- pb; for (gen in 1:5) { na <- gamete(a, b); nb <- gamete(a, b); a <- na; b <- nb }; a }
H2 <- 0.98; h2m <- 0.25;  # calibrated by 05_calibration_sweep.R: h2m 0.46 gave PA143 0.49-0.50 (outputs kept as *_h2m046.tsv); 0.25 gives 0.31 vs observed 0.32
 Vt <- 1; Tot <- Vt / h2m; Ve <- (1 - H2) * Tot; Vo <- Tot - Vt - Ve
cat(sprintf("variances: tagged %.2f other-genetic %.2f error %.3f\n", Vt, Vo, Ve))
fitpred <- function(Xtr, ytr, Xte) { ms <- mixed.solve(ytr, Z = Xtr); as.vector(Xte %*% ms$u) }
run_rep <- function(r, scen) {
  qtl <- sample.int(ncol(F2), 50); snp <- setdiff(seq_len(ncol(F2)), qtl); beta <- rnorm(50)
  ta <- function(X) as.vector(X[, qtl, drop = FALSE] %*% beta)
  sc <- sd(ta(F2)); beta <- beta / sc
  uF2 <- rnorm(nrow(F2), 0, sqrt(Vo)); uF1 <- rnorm(nrow(F1), 0, sqrt(Vo))      # untagged / other genotype values
  phen <- function(X, u) ta(X) + (if (scen == "untagged_heritable") u else rnorm(nrow(X), 0, sqrt(Vo))) + rnorm(nrow(X), 0, sqrt(Ve))
  merit <- function(X, u) ta(X) + (if (scen == "untagged_heritable") u else 0)
  yF2 <- phen(F2, uF2); yF1 <- phen(F1, uF1)
  # calibration check: founder CV at N_train = 143
  f <- sample(rep(1:5, length.out = nrow(F2))); cal <- mean(sapply(1:5, function(k) { te <- which(f == k); tr <- sample(which(f != k), 143)
    cor(fitpred(F2[tr, snp], yF2[tr], F2[te, snp]), yF2[te]) }))
  m0 <- merit(F2, uF2); mu0 <- mean(m0); sd0 <- sd(m0)
  i143 <- sample.int(nrow(F2), 143)
  mods <- list(GS143 = mixed.solve(yF2[i143], Z = F2[i143, snp])$u, GS633 = mixed.solve(yF2, Z = F2[, snp])$u, GS_C1 = mixed.solve(yF1, Z = F1[, snp])$u)
  out <- list()
  for (scheme in c("PS", "GS143", "GS633", "GS633_upd", "GS_C1")) {
    cand <- F2; u <- uF2; trX <- F2[, snp]; trY <- yF2; uh <- if (scheme %in% names(mods)) mods[[scheme]] else mods$GS633
    for (cyc in 0:10) {
      m <- merit(cand, u); pred <- if (scheme == "PS") NULL else as.vector(cand[, snp] %*% uh)
      out[[length(out) + 1]] <- data.table(scenario = scen, rep = r, scheme, cycle = cyc, gain = (mean(m) - mu0) / sd0, sd_merit = sd(m) / sd0,
        acc = if (is.null(pred)) NA_real_ else cor(pred, m), cal_PA143 = cal)
      if (cyc == 10) break
      score <- if (scheme == "PS") phen(cand, u) else pred
      sel <- order(-score)[1:20]; par <- cand[sel, ]; upar <- u[sel]
      pr <- t(replicate(40, sample.int(20, 2)))
      kids <- lapply(seq_len(40), function(k) { X <- t(replicate(10, ril(par[pr[k, 1], ], par[pr[k, 2], ])))
        list(X = X, u = (upar[pr[k, 1]] + upar[pr[k, 2]]) / 2 + rnorm(10, 0, sqrt(Vo / 2))) })
      cand <- do.call(rbind, lapply(kids, `[[`, "X")); u <- unlist(lapply(kids, `[[`, "u"))
      if (scheme == "GS633_upd") { i <- sample.int(nrow(cand), 100); trX <- rbind(trX, cand[i, snp]); trY <- c(trY, phen(cand[i, , drop = FALSE], u[i])); uh <- mixed.solve(trY, Z = trX)$u }
    }
  }
  cat(scen, "rep", r, "cal PA143 =", round(cal, 3), "\n"); rbindlist(out)
}
jobs <- CJ(scen = c("untagged_heritable", "non_transmissible"), r = 1:10)
res <- rbindlist(mclapply(seq_len(nrow(jobs)), function(j) run_rep(jobs$r[j], jobs$scen[j]), mc.cores = 8, mc.preschedule = FALSE))
fwrite(res, file.path(OUT, "breeding_sim_calibrated_replicates.tsv"), sep = "\t")
bc <- res[, .(gain = mean(gain), gain_lo = quantile(gain, .025), gain_hi = quantile(gain, .975), acc = mean(acc), sd_merit = mean(sd_merit)), by = .(scenario, scheme, cycle)]
fwrite(bc, file.path(OUT, "breeding_sim_calibrated_by_cycle.tsv"), sep = "\t")
cal <- res[cycle == 0 & scheme == "PS", .(cal_PA143_mean = mean(cal_PA143), cal_lo = min(cal_PA143), cal_hi = max(cal_PA143), observed = 0.32), by = scenario]
fwrite(cal, file.path(OUT, "breeding_sim_calibration_check.tsv"), sep = "\t")
# equal-time break-even: smallest k in 1..2 (grid 0.1, linear interpolation in cycles) with GS gain at k*5 cycles >= PS gain at 5 cycles
gi <- function(g, x) approx(0:10, g, xout = x)$y
be <- bc[, { ps5 <- gain[scheme == "PS" & cycle == 5]
  rbindlist(lapply(setdiff(unique(scheme), "PS"), function(s) { g <- gain[scheme == s][order(cycle[scheme == s])]; ks <- seq(0.5, 2, 0.05)
    hit <- ks[sapply(ks, function(k) gi(g, 5 * k) >= ps5)]
    data.table(scheme = s, PS_gain_5cyc = ps5, GS_gain_5cyc = gi(g, 5), GS_gain_10cyc = gi(g, 10), breakeven_cycle_ratio = if (length(hit)) min(hit) else NA_real_) })) }, by = scenario]
fwrite(be, file.path(OUT, "breeding_sim_calibrated_breakeven.tsv"), sep = "\t")
options(width = 200); print(cal); print(be[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])
print(bc[cycle %in% c(1, 5, 10), .(scenario, scheme, cycle, gain = round(gain, 2), acc = round(acc, 2), sd = round(sd_merit, 2))])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_04.txt"))
