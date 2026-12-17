# 02_breeding_program_sim.R
# Author: Benjamin Narh-Madey
#
# Simulation 2: does genomic selection (GS) out-gain phenotypic selection (PS)
# per year in a fastigiata breeding programme, and how much does training on
# the other subspecies cost? Validates the analytic break-even cycle-length
# ratios in Aim2/gs_learning_curves_gain_20261127 with a forward simulation
# that includes real-founder LD, recombination, loss of genetic variance under
# selection and decay of prediction accuracy.
#
# Founders: all genotyped K = 3 cluster C2 (fastigiata) lines excluding Precol
#   and 12CS (Aim1/reproducibility_2026/genotfinal.rds); heterozygous calls are
#   resolved to a random homozygote so founders are inbred. C1 (hypogaea) lines
#   serve only as a cross-subspecies training set.
# Genome: markers on the 20 diploid-reference chromosomes, positions in bp;
#   recombination 1 cM/Mb (the convention used for the LD analyses;
#   sensitivity is not run here); crossovers per meiosis ~ Poisson(chromosome
#   length in Morgans), uniform positions (no interference).
# Trait: nQTL causal markers (removed from the SNP panel), effects N(0,1),
#   identical in both subspecies (rho = 1); founder genetic variance scaled to 1.
#   Entry-mean heritability H2 sets the phenotypic noise.
#   Scenarios: (H2 = 0.96, nQTL = 50) mimics hundred-seed weight;
#   (H2 = 0.50, nQTL = 200) a moderately heritable polygenic trait.
# Cycle: 20 parents -> 40 random crosses -> 10 recombinant inbred lines per
#   cross by five generations of selfing = 400 candidates.
#   PS     : all 400 phenotyped, top 20 by phenotype become parents.
#   GS_once: GBLUP trained once on the founders' phenotypes; candidates
#            selected on GEBV; no retraining.
#   GS_upd : as GS_once, plus 100 random candidates per cycle are phenotyped
#            and added to the training set.
#   GS_C1  : GBLUP trained once on C1 (hypogaea) lines only.
# GBLUP = ridge regression on markers (rrBLUP::mixed.solve, Z = markers).
# 10 cycles x 10 replicates per scenario. Output: mean true genetic value of
# candidates per cycle (in founder genetic SD units), accuracy r(GEBV, g),
# genetic SD. Per-year gain is derived in the summary for L_PS = 4 years and
# L_GS = 4, 2 and 1.33 years (ratios 1, 2, 3).
suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })
set.seed(20261128)
P   <- "."
OUT <- file.path(P, "Aim2", "simulation_20261127")
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(gf$genotfinal), marker)]
keep <- !is.na(map$chr) & !grepl("scaffold", map$chr)
Gm <- gf$genotfinal[, keep]; map <- map[keep]; o <- order(map$chr, map$pos); Gm <- Gm[, o]; map <- map[o]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(gf$accessions, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max); bad <- grepl("Preco|12CS", gf$accessions)
fix_inbred <- function(X) { X[is.na(X)] <- 2 * rbinom(sum(is.na(X)), 1, 0.5); h <- X == 1; X[h] <- 2 * rbinom(sum(h), 1, 0.5); X / 2 }  # 0/1 allele
F2 <- fix_inbred(Gm[cl == 2 & !bad, ]); F1 <- fix_inbred(Gm[cl == 1 & !bad, ])
p2 <- colMeans(F2); ok <- p2 > 0.02 & p2 < 0.98; F2 <- F2[, ok]; F1 <- F1[, ok]; map <- map[ok]
chr_idx <- split(seq_len(nrow(map)), map$chr); posM <- map$pos / 1e8   # Morgans at 1 cM/Mb
cat("founders C2:", nrow(F2), " C1:", nrow(F1), " markers:", ncol(F2), "\n")
gamete <- function(h1, h2) { g <- h1
  for (ix in chr_idx) { pm <- posM[ix]; L <- max(pm) - min(pm); k <- rpois(1, L)
    if (k == 0) { if (runif(1) < 0.5) g[ix] <- h2[ix]; next }
    br <- sort(runif(k, min(pm), max(pm))); seg <- findInterval(pm, br); start2 <- runif(1) < 0.5
    use2 <- (seg %% 2 == 0) == start2; g[ix][use2] <- h2[ix][use2] }
  g }
ril <- function(pa, pb) { a <- pa; b <- pb; for (gen in 1:5) { na <- gamete(a, b); nb <- gamete(a, b); a <- na; b <- nb }; a }  # haplotype pair -> fixed after 5 selfs (approx.)
gebv_fit <- function(Xtr, ytr) { ms <- mixed.solve(ytr, Z = Xtr); list(u = ms$u, b = ms$beta, mu_x = 0) }
run_rep <- function(nQTL, H2) {
  qtl <- sample.int(ncol(F2), nQTL); snp <- setdiff(seq_len(ncol(F2)), qtl); beta <- rnorm(nQTL)
  gv <- function(X) as.vector(X[, qtl, drop = FALSE] %*% beta)
  g0 <- gv(F2); sc <- sd(g0); beta <- beta / sc; g0 <- gv(F2); mu0 <- mean(g0)
  ve <- (1 - H2) / H2                        # founder genetic variance = 1
  phen <- function(X) gv(X) + rnorm(nrow(X), 0, sqrt(ve))
  yF2 <- phen(F2); yF1 <- phen(F1)
  m_once <- gebv_fit(F2[, snp], yF2); m_c1 <- gebv_fit(F1[, snp], yF1)
  res <- list()
  for (scheme in c("PS", "GS_once", "GS_upd", "GS_C1")) {
    cand <- F2; candY <- yF2; trX <- F2[, snp]; trY <- yF2; mod <- if (scheme == "GS_C1") m_c1 else m_once
    for (cyc in 0:10) {
      g <- gv(cand)
      pred <- if (scheme == "PS") NA else as.vector(cand[, snp] %*% mod$u)
      res[[length(res) + 1]] <- data.table(scheme, cycle = cyc, mean_g = mean(g) - mu0, sd_g = sd(g),
                                           acc = if (scheme == "PS" || cyc == 0) NA_real_ else cor(pred, g))
      if (cyc == 10) break
      score <- if (scheme == "PS" || cyc == 0) { if (cyc == 0) candY else phen(cand) } else pred
      par <- cand[order(-score)[1:20], ]
      pairs <- t(replicate(40, sample.int(20, 2)))
      cand <- do.call(rbind, lapply(seq_len(40), function(k) t(replicate(10, ril(par[pairs[k, 1], ], par[pairs[k, 2], ])))))
      if (scheme == "GS_upd") { i <- sample.int(nrow(cand), 100); trX <- rbind(trX, cand[i, snp]); trY <- c(trY, phen(cand[i, ])); mod <- gebv_fit(trX, trY) }
    }
  }
  rbindlist(res)
}
grid <- data.table(label = c("seed_weight_like", "polygenic_moderate_H2"), nQTL = c(50, 200), H2 = c(0.96, 0.50))
all <- list()
for (s in seq_len(nrow(grid))) for (r in 1:10) {
  x <- run_rep(grid$nQTL[s], grid$H2[s]); x[, `:=`(scenario = grid$label[s], rep = r)]; all[[length(all) + 1]] <- x
  cat(grid$label[s], "rep", r, "done\n")
}
all <- rbindlist(all); fwrite(all, file.path(OUT, "breeding_sim_replicates.tsv"), sep = "\t")
sm <- all[, .(mean_g = mean(mean_g), sd_g = mean(sd_g), acc = mean(acc, na.rm = TRUE)), by = .(scenario, scheme, cycle)]
fwrite(sm, file.path(OUT, "breeding_sim_by_cycle.tsv"), sep = "\t")
# gain over 10 cycles and per year at L_PS = 4 y
g10 <- all[cycle == 10, .(gain10 = mean(mean_g), lo = quantile(mean_g, .025), hi = quantile(mean_g, .975)), by = .(scenario, scheme)]
L_PS <- 4; ps <- g10[scheme == "PS", .(scenario, gain_PS = gain10)]
g10 <- merge(g10, ps, by = "scenario")
g10[, per_cycle_ratio_vs_PS := gain10 / gain_PS]
g10[, breakeven_L_ratio := ifelse(scheme == "PS", 1, 1 / per_cycle_ratio_vs_PS)]
for (Lr in c(1, 2, 3)) g10[, paste0("gain_per_year_Lratio", Lr) := ifelse(scheme == "PS", gain10 / (10 * L_PS), gain10 / (10 * L_PS / Lr))]
fwrite(g10, file.path(OUT, "breeding_sim_summary.tsv"), sep = "\t")
options(width = 200); print(g10[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 3) else z)])
print(sm[cycle %in% c(1, 5, 10) & scheme != "PS", .(scenario, scheme, cycle, acc = round(acc, 2), sd_g = round(sd_g, 2))])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_02.txt"))
