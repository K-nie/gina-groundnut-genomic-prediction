# 01_core_out_of_season_validation.R
# Author: Benjamin Narh-Madey
#
# Question: does a trait-aware core capture more agronomic spread than the
# GINA core (Condé et al. 2023) when it is judged on data it was NOT built on?
#
# The earlier comparison (Aim2/trait_aware_core_2026) selected on S1+S2 mean
# BLUEs of 8 traits and then scored the cores on the same 8 traits, so the
# +31% was partly guaranteed by construction. Here:
#   selection data : season-1 (S1) single-trial BLUEs of the 8 traits scored in
#                    both seasons (DFF, DM, PHM_cm, PL_mm, PW_mm, SL_mm, SW_mm,
#                    SHpct), z-scored within cycle
#   validation data: (a) season-2 (S2) single-trial BLUEs of the same 8 traits
#                    (independent season, independent plots);
#                    (b) S2-only traits never used in selection (hundred-seed
#                    weight, hundred-pod weight, plot pod and seed weight,
#                    days to 50% flowering)
# Objective (unchanged from the original): score = 0.5 x mean pairwise IBS
# distance + 0.5 x mean pairwise trait Euclidean distance; unphenotyped pairs
# contribute 0 to the trait part. Forward greedy from the 116 breeder-nominated
# lines to K = 300, then backward elimination to 250 and 200 (nested); Precol
# lines excluded. A marker-only greedy (trait weight 0) is run as a control.
# Comparators: GINA cores set300/250/200 (Coresets.xlsx) and 1,000 random cores
# per K that keep the 116 breeder lines and exclude Precol.
# Metric: sum over validation traits of the variance of the z-scored values
# among the phenotyped members of a core; reported with the number of
# phenotyped members and the percentile within the random-core null.
suppressPackageStartupMessages({ library(data.table); library(openxlsx) })
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim2", "core_validation_20261126")
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
Gm <- gf$genotfinal; nm <- gf$accessions
cm <- colMeans(Gm, na.rm = TRUE); na <- which(is.na(Gm), arr.ind = TRUE); if (nrow(na)) Gm[na] <- cm[na[, 2]]
IBS <- as.matrix(dist(Gm, method = "manhattan")) / (2 * ncol(Gm)); dimnames(IBS) <- list(nm, nm)

cs <- as.data.table(read.xlsx(file.path(P, "Coresets.xlsx"), sheet = "Coresets", check.names = FALSE))
setnames(cs, make.names(colnames(cs)))
gina <- list(`300` = cs$name[cs$set300 %in% 1], `250` = cs$name[cs$set250 %in% 1], `200` = cs$name[cs$set200 %in% 1])
removed <- c("Gh2-42_GhaII-OBOLO","Gh2-49_GhaII-AGBEYEYE","Sn-10_Sen-H75-0","Ug-12_Oug-SERENUT 8R UG",
             "Gh1-38_Gha-KPANIELLI","Ml-48_ Mal-ICGVIS 14877","Tg-12_Tog-HG12")
breeder <- intersect(setdiff(cs$name[cs$breederstpop10 %in% 1], removed), nm)
precol <- grep("Preco", nm, value = TRUE)
cat("breeder lines:", length(breeder), " Precol:", length(precol), "\n")

br <- fread(file.path(P, "Aim2", "accession_bridge_corrected_20261126", "accession_bridge_corrected.tsv"))[geno_name_corrected != ""]
b1 <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "single_trial_blues.tsv"))
b1[, `:=`(season = substr(env, 1, 2), cycle = substr(env, 4, 5))]
b1 <- merge(b1, br[, .(cycle, treatment = T_code, geno = geno_name_corrected)], by = c("cycle", "treatment"))
b1[, z := (BLUE - mean(BLUE)) / sd(BLUE), by = .(env, trait)]
b1 <- b1[, .SD[1], by = .(geno, season, trait)]          # the one line entered in both cycles: keep one record
SHARED <- c("DFF","DM","PHM_cm","PL_mm","PW_mm","SL_mm","SW_mm","SHpct")
S2ONLY <- c("Hundred_SeedWgt_g","Hundred_PodWgt_g","PlotPodWgt_g","PlotSeedWgt_g","D50pcF")
wide <- function(s, tr) { w <- dcast(b1[season == s & trait %in% tr], geno ~ trait, value.var = "z"); m <- as.matrix(w[, -1]); rownames(m) <- w$geno; m }
sel <- wide("S1", SHARED); val_same <- wide("S2", SHARED); val_new <- wide("S2", intersect(S2ONLY, unique(b1[season == "S2"]$trait)))

PH <- matrix(0, length(nm), length(nm), dimnames = list(nm, nm))
selc <- sel; selc[is.na(selc)] <- 0
ix <- intersect(rownames(selc), nm)
PH[ix, ix] <- as.matrix(dist(selc[ix, ])) / ncol(selc)

greedy <- function(K, wP) {
  D <- 0.5 * IBS + wP * PH
  cur <- match(breeder, nm); pool <- setdiff(seq_along(nm), c(cur, match(precol, nm)))
  s <- colSums(D[cur, , drop = FALSE])
  while (length(cur) < K) { j <- pool[which.max(s[pool])]; cur <- c(cur, j); pool <- setdiff(pool, j); s <- s + D[j, ] }
  out <- list(); out[[as.character(K)]] <- nm[cur]
  for (k2 in c(250, 200)) {
    while (length(cur) > k2) {
      rem <- setdiff(cur, match(breeder, nm)); contrib <- sapply(rem, function(j) sum(D[setdiff(cur, j), j]))
      cur <- setdiff(cur, rem[which.min(contrib)])
    }
    out[[as.character(k2)]] <- nm[cur]
  }
  out
}
ta <- greedy(300, 0.5); mo <- greedy(300, 0)

spread <- function(members, V) { m <- intersect(members, rownames(V)); v <- V[m, , drop = FALSE]
  c(n_pheno = length(m), spread = sum(apply(v, 2, var, na.rm = TRUE))) }
res <- list(); nulls <- list()
for (K in c("300", "250", "200")) {
  cores <- list(trait_aware_S1 = ta[[K]], marker_only_greedy = mo[[K]], GINA = intersect(gina[[K]], nm))
  rnd <- replicate(1000, c(breeder, sample(setdiff(nm, c(breeder, precol)), as.integer(K) - length(breeder))), simplify = FALSE)
  for (vn in c("S2_same_traits", "S2_new_traits", "S1_selection_traits")) {
    V <- switch(vn, S2_same_traits = val_same, S2_new_traits = val_new, S1_selection_traits = sel)
    nd <- t(sapply(rnd, spread, V = V)); nulls[[paste(K, vn)]] <- data.table(K = K, validation = vn, nd)
    for (cn in names(cores)) {
      s <- spread(cores[[cn]], V)
      res[[length(res) + 1]] <- data.table(K = as.integer(K), validation = vn, core = cn, n_pheno = s["n_pheno"], spread = s["spread"],
        null_mean = mean(nd[, "spread"]), null_pct = mean(nd[, "spread"] <= s["spread"]) * 100)
    }
  }
}
res <- rbindlist(res); nulls <- rbindlist(nulls)
res <- merge(res, res[core == "GINA", .(K, validation, gina_spread = spread)], by = c("K", "validation"))
res[, pct_vs_GINA := round(100 * (spread / gina_spread - 1), 1)]
fwrite(res, file.path(OUT, "core_validation_summary.tsv"), sep = "\t")
fwrite(nulls, file.path(OUT, "random_core_null.tsv"), sep = "\t")
for (K in names(ta)) fwrite(data.table(accession = ta[[K]]), file.path(OUT, sprintf("trait_aware_S1_core_K%s.tsv", K)), sep = "\t")
options(width = 200); print(res[order(validation, K, core), .(K, validation, core, n_pheno, spread = round(spread, 2), null_mean = round(null_mean, 2), null_pct, pct_vs_GINA)])
cat("Jaccard trait-aware vs GINA:", sapply(names(ta), function(K) round(length(intersect(ta[[K]], gina[[K]])) / length(union(ta[[K]], gina[[K]])), 3)), "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
