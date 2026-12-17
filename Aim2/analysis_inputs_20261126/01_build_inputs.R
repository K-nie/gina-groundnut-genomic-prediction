# 01_build_inputs.R
# Author: Benjamin Narh-Madey
#
# Shared inputs for the November 2026 re-analyses (pooled GWAS, structure-
# aware genomic prediction, core validation).
#  - agronomic phenotype per genotype x cycle: genotype BLUEs from
#    Aim2/phenotype_twostage_20261126 (two-season BLUE for the 8 traits scored
#    in both seasons; single-trial BLUE for season-specific traits)
#  - disease: AUDPC BLUEs per trial from Aim2/disease_gwas_2026, averaged over
#    the two seasons within a cycle
#  - trial entry -> genotype via the corrected bridge
#    (Aim2/accession_bridge_corrected_20261126)
#  - genotype matrix: the 1,049 x 8,429 GINA call set, restricted to the
#    phenotyped lines and to markers anchored on Aradu/Araip chromosomes
#    (scaffold markers dropped), MAF >= 0.05 recomputed on the phenotyped lines,
#    mean-imputed; VanRaden (2008) method-1 G
#  - y_c: each trait centred and scaled within cycle, so that pooling SC and
#    LC does not let the cycle effect (confounded with subspecies) act as signal
suppressPackageStartupMessages(library(data.table))
P   <- "."
OUT <- file.path(P, "Aim2", "analysis_inputs_20261126")
br <- fread(file.path(P, "Aim2", "accession_bridge_corrected_20261126", "accession_bridge_corrected.tsv"))[geno_name_corrected != ""]
br <- br[, .(cycle, treatment = T_code, geno = geno_name_corrected)]

ag <- fread(file.path(P, "Aim2", "phenotype_twostage_20261126", "genotype_blues_per_cycle.tsv"))
ag <- merge(ag, br, by = c("cycle", "treatment"))[, .(geno, cycle, trait, y = BLUE, SE, source)]

dz <- fread(file.path(P, "Aim2", "disease_gwas_2026", "disease_blues.tsv"))
dz[, cycle := substr(env, 4, 5)]
# Season-adjusted mean (2 Dec 2026). Season 2 had much heavier leaf-spot pressure
# than season 1 (LC ELS severity 6.5 vs 3.8), and ten genotyped lines have
# severity from season 1 only. A plain mean over the available seasons scored
# those lines as falsely resistant. Each BLUE is centred on its trial (season x
# cycle) mean, the deviations are averaged, and the cycle mean of the trial
# means is added back. Lines scored in both seasons get exactly the old value.
dz <- dz[is.finite(BLUE)]
dz[, env_mean := mean(BLUE), by = .(env, disease, metric)]
dz <- dz[, .(y = mean(BLUE - env_mean), SE = NA_real_, n_seasons = uniqueN(env)), by = .(cycle, treatment, disease, metric)]
# Two-season lines only (14 Dec 2026, review round 8). The ten lines scored in S1
# only were unscored on every S2 plot. S2 carries almost no genetic variance for
# rust and for LC ELS, so these lines entered on a larger genetic scale than the
# two-season lines and drove the top rust and ELS markers. Disease now uses the
# 274 lines scored in both seasons, the same lines as seed and pod weight; for
# them the season-adjusted mean equals the plain two-season mean.
cat("disease records dropped (one season only):", dz[n_seasons < 2, uniqueN(paste(cycle, treatment))], "entries\n")
dz <- dz[n_seasons == 2]
cm <- unique(fread(file.path(P, "Aim2", "disease_gwas_2026", "disease_blues.tsv"))[is.finite(BLUE)][, .(m = mean(BLUE)), by = .(env, disease, metric)][, cycle := substr(env, 4, 5)][, .(cyc_mean = mean(m)), by = .(cycle, disease, metric)])
dz <- merge(dz, cm, by = c("cycle", "disease", "metric"))[, y := y + cyc_mean][, cyc_mean := NULL]
dz[, trait := paste(disease, metric, sep = "_")]
dz <- merge(dz, br, by = c("cycle", "treatment"))[, .(geno, cycle, trait, y, SE, source = "disease_AUDPC_mean_S1S2")]
ph <- rbind(ag, dz)
stopifnot(ph[, .N, by = .(geno, cycle, trait)][, max(N)] == 1)

q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))
q3[, cluster := paste0("C", apply(as.matrix(.SD), 1, which.max)), .SDcols = c("Q1", "Q2", "Q3")]
ph <- merge(ph, q3[, .(geno = name, cluster)], by = "geno")
ph[, y_c := (y - mean(y, na.rm = TRUE)) / sd(y, na.rm = TRUE), by = .(cycle, trait)]
fwrite(ph, file.path(OUT, "phenotypes_long.tsv"), sep = "\t")

gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))
lines <- sort(unique(ph$geno))
M <- gf$genotfinal[match(lines, gf$accessions), , drop = FALSE]; rownames(M) <- lines
map <- map[match(colnames(M), marker)]
keep_chr <- !grepl("scaffold", map$chr) & !is.na(map$chr)
p <- colMeans(M, na.rm = TRUE) / 2; maf <- pmin(p, 1 - p)
keep <- keep_chr & maf >= 0.05 & is.finite(maf)
M <- M[, keep]; map <- map[keep]
cm <- colMeans(M, na.rm = TRUE); na <- which(is.na(M), arr.ind = TRUE); if (nrow(na)) M[na] <- cm[na[, 2]]
p <- colMeans(M) / 2; W <- sweep(M, 2, 2 * p); G <- tcrossprod(W) / (2 * sum(p * (1 - p)))
saveRDS(list(M = M, map = map, G = G, lines = lines), file.path(OUT, "geno_phenotyped_lines.rds"))
cat("phenotyped lines:", length(lines), " markers kept:", ncol(M), "(anchored", sum(keep_chr), ")\n")
print(ph[, .(n = uniqueN(geno)), by = .(cycle, cluster)][order(cycle, cluster)])
print(ph[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV", "PHM_cm", "DFF"), .(n = .N), by = .(trait, cycle)][order(trait, cycle)])
