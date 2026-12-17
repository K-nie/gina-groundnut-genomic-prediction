# 10_pooled_gwas_SCplusLC.R
# Author: Benjamin Narh-Madey
#
# Reviewer-requested: rather than running GWAS separately per cycle (SC, LC),
# pool the two cycles into one association panel to raise QTL-detection power.
# SC and LC use disjoint genotype sets (only 1 shared line), so pooling does NOT
# average repeated measures on the same lines; it enlarges the panel (more lines)
# and models cycle as a fixed covariate to absorb the cycle mean shift.
# Traits: Hundred_PodWgt_g, Hundred_SeedWgt_g (both measured only in S2).
#
# Compare against the per-cycle runs (gwas_SC_*, gwas_LC_*) at the A03 SC-seed
# and A01 LC-pod peaks to see whether pooling strengthens the signal.

suppressPackageStartupMessages({ library(data.table); library(rrBLUP) })

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(G_obj$accessions, gf$accessions); stopifnot(all(!is.na(idx)))
M <- gf$genotfinal[idx, , drop = FALSE]; rownames(M) <- G_obj$accessions
M_centered <- M - 1
map <- fread(file.path(OUT, "marker_map.tsv")); map <- map[match(colnames(M), map$marker)]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues_S2 <- blues[grepl("^S2_", env)]; blues_S2[, cycle := substr(env, 4, 5)]
traits <- c("Hundred_PodWgt_g", "Hundred_SeedWgt_g")
ph <- blues_S2[trait %in% traits, .(cycle, T_code = treatment, trait, BLUE)]
ph <- merge(ph, bridge[, .(cycle, T_code, geno_name)], by = c("cycle","T_code"))
ph_wide <- dcast(ph[!is.na(geno_name)], cycle + geno_name ~ trait,
                 value.var = "BLUE", fun.aggregate = mean)

bonf <- -log10(0.05 / nrow(map))
pool_gwas <- function(trait_) {
  d <- ph_wide[!is.na(get(trait_))]
  # If a line appears in both cycles (rare), keep the first
  d <- d[!duplicated(geno_name)]
  keep <- match(d$geno_name, rownames(M_centered))
  M_sub <- M_centered[keep, , drop = FALSE]; rownames(M_sub) <- d$geno_name
  Mt <- t(M_sub)
  geno_df <- data.frame(marker = map$marker, chr = map$chr, pos = map$pos,
                        Mt, check.names = FALSE, stringsAsFactors = FALSE)
  pheno_df <- data.frame(gid = d$geno_name, y = d[[trait_]],
                         cycle = factor(d$cycle), stringsAsFactors = FALSE)
  G_sub <- G_obj$G[d$geno_name, d$geno_name]
  cat(sprintf("[pooled %s] n = %d lines (SC+LC)\n", trait_, nrow(d)))
  res <- GWAS(pheno = pheno_df, geno = geno_df, K = G_sub,
              fixed = "cycle", plot = FALSE, n.PC = 5)
  out <- as.data.table(res); setnames(out, "y", "neglog10p")
  p_freq <- colMeans(M_sub + 1, na.rm = TRUE) / 2; names(p_freq) <- colnames(M_sub)
  maf <- pmin(p_freq, 1 - p_freq); out[, MAF := maf[as.character(marker)]]
  out[, `:=`(trait = trait_, n_lines = nrow(d))]
  setcolorder(out, c("trait","marker","chr","pos","MAF","neglog10p","n_lines"))
  fwrite(out, file.path(OUT, sprintf("gwas_pooled_%s.tsv", trait_)), sep = "\t")
  n_sig <- sum(out$neglog10p >= bonf, na.rm = TRUE)
  cat(sprintf("  markers >= Bonferroni(%.2f): %d ; >= 4: %d\n",
              bonf, n_sig, sum(out$neglog10p >= 4, na.rm = TRUE)))
  print(out[order(-neglog10p)][1:6, .(marker, chr, pos, MAF = round(MAF,3),
                                      nlogp = round(neglog10p,2))])
  out
}
for (tr in traits) pool_gwas(tr)
cat("DONE pooled GWAS\n")
