# 02_run_gwas.R
# Author: Benjamin Narh-Madey
#
# rrBLUP::GWAS for the two traits whose GBLUP signal survived LOCO CV
# (Hundred_PodWgt_g and Hundred_SeedWgt_g). Mixed-model GWAS with
# kinship correction using the VanRaden G matrix built in gs_feasibility_2026.
# Per cycle (SC and LC), since the cycles use disjoint genotype sets.
#
# Response: S2 BLUE per accession (these traits were measured only in S2).
#
# Outputs (per cycle x trait):
#   gwas_<cycle>_<trait>.tsv   marker, chr, pos, neglog10p, effect, MAF
#
# References:
#   Endelman JB. 2011. Plant Genome 4:250-255 (rrBLUP::GWAS).
#   Kang HM et al. 2010. EMMA: efficient mixed-model association.
#     Nat Genet 42:348-354.
#   Yu J et al. 2006. A unified mixed-model method for association mapping.
#     Nat Genet 38:203-208.

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")

# Genotypes (matched subset only)
G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
stopifnot(all(!is.na(idx)))
M <- gf$genotfinal[idx, , drop = FALSE]                # 282 x 8429, 0/1/2/NA
rownames(M) <- matched_geno
# Centre on -1/0/1 for rrBLUP::GWAS (it expects [-1, 1] dosages)
M_centered <- M - 1

map <- fread(file.path(OUT, "marker_map.tsv"))
stopifnot(all(map$marker %in% colnames(M)))
map <- map[match(colnames(M), map$marker)]

# Bridge + BLUEs
bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues_S2 <- blues[grepl("^S2_", env)]
blues_S2[, cycle := substr(env, 4, 5)]
# We care about S2-only traits (Hundred_PodWgt_g, Hundred_SeedWgt_g)
traits <- c("Hundred_PodWgt_g", "Hundred_SeedWgt_g")
ph <- blues_S2[trait %in% traits,
               .(cycle, T_code = treatment, trait, BLUE)]
ph <- merge(ph, bridge[, .(cycle, T_code, geno_name)],
            by = c("cycle", "T_code"))
# Pivot wide
ph_wide <- dcast(ph[!is.na(geno_name)], cycle + geno_name ~ trait,
                 value.var = "BLUE", fun.aggregate = mean)

cat(sprintf("phenotype rows per cycle:\n"))
print(ph_wide[, .N, by = cycle])

run_gwas <- function(cyc, trait_) {
  d <- ph_wide[cycle == cyc & !is.na(get(trait_))]
  if (nrow(d) < 30) {
    cat(sprintf("  skip %s %s: only %d samples\n", cyc, trait_, nrow(d)))
    return(NULL)
  }
  # Subset genotype matrix to phenotyped accessions
  keep <- match(d$geno_name, rownames(M_centered))
  M_sub <- M_centered[keep, , drop = FALSE]
  rownames(M_sub) <- d$geno_name

  # Geno table for rrBLUP::GWAS: data.frame(marker, chr, pos, sample1, sample2, ...)
  # rrBLUP expects rows = markers, columns = accessions. Need to transpose.
  Mt <- t(M_sub)                                          # markers x acc
  geno_df <- data.frame(marker = map$marker,
                        chr    = map$chr,
                        pos    = map$pos,
                        Mt,
                        check.names = FALSE,
                        stringsAsFactors = FALSE)

  # Pheno table: gid, trait
  pheno_df <- data.frame(gid = d$geno_name,
                         y   = d[[trait_]],
                         stringsAsFactors = FALSE)

  # Kinship K (subset G matrix)
  G_sub <- G_obj$G[d$geno_name, d$geno_name]

  res <- tryCatch(GWAS(pheno = pheno_df,
                       geno  = geno_df,
                       K     = G_sub,
                       plot  = FALSE,
                       n.PC  = 5),                       # 5 PCs absorb residual structure
                  error = function(e) {
                    cat(sprintf("  GWAS error %s %s: %s\n", cyc, trait_, e$message))
                    NULL
                  })
  if (is.null(res)) return(NULL)
  # rrBLUP returns -log10(p) directly in the trait column
  out <- as.data.table(res)
  setnames(out, "y", "neglog10p")
  # MAF: marker-wise allele frequency on the dosage matrix
  # M_sub is [accession x marker] in [-1, 0, 1]; +1 gives [0,1,2]; colMeans/2 = p
  p_freq <- (colMeans(M_sub + 1, na.rm = TRUE) / 2)
  names(p_freq) <- colnames(M_sub)
  maf <- pmin(p_freq, 1 - p_freq)
  out[, MAF := maf[as.character(marker)]]
  out[, `:=`(cycle = cyc, trait = trait_)]
  setcolorder(out, c("cycle","trait","marker","chr","pos","MAF","neglog10p"))
  out
}

all_res <- list()
for (cyc in c("SC", "LC")) {
  for (tr in traits) {
    cat(sprintf("running GWAS for %s %s\n", cyc, tr))
    r <- run_gwas(cyc, tr)
    if (!is.null(r)) {
      fwrite(r, file.path(OUT, sprintf("gwas_%s_%s.tsv", cyc, tr)), sep = "\t")
      all_res[[length(all_res) + 1L]] <- r
    }
  }
}

# Combined long file with all 4 GWAS runs
combined <- rbindlist(all_res, fill = TRUE)
fwrite(combined, file.path(OUT, "gwas_all.tsv"), sep = "\t")

# Quick summary: top hits per (cycle, trait)
bonf  <- -log10(0.05 / nrow(map))
fdr05 <- -log10(0.05)         # weak threshold; the Bonferroni is the strict one
cat(sprintf("\nBonferroni alpha = 0.05: -log10(p) threshold = %.2f\n", bonf))

for (cyc in c("SC", "LC")) {
  for (tr in traits) {
    sub <- combined[cycle == cyc & trait == tr]
    if (nrow(sub) == 0) next
    n_sig <- sum(sub$neglog10p >= bonf, na.rm = TRUE)
    n_top <- sum(sub$neglog10p >= 4,    na.rm = TRUE)
    top10 <- sub[order(-neglog10p)][1:5]
    cat(sprintf("\n[%s %s] markers >= Bonferroni: %d ; markers >= -log10(p)=4: %d\n",
                cyc, tr, n_sig, n_top))
    print(top10[, .(marker, chr, pos,
                    MAF = round(MAF, 3),
                    nlogp = round(neglog10p, 2))])
  }
}
