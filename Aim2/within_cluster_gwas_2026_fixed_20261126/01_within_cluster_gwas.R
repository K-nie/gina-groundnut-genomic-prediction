# 01_within_cluster_gwas.R
# Author: Benjamin Narh-Madey
#
# Within-cluster GWAS on the C1 (East African, n_phenotyped~150) and
# C2 (West/Southern African, n_phenotyped~120) subsets. Removes the
# between-cluster admixture LD that drives the structure-confounded
# inflation observed in the expanded LC sweep. Tests whether the
# structure-confounded hits in the expanded sweep have real within-
# pool counterparts and provides a cleaner power-corrected GWAS
# benchmark for the seed-weight hits.

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
IN_DIR <- file.path(PROJ, "Aim2", "within_cluster_gwas_2026")
OUT  <- file.path(PROJ, "Aim2", "within_cluster_gwas_2026_fixed_20261126")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno
M_centered <- M - 1
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust_map <- Q3[, .(geno_name = name, dom_cluster)]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues <- merge(blues,
               bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle", "treatment"))
blues <- merge(blues, clust_map, by = "geno_name")

# Mean BLUE across S1+S2
blues_wide <- dcast(blues[, .(cycle, geno_name, trait, season, BLUE, dom_cluster)],
                    cycle + geno_name + dom_cluster + trait ~ season,
                    value.var = "BLUE", fun.aggregate = mean)
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

cat("accessions per cluster x cycle (intersection with phenotyped):\n")
print(blues_wide[, .(n_geno = uniqueN(geno_name)), keyby = .(dom_cluster, cycle)])

run_gwas <- function(target_clust, cyc, trait_) {
  d <- blues_wide[dom_cluster == target_clust & cycle == cyc & trait == trait_ &
                    !is.na(mean_S1S2)]
  if (nrow(d) < 30 || uniqueN(d$geno_name) < 30) return(NULL)
  keep <- match(d$geno_name, rownames(M_centered))
  M_sub <- M_centered[keep, , drop = FALSE]
  rownames(M_sub) <- d$geno_name
  Mt <- t(M_sub)
  geno_df <- data.frame(marker = map$marker, chr = map$chr, pos = map$pos,
                        Mt, check.names = FALSE, stringsAsFactors = FALSE)
  pheno_df <- data.frame(gid = d$geno_name, y = d$mean_S1S2,
                         stringsAsFactors = FALSE)
  G_sub <- G_obj$G[d$geno_name, d$geno_name]
  res <- tryCatch(GWAS(pheno = pheno_df, geno = geno_df, K = G_sub,
                       plot = FALSE, n.PC = 3),
                  error = function(e) NULL)
  if (is.null(res)) return(NULL)
  out <- as.data.table(res); setnames(out, "y", "neglog10p")
  p_freq <- (colMeans(M_sub + 1, na.rm = TRUE) / 2)
  names(p_freq) <- colnames(M_sub)
  maf <- pmin(p_freq, 1 - p_freq)
  out[, MAF := maf[as.character(marker)]]
  out[, `:=`(cluster = target_clust, cycle = cyc, trait = trait_, n = nrow(d))]
  setcolorder(out, c("cluster","cycle","trait","n","marker","chr","pos","MAF","neglog10p"))
  out
}

trait_list <- sort(unique(blues_wide$trait))
all_res <- list()
for (cl in c(1, 2)) {  # skip C3 - n too small
  for (cyc in c("SC","LC")) {
    for (tr in trait_list) {
      cat(sprintf("[C%d %s %s] ", cl, cyc, tr))
      r <- run_gwas(cl, cyc, tr)
      if (!is.null(r)) {
        cat(sprintf("n=%d max -log10p = %.2f\n",
                    r$n[1], max(r$neglog10p, na.rm = TRUE)))
        all_res[[length(all_res) + 1L]] <- r
      } else {
        cat("skip (n too small or model failed)\n")
      }
    }
  }
}
combined <- rbindlist(all_res, fill = TRUE)
fwrite(combined, file.path(OUT, "within_cluster_gwas_all.tsv"), sep = "\t")

bonf <- -log10(0.05 / nrow(map))
suggestive <- combined[neglog10p >= 4]
fwrite(suggestive[order(-neglog10p)],
       file.path(OUT, "within_cluster_suggestive_hits.tsv"), sep = "\t")

per_trait <- combined[, .(n_acc = n[1],
                          max_nlogp = max(neglog10p, na.rm = TRUE),
                          n_above_4 = sum(neglog10p >= 4, na.rm = TRUE),
                          n_above_bonf = sum(neglog10p >= bonf, na.rm = TRUE)),
                      keyby = .(cluster, cycle, trait)]
fwrite(per_trait[order(-max_nlogp)],
       file.path(OUT, "within_cluster_per_trait_summary.tsv"), sep = "\t")

cat(sprintf("\nBonferroni threshold = %.2f\n", bonf))
cat(sprintf("\nTraits with at least one Bonferroni hit (within-cluster): %d / %d\n",
            sum(per_trait$n_above_bonf > 0), nrow(per_trait)))
cat("\n--- top 15 by max -log10p ---\n")
print(per_trait[order(-max_nlogp)][1:15])
