# 05_expanded_gwas.R
# Author: Benjamin Narh-Madey
#
# Expanded rrBLUP::GWAS sweep across all 18 agronomic traits in the
# APGCORSET phenotype set, per cycle (SC, LC). Same K + 5 PC mixed
# model used in script 02. Documents the negative-result coverage
# for the paper: which traits show no GWAS signal (most), which show
# suggestive signals (small set), and how the seed-weight traits
# (already analysed in scripts 02 - 04) sit relative to the
# trait-wide background.
#
# Response: mean BLUE across S1 + S2 per (cycle, T-code, trait) where
# both seasons exist; S2-only for traits scored only in S2 (the
# 100-pod, 100-seed, plot-pod, plot-seed weights).

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
IN_DIR <- file.path(PROJ, "Aim2", "gwas_2026")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026_fixed_20261126")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno
M_centered <- M - 1

map <- fread(file.path(IN_DIR, "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues[, cycle  := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
blues <- merge(blues,
               bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle", "treatment"))

# Pivot wide per (cycle, treatment, trait) over seasons; take mean
ph_wide <- dcast(blues[!is.na(geno_name),
                       .(cycle, geno_name, trait, season, BLUE)],
                 cycle + geno_name + trait ~ season, value.var = "BLUE", fun.aggregate = mean)
ph_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

trait_list <- sort(unique(blues$trait))
cat(sprintf("traits to test: %d\n", length(trait_list)))
print(trait_list)

run_gwas <- function(cyc, trait_) {
  d <- ph_wide[cycle == cyc & trait == trait_ & !is.na(mean_S1S2)]
  if (nrow(d) < 30) return(NULL)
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
                       plot = FALSE, n.PC = 5),
                  error = function(e) { cat(sprintf(" err %s %s: %s\n", cyc, trait_, e$message)); NULL })
  if (is.null(res)) return(NULL)
  out <- as.data.table(res); setnames(out, "y", "neglog10p")
  p_freq <- (colMeans(M_sub + 1, na.rm = TRUE) / 2)
  names(p_freq) <- colnames(M_sub)
  maf <- pmin(p_freq, 1 - p_freq)
  out[, MAF := maf[as.character(marker)]]
  out[, `:=`(cycle = cyc, trait = trait_, n_acc = nrow(d))]
  setcolorder(out, c("cycle","trait","n_acc","marker","chr","pos","MAF","neglog10p"))
  out
}

all_res <- list()
for (cyc in c("SC", "LC")) {
  for (tr in trait_list) {
    cat(sprintf("[%s %s] ", cyc, tr))
    r <- run_gwas(cyc, tr)
    if (!is.null(r)) {
      cat(sprintf("n=%d, max -log10p = %.2f\n", r$n_acc[1], max(r$neglog10p, na.rm = TRUE)))
      all_res[[length(all_res) + 1L]] <- r
    } else {
      cat("skip\n")
    }
  }
}
combined <- rbindlist(all_res, fill = TRUE)
fwrite(combined, file.path(OUT, "gwas_expanded_all.tsv"), sep = "\t")

bonf <- -log10(0.05 / nrow(map))
suggestive_threshold <- 4
suggestive <- combined[neglog10p >= suggestive_threshold,
                       .(cycle, trait, n_acc, marker, chr, pos,
                         MAF = round(MAF, 3),
                         nlogp = round(neglog10p, 2))]
fwrite(suggestive[order(-nlogp)],
       file.path(OUT, "gwas_expanded_suggestive_hits.tsv"), sep = "\t")

per_trait <- combined[, .(n_acc = n_acc[1],
                          max_nlogp = max(neglog10p, na.rm = TRUE),
                          n_above_4 = sum(neglog10p >= 4, na.rm = TRUE),
                          n_above_bonf = sum(neglog10p >= bonf, na.rm = TRUE)),
                      by = .(cycle, trait)]
fwrite(per_trait[order(-max_nlogp)],
       file.path(OUT, "gwas_expanded_per_trait_summary.tsv"), sep = "\t")

cat(sprintf("\nBonferroni threshold: -log10(p) = %.2f\n", bonf))
cat("\n--- per-trait max -log10(p) (top 15) ---\n")
print(per_trait[order(-max_nlogp)][1:15])

cat(sprintf("\nTraits with at least one marker at -log10(p) >= %d: %d / %d\n",
            suggestive_threshold,
            uniqueN(per_trait[max_nlogp >= suggestive_threshold,
                              paste(cycle, trait)]),
            nrow(per_trait)))
cat(sprintf("Traits with at least one Bonferroni hit: %d / %d\n",
            sum(per_trait$n_above_bonf > 0), nrow(per_trait)))
