# 02_disease_gwas_sweep.R
# Author: Benjamin Narh-Madey
#
# GWAS for the 6 disease aggregate traits (ELS / LLS / RS x SV / INC,
# AUDPC-based) per cycle. Uses the disease BLUEs from script 01.
# rrBLUP K + 5 PC model. Tests whether the qLLS_A05_mid Fst hot region
# (selection_scans_2026) translates into a trait association.

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
IN_DIR <- file.path(PROJ, "Aim2", "disease_gwas_2026")
OUT  <- file.path(PROJ, "Aim2", "disease_gwas_2026_fixed_20261126")

G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno
M_centered <- M - 1
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]

blues <- fread(file.path(IN_DIR, "disease_blues.tsv"))
blues[, cycle := substr(env, 4, 5)]
blues[, season := substr(env, 1, 2)]
# Season-adjusted mean (2 Dec 2026), as in analysis_inputs_20261126/01_build_inputs.R:
# centre each BLUE on its trial mean so lines scored in S1 only (S1 had much
# lighter leaf-spot pressure) are not scored as resistant, then add back the
# cycle mean of the trial means. Two-season lines keep their old value exactly.
blues <- blues[is.finite(BLUE)]
blues[, env_mean := mean(BLUE), by = .(env, disease, metric)]
cm <- unique(blues[, .(cycle, env, disease, metric, env_mean)])[, .(cyc_mean = mean(env_mean)), by = .(cycle, disease, metric)]
blues <- merge(blues, cm, by = c("cycle", "disease", "metric"))[, BLUE := BLUE - env_mean + cyc_mean][, c("env_mean", "cyc_mean") := NULL]
# Match T-codes to geno
blues <- merge(blues, bridge[, .(cycle, treatment = T_code, geno_name)],
               by = c("cycle","treatment"))
blues_wide <- dcast(blues[!is.na(geno_name),
                          .(cycle, geno_name, disease, metric, season, BLUE)],
                    cycle + geno_name + disease + metric ~ season,
                    value.var = "BLUE", fun.aggregate = mean)
# Two-season lines only (14 Dec 2026), as in analysis_inputs_20261126/01_build_inputs.R.
blues_wide <- blues_wide[is.finite(S1) & is.finite(S2)]
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]

run_gwas <- function(cyc, dis, met) {
  d <- blues_wide[cycle == cyc & disease == dis & metric == met &
                    !is.na(mean_S1S2)]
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
                  error = function(e) { cat(sprintf("err %s %s %s: %s\n", cyc, dis, met, e$message)); NULL })
  if (is.null(res)) return(NULL)
  out <- as.data.table(res); setnames(out, "y", "neglog10p")
  p_freq <- (colMeans(M_sub + 1, na.rm = TRUE) / 2)
  names(p_freq) <- colnames(M_sub)
  maf <- pmin(p_freq, 1 - p_freq)
  out[, MAF := maf[as.character(marker)]]
  out[, `:=`(cycle = cyc, disease = dis, metric = met, n_acc = nrow(d))]
  setcolorder(out, c("cycle","disease","metric","n_acc","marker","chr","pos","MAF","neglog10p"))
  out
}

all_res <- list()
for (cyc in c("SC","LC")) {
  for (dis in c("ELS","LLS","RS")) {
    for (met in c("SV","INC")) {
      cat(sprintf("[%s %s %s] ", cyc, dis, met))
      r <- run_gwas(cyc, dis, met)
      if (!is.null(r)) {
        cat(sprintf("n=%d max -log10p = %.2f\n",
                    r$n_acc[1], max(r$neglog10p, na.rm = TRUE)))
        all_res[[length(all_res) + 1L]] <- r
      } else cat("skip\n")
    }
  }
}
combined <- rbindlist(all_res, fill = TRUE)
fwrite(combined, file.path(OUT, "disease_gwas_all.tsv"), sep = "\t")

bonf <- -log10(0.05 / nrow(map))
top <- combined[neglog10p >= 4][order(-neglog10p)]
fwrite(top, file.path(OUT, "disease_gwas_suggestive.tsv"), sep = "\t")

per_trait <- combined[, .(n_acc = n_acc[1],
                          max_nlogp = max(neglog10p, na.rm = TRUE),
                          n_above_4 = sum(neglog10p >= 4, na.rm = TRUE),
                          n_above_bonf = sum(neglog10p >= bonf, na.rm = TRUE)),
                      keyby = .(cycle, disease, metric)]
fwrite(per_trait, file.path(OUT, "disease_gwas_per_trait.tsv"), sep = "\t")

cat(sprintf("\nBonferroni threshold = %.2f\n", bonf))
cat("\n--- per-trait summary ---\n")
print(per_trait[order(-max_nlogp)])
cat(sprintf("\nTraits with any Bonferroni hit: %d / %d\n",
            sum(per_trait$n_above_bonf > 0), nrow(per_trait)))

# Check overlap with qLLS_A05_mid (40-55 Mb)
qLLS_hits <- top[chr == "Aradu.A05" & pos >= 40e6 & pos <= 55e6]
cat(sprintf("\nDisease GWAS suggestive hits in qLLS_A05_mid (40-55 Mb): %d\n",
            nrow(qLLS_hits)))
if (nrow(qLLS_hits) > 0) {
  print(qLLS_hits[, .(cycle, disease, metric, marker, pos, MAF,
                       nlogp = round(neglog10p, 2))])
  fwrite(qLLS_hits, file.path(OUT, "disease_gwas_qLLS_A05_overlap.tsv"), sep = "\t")
}
