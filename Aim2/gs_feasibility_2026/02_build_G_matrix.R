# 02_build_G_matrix.R
# Author: Benjamin Narh-Madey
#
# Build the genomic relationship matrix G via VanRaden Method 1 on the
# subset of accessions present in the phenotype bridge.
#
#   G = (M - P)(M - P)' / [2 * sum(p_k * (1 - p_k))]
#
# where M is the n_acc x n_mk dosage matrix coded {0, 1, 2}, P is the
# matrix of column means (i.e. 2 * allele frequency), and p_k is the
# allele frequency at marker k. Missing dosages are mean-imputed before
# the difference is taken.
#
# Inputs:
#   reproducibility_2026/genotfinal.rds
#   gs_feasibility_2026/accession_bridge.tsv
#
# Outputs:
#   gs_feasibility_2026/G_matrix.rds        list with G, accessions, markers, p
#   gs_feasibility_2026/G_diag_summary.tsv  per-accession self-relationship
#   gs_feasibility_2026/kinship_summary.tsv off-diagonal distribution

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gs_feasibility_2026")

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G_full <- gf$genotfinal
all_geno <- gf$accessions
mk <- gf$markers

bridge <- fread(file.path(OUT, "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
matched_geno <- unique(bridge$geno_name)
cat(sprintf("matched geno names: %d\n", length(matched_geno)))

idx <- match(matched_geno, all_geno)
stopifnot(all(!is.na(idx)))
M <- G_full[idx, , drop = FALSE]
rownames(M) <- matched_geno
cat(sprintf("subset dosage matrix: %d accessions x %d markers\n",
            nrow(M), ncol(M)))

# Mean-impute NAs with marker mean
col_means <- colMeans(M, na.rm = TRUE)
na_idx <- which(is.na(M), arr.ind = TRUE)
if (nrow(na_idx) > 0) M[na_idx] <- col_means[na_idx[, 2]]

# Allele frequency per marker
p <- colMeans(M) / 2
denom <- 2 * sum(p * (1 - p))
cat(sprintf("VanRaden denominator (2 sum p(1-p)): %.2f\n", denom))

# Centered dosage
P_mat <- matrix(2 * p, nrow = nrow(M), ncol = ncol(M), byrow = TRUE)
Z <- M - P_mat
G_mat <- tcrossprod(Z) / denom
rownames(G_mat) <- colnames(G_mat) <- matched_geno
cat(sprintf("G matrix: %d x %d\n", nrow(G_mat), ncol(G_mat)))

# Numerical safety: bend if needed
eig_min <- min(eigen(G_mat, symmetric = TRUE, only.values = TRUE)$values)
cat(sprintf("min eigenvalue of G: %.4f\n", eig_min))
if (eig_min < 1e-6) {
  G_mat <- G_mat + diag(1e-4, nrow(G_mat))
  cat("added 1e-4 to diagonal for numerical safety\n")
}

saveRDS(list(G = G_mat, accessions = matched_geno, markers = mk,
             p = p, denom = denom),
        file.path(OUT, "G_matrix.rds"))

# Diagnostics
diag_dt <- data.table(geno_name = matched_geno,
                      G_diag = diag(G_mat))
fwrite(diag_dt, file.path(OUT, "G_diag_summary.tsv"), sep = "\t")
cat(sprintf("\nG diagonal: median = %.3f, IQR = [%.3f, %.3f], range = [%.3f, %.3f]\n",
            median(diag_dt$G_diag),
            quantile(diag_dt$G_diag, 0.25),
            quantile(diag_dt$G_diag, 0.75),
            min(diag_dt$G_diag),
            max(diag_dt$G_diag)))

# Off-diagonal distribution
upper <- G_mat[upper.tri(G_mat)]
kin_dt <- data.table(quantile = c("min","p01","p05","p25","median","p75","p95","p99","max"),
                     value = quantile(upper, c(0, 0.01, 0.05, 0.25, 0.5,
                                                0.75, 0.95, 0.99, 1)))
fwrite(kin_dt, file.path(OUT, "kinship_summary.tsv"), sep = "\t")
cat("\noff-diagonal kinship distribution:\n")
print(kin_dt)

cat(sprintf("\nG matrix saved to: %s\n", file.path(OUT, "G_matrix.rds")))
