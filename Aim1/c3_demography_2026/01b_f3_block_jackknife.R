# 01b_f3_block_jackknife.R
# Author: Benjamin Narh-Madey
#
# Block-jackknife standard error for f3(C3; C1, C2).
#
# The per-marker bootstrap in 01_c3_demography.R resamples individual SNPs
# with replacement. That treats linked markers as independent and drives the
# SE far too small (the reported bootstrap Z = 59.6 is an artefact of ignoring
# LD). f3 is a genome-wide mean over correlated markers, so the standard error
# has to be estimated by resampling contiguous blocks of the genome, not single
# markers. This is the ADMIXTOOLS convention (Patterson 2012; Busing et al.
# 1999 weighted block jackknife).
#
# We order markers by chromosome then physical position, split them into g = 100
# contiguous blocks, drop each block in turn, and recompute f3 on the remainder.
# Block sizes are near-equal but not identical, so we use the Busing et al.
# (1999) weighted delete-1-block jackknife, which corrects for unequal block
# weights.
#
# References:
#   Patterson N et al. 2012. Ancient admixture in human history. Genetics 192:1065-1093.
#   Busing FMTA, Meijer E, Van Der Leeden R. 1999. Delete-m jackknife for unequal m.
#     Statistics and Computing 9:3-8.

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "c3_demography_2026")

N_BLOCKS <- 100

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M_full <- gf$genotfinal
indivnames <- gf$accessions

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]

map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M_full), marker)]

# Per-cluster allele frequencies (identical definition to 01_c3_demography.R)
af_per_cluster <- function(k) colMeans(M_full[clust == k, ], na.rm = TRUE) / 2
p_C1 <- af_per_cluster(1)
p_C2 <- af_per_cluster(2)
p_C3 <- af_per_cluster(3)

# Per-marker f3 contribution: f3 = mean_k w_k
w <- (p_C3 - p_C1) * (p_C3 - p_C2)
ok <- is.finite(w) & !is.na(map$chr) & !is.na(map$pos)
w   <- w[ok]
chr <- map$chr[ok]
pos <- map$pos[ok]

f3_full <- mean(w)
n_mk <- length(w)
cat(sprintf("f3(C3; C1, C2) full estimate = %.4f  (%d markers with map + finite contribution)\n",
            f3_full, n_mk))

# Order by chromosome then position, then cut into N_BLOCKS contiguous blocks
ord <- order(chr, pos)
w_ord <- w[ord]
block <- cut(seq_len(n_mk),
             breaks = seq(0, n_mk, length.out = N_BLOCKS + 1),
             labels = FALSE, include.lowest = TRUE)

m_j <- as.numeric(table(block))              # markers per block
g   <- length(m_j)
h_j <- n_mk / m_j                            # Busing weights

# Delete-1-block estimates: f3 over all markers NOT in block j
sum_all <- sum(w_ord)
theta_j <- sapply(seq_len(g), function(j) {
  keep_n <- n_mk - m_j[j]
  (sum_all - sum(w_ord[block == j])) / keep_n
})

# Busing et al. (1999) weighted delete-m jackknife
theta_J <- g * f3_full - sum((1 - m_j / n_mk) * theta_j)          # jackknife point estimate
pseudo  <- h_j * f3_full - (h_j - 1) * theta_j                    # pseudovalues
var_J   <- mean((1 / (h_j - 1)) * (pseudo - theta_J)^2)
se_J    <- sqrt(var_J)
Z_J     <- f3_full / se_J

cat(sprintf("blocks = %d  (median %g markers/block, range %g-%g)\n",
            g, median(m_j), min(m_j), max(m_j)))
cat(sprintf("weighted block-jackknife: SE = %.4f, Z = f3/SE = %.2f  (jackknife estimate %.4f)\n",
            se_J, Z_J, theta_J))

out <- data.table(
  test         = "f3(C3; C1, C2)",
  f3           = f3_full,
  n_markers    = n_mk,
  n_blocks     = g,
  method       = "weighted block-jackknife (Busing et al. 1999), contiguous chr:pos blocks",
  jackknife_SE = se_J,
  Z            = Z_J
)
fwrite(out, file.path(OUT, "f3_jackknife.tsv"), sep = "\t")
cat(sprintf("\nwrote %s\n", file.path(OUT, "f3_jackknife.tsv")))
