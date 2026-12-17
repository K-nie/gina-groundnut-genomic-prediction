# 01_snmf_K2to10.R
# Author: Benjamin Narh-Madey
#
# Population structure on the full 1,049-accession PIL African Groundnut panel
# via sparse non-negative matrix factorisation (sNMF, Frichot et al. 2014, LEA).
# K = 2..10, 5 replicates per K, fixed seed 20260604.
#
# Inputs:
#   reproducibility_2026/genotfinal.rds (R list with $genotfinal, $accessions, $markers)
#
# Outputs (under structure_2026/):
#   snmf_input.geno        sNMF dosage file (0/1/2, 9 = missing)
#   snmf_project/          LEA project directory (intermediate)
#   crossentropy.tsv       per (K, rep) cross-entropy values
#   bestrun_per_K.tsv      best-rep cross-entropy per K
#   Q_K{best}.tsv          Q-matrix at the cross-entropy-selected K
#   chosen_K.txt           the selected K + justification
#
# References:
#   Frichot E, Mathieu F, Trouillon T, Bouchard G, Francois O. 2014.
#     Fast and efficient estimation of individual ancestry coefficients. Genetics 196:973-983.
#   Pritchard JK, Stephens M, Donnelly P. 2000. Inference of population structure
#     using multilocus genotype data. Genetics 155:945-959.
#   Alexander DH, Novembre J, Lange K. 2009. Fast model-based estimation of
#     ancestry in unrelated individuals. Genome Res 19:1655-1664.

suppressPackageStartupMessages({
  library(LEA)
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
stopifnot(dir.exists(OUT))
setwd(OUT)

SEED <- 20260604L
KMAX <- 10L
REPS <- 5L

t0 <- Sys.time()
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G  <- gf$genotfinal
indivnames <- gf$accessions
markers    <- gf$markers
cat(sprintf("loaded genotfinal: %d accessions x %d markers\n", nrow(G), ncol(G)))

# LEA .geno format: one line per LOCUS, one digit per INDIVIDUAL; 9 = missing.
# G is accessions x markers; transpose to markers x accessions before writing.
write_geno <- function(mat, path) {
  m <- t(mat)
  m[is.na(m)] <- 9
  lines <- apply(m, 1, function(row) paste0(as.integer(row), collapse = ""))
  writeLines(lines, path)
}
geno_path <- file.path(OUT, "snmf_input.geno")
write_geno(G, geno_path)
cat(sprintf("wrote %s (%d loci, %d individuals per line)\n",
            geno_path, ncol(G), nrow(G)))

# Clean any prior project to avoid stale state from a partial run
prior <- list.files(OUT, pattern = "^snmf_input\\.snmf", include.dirs = TRUE,
                    full.names = TRUE)
for (p in prior) unlink(p, recursive = TRUE)
unlink(file.path(OUT, "snmf_project"), recursive = TRUE)

set.seed(SEED)
project <- snmf(input.file = geno_path,
                K = 2:KMAX,
                entropy = TRUE,
                repetitions = REPS,
                project = "new",
                CPU = parallel::detectCores() - 1L,
                seed = SEED,
                alpha = 10)
cat(sprintf("snmf done in %.1f min\n", as.numeric(Sys.time() - t0, units = "mins")))

# Collect cross-entropy per (K, rep)
ce_long <- rbindlist(lapply(2:KMAX, function(k) {
  ce <- LEA::cross.entropy(project, K = k)
  data.table(K = k, rep = seq_along(ce), cross_entropy = as.numeric(ce))
}))
fwrite(ce_long, file.path(OUT, "crossentropy.tsv"), sep = "\t")

# Best-rep per K (minimum cross-entropy)
best <- ce_long[, .(min_ce = min(cross_entropy),
                    best_rep = rep[which.min(cross_entropy)],
                    mean_ce = mean(cross_entropy),
                    sd_ce   = sd(cross_entropy)), by = K]
fwrite(best, file.path(OUT, "bestrun_per_K.tsv"), sep = "\t")
print(best)

# K-selection rule: minimum mean cross-entropy across reps.
# Elbow check as a sanity flag (largest decrease delta).
best <- best[order(K)]
delta <- c(NA_real_, diff(best$mean_ce))
elbow_idx <- which.min(delta[-1]) + 1L
K_min_mean_ce <- best$K[which.min(best$mean_ce)]
K_elbow      <- best$K[elbow_idx]
cat(sprintf("\nK by min mean cross-entropy: %d\n", K_min_mean_ce))
cat(sprintf("K by elbow (largest CE drop): %d\n", K_elbow))

K_chosen <- K_min_mean_ce
writeLines(c(sprintf("K_min_mean_ce\t%d", K_min_mean_ce),
             sprintf("K_elbow\t%d",       K_elbow),
             sprintf("K_chosen\t%d",      K_chosen),
             sprintf("rule\tminimum mean cross-entropy across %d reps", REPS),
             sprintf("seed\t%d", SEED)),
           con = file.path(OUT, "chosen_K.txt"))

# Q-matrix at K_chosen, best replicate
best_rep_at_K <- best$best_rep[best$K == K_chosen]
Q <- LEA::Q(project, K = K_chosen, run = best_rep_at_K)
stopifnot(nrow(Q) == nrow(G), ncol(Q) == K_chosen)
Q_dt <- data.table(name = indivnames)
for (k in seq_len(K_chosen)) Q_dt[, paste0("Q", k) := Q[, k]]
fwrite(Q_dt, file.path(OUT, sprintf("Q_K%d.tsv", K_chosen)), sep = "\t")

# Also keep Q for K-1, K, K+1 to allow comparison in the post-process script
for (k in unique(c(max(2, K_chosen - 1L), K_chosen, min(KMAX, K_chosen + 1L)))) {
  br <- best$best_rep[best$K == k]
  Qk <- LEA::Q(project, K = k, run = br)
  Qd <- data.table(name = indivnames)
  for (j in seq_len(k)) Qd[, paste0("Q", j) := Qk[, j]]
  fwrite(Qd, file.path(OUT, sprintf("Q_K%d.tsv", k)), sep = "\t")
}

cat(sprintf("\nTotal wall time: %.1f min\n",
            as.numeric(Sys.time() - t0, units = "mins")))
cat(sprintf("Outputs in: %s\n", OUT))
