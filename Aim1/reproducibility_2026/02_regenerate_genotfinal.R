# 02_regenerate_genotfinal.R
# Author: Benjamin Narh-Madey
#
# Reproduce the QC pipeline from African_germplasm_analysis.R lines 14-79
# to regenerate the genotfinal matrix that Corehunter consumed in 2019.
#
# Inputs:
#   AfricaGermplasmAllTogetherNumerical2.txt   raw 0/1/2/-1 dosage matrix
#                                              probeset_id, Chr_id, Start, then one column per accession
#
# Outputs:
#   reproducibility_2026/genotfinal.rds        accession x marker integer matrix
#   reproducibility_2026/genotfinal_dims.tsv   row/col counts, NA fraction, dosage summary
#
# QC steps (from Rami 2019):
#   1. Read raw matrix, treat -1 as missing.
#   2. Transpose to accessions x markers.
#   3. Compute het rate per marker (proportion of 1 calls).
#   4. Markers with het rate < 5%       -> keep as codominant SNPs.
#   5. Markers with het rate >= 5%      -> recode as dominant if only 2 dosage levels,
#                                          mapping the heterozygous 1 to whichever
#                                          homozygote is absent (0/1 -> 2, 1/2 -> 0).
#   6. Concatenate the two blocks: codominant + recoded dominant.
#   Expected dims: 1049 accessions x 8429 markers.

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "reproducibility_2026")
stopifnot(dir.exists(OUT))

raw_path <- file.path(PROJ, "AfricaGermplasmAllTogetherNumerical2.txt")

t0 <- Sys.time()
myfile <- fread(file = raw_path, na.strings = "-1")
cat(sprintf("read raw matrix in %.1fs: rows=%d, cols=%d\n",
            as.numeric(Sys.time() - t0, units = "secs"),
            nrow(myfile), ncol(myfile)))

stopifnot(all(c("probeset_id", "Chr_id", "Start") %in% colnames(myfile)))
probeset_id <- myfile$probeset_id

genot <- myfile[, !c("probeset_id", "Chr_id", "Start"), with = FALSE]
indivnames <- colnames(genot)
cat(sprintf("accessions = %d, markers (pre-QC) = %d\n", ncol(genot), nrow(genot)))

# Transpose to accessions x markers
genot <- t(as.matrix(genot))
stopifnot(nrow(genot) == length(indivnames))
cat(sprintf("transposed: %d x %d (accessions x markers)\n", nrow(genot), ncol(genot)))

# Dosage levels present
dosage_levels <- sort(unique(as.vector(genot)))
cat(sprintf("dosage levels present: %s\n",
            paste(ifelse(is.na(dosage_levels), "NA", as.character(dosage_levels)),
                  collapse = ", ")))

# Het rate per marker (count of dosage 1, ignoring NA)
nbh <- colSums(genot == 1, na.rm = TRUE)
het_frac <- nbh / nrow(genot)
cat(sprintf("markers with het frac <  5%%: %d\n", sum(het_frac < 0.05)))
cat(sprintf("markers with het frac >= 5%%: %d\n", sum(het_frac >= 0.05)))

# Codominant block: het rate < 5%
genoth5 <- genot[, het_frac < 0.05]
mkh5    <- probeset_id[het_frac < 0.05]
cat(sprintf("codominant block: %d x %d\n", nrow(genoth5), ncol(genoth5)))

# Dominant block: het rate >= 5%
genotH <- genot[, het_frac >= 0.05]
mkH    <- probeset_id[het_frac >= 0.05]
cat(sprintf("high-het block:   %d x %d\n", nrow(genotH), ncol(genotH)))

# Among high-het markers, keep only those with exactly 2 distinct dosage levels.
# Three patterns of 2-level markers:
#   {0,1}   apparent dominant alt-absent: 1 should map to 2 (allele dose 2)
#   {1,2}   apparent dominant ref-absent: 1 should map to 0 (allele dose 0)
#   {0,2}   already clean codominant tail, no recoding needed
genotHtab <- apply(genotH, 2, function(a) table(a))
howmanyallele <- vapply(genotHtab, length, integer(1))
keep_idx <- which(howmanyallele == 2)
genotHkeep    <- genotH[, keep_idx]
genotHkeeptab <- genotHtab[keep_idx]
mkHkeep       <- mkH[keep_idx]
cat(sprintf("high-het 2-level: %d markers retained (of %d high-het)\n",
            length(keep_idx), ncol(genotH)))

# Classify each retained marker by its dosage level set
level_sums <- vapply(genotHkeeptab,
                     function(t) sum(as.numeric(names(t))),
                     numeric(1))
is_01  <- level_sums == 1   # levels {0,1}: recode 1 -> 2
is_12  <- level_sums == 3   # levels {1,2}: recode 1 -> 0
is_02  <- level_sums == 2   # levels {0,2}: keep as-is
cat(sprintf("  patterns: {0,1}=%d  {1,2}=%d  {0,2}=%d  other=%d\n",
            sum(is_01), sum(is_12), sum(is_02),
            length(keep_idx) - sum(is_01) - sum(is_12) - sum(is_02)))

# Recode block {0,1}: 1 -> 2
rec_01 <- genotHkeep[, is_01, drop = FALSE]
rec_01[rec_01 == 1] <- 2
mk_01 <- mkHkeep[is_01]

# Recode block {1,2}: 1 -> 0
rec_12 <- genotHkeep[, is_12, drop = FALSE]
rec_12[rec_12 == 1] <- 0
mk_12 <- mkHkeep[is_12]

# Pass-through block {0,2}
rec_02 <- genotHkeep[, is_02, drop = FALSE]
mk_02 <- mkHkeep[is_02]

genotHkeeprec <- cbind(rec_12, rec_01, rec_02)
mkHkeeprec    <- c(mk_12, mk_01, mk_02)

genotfinal <- cbind(genoth5, genotHkeeprec)
mkfinal    <- c(mkh5, mkHkeeprec)
rownames(genotfinal) <- indivnames
colnames(genotfinal) <- mkfinal

cat(sprintf("\ngenotfinal: %d accessions x %d markers (Rami 2019 reported 1049 x 8429)\n",
            nrow(genotfinal), ncol(genotfinal)))

# Sanity: no marker should now carry a 1 from a {0,1} or {1,2} dominant SNP.
# Codominant markers can still carry 1 (true heterozygotes).
na_frac_overall <- mean(is.na(genotfinal))
cat(sprintf("overall NA fraction in genotfinal: %.4f\n", na_frac_overall))

cat("dosage table (genotfinal):\n")
print(table(as.vector(genotfinal), useNA = "ifany"))

saveRDS(list(genotfinal = genotfinal,
             markers = mkfinal,
             accessions = indivnames),
        file = file.path(OUT, "genotfinal.rds"))

dims <- data.table(
  step = c("raw", "post_het5_codominant", "post_het5_dominant_recoded", "genotfinal"),
  rows = c(nrow(genot), nrow(genoth5), nrow(genotHkeeprec), nrow(genotfinal)),
  cols = c(ncol(genot), ncol(genoth5), ncol(genotHkeeprec), ncol(genotfinal))
)
fwrite(dims, file.path(OUT, "genotfinal_dims.tsv"), sep = "\t")

cat(sprintf("\nWrote %s and %s\n",
            file.path(OUT, "genotfinal.rds"),
            file.path(OUT, "genotfinal_dims.tsv")))
