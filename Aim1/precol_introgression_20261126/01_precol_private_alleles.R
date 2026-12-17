# 01_precol_private_alleles.R
# Author: Benjamin Narh-Madey
#
# Question (H4, exploratory): do the Senegalese Precol interspecific lines
# carry genome segments with alleles absent from the cultivated pools, as
# expected if they hold wild-Arachis introgressions?
#
# Definitions (K = 3 sNMF clusters; Precol = accession name contains "Preco"):
#   cultivated reference = C1 + C2 minus any Precol line (3 Precol sit in C2)
#                          minus the 12CS lines
#   Precol-enriched allele at a marker = allele with frequency >= 0.25 among the
#                          114 Precol lines and <= 0.02 in the cultivated reference
# Positive control: the 9 "12CS" chromosome-segment substitution lines (Fleur11
# background carrying segments of an A. ipaensis x A. duranensis synthetic;
# Fonceka et al. 2012, as described by Condé et al. 2023). If an allele that is
# rare in cultivated groundnut is wild-derived, the 12CS lines are the one
# independent group expected to carry it too.
# Segments: runs of Precol-enriched markers on the same chromosome with gaps
# <= 5 Mb between consecutive enriched markers.
# Null: the same count computed after permuting Precol membership among all
# non-12CS accessions (200 permutations) gives the number of "enriched"
# markers expected for a random set of 114 lines.
suppressPackageStartupMessages(library(data.table))
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim1", "precol_introgression_20261126")
gf  <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; nm <- gf$accessions
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(G), marker)]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(nm, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max)
is_pre <- grepl("Preco", nm); is_cs <- grepl("12CS", nm)
cult <- cl %in% c(1, 2) & !is_pre & !is_cs
cat("Precol:", sum(is_pre), " 12CS:", sum(is_cs), " cultivated ref:", sum(cult), "\n")
af <- function(idx) colMeans(G[idx, , drop = FALSE], na.rm = TRUE) / 2
enriched <- function(grp) { fp <- af(grp); fc <- af(cult & !grp)
  alt <- fp >= 0.25 & fc <= 0.02; ref <- (1 - fp) >= 0.25 & (1 - fc) <= 0.02; list(hit = alt | ref, dir_alt = alt) }
e <- enriched(is_pre)
hits <- which(e$hit); cat("Precol-enriched markers:", length(hits), "\n")
# 12CS carriage of the Precol-enriched allele
cs_carry <- sapply(hits, function(j) { a <- if (e$dir_alt[j]) 2 else 0; g <- G[is_cs, j]; mean(abs(g - a) <= 1, na.rm = TRUE) })
cult_carry <- sapply(hits, function(j) { a <- if (e$dir_alt[j]) 2 else 0; g <- G[cult, j]; mean(abs(g - a) <= 1, na.rm = TRUE) })
pre_carry <- sapply(hits, function(j) { a <- if (e$dir_alt[j]) 2 else 0; g <- G[is_pre, j]; mean(abs(g - a) <= 1, na.rm = TRUE) })
tab <- data.table(marker = colnames(G)[hits], chr = map$chr[hits], pos = map$pos[hits],
                  precol_carrier_frac = pre_carry, cs12_carrier_frac = cs_carry, cultivated_carrier_frac = cult_carry)[order(chr, pos)]
tab[, seg := cumsum(c(TRUE, chr[-1] != chr[-.N] | diff(pos) > 5e6)), ]
segs <- tab[!grepl("scaffold", chr), .(n_markers = .N, start = min(pos), end = max(pos), mean_precol = mean(precol_carrier_frac),
                mean_12CS = mean(cs12_carrier_frac), mean_cult = mean(cultivated_carrier_frac)), by = .(seg, chr)]
fwrite(tab, file.path(OUT, "precol_enriched_markers.tsv"), sep = "\t")
fwrite(segs, file.path(OUT, "precol_enriched_segments.tsv"), sep = "\t")
# null
pool <- which(!is_cs & cl %in% 1:3)
nullc <- replicate(200, { g <- rep(FALSE, length(nm)); g[sample(pool, sum(is_pre))] <- TRUE
  fp <- af(g); fc <- af(cult & !g); sum((fp >= 0.25 & fc <= 0.02) | ((1 - fp) >= 0.25 & (1 - fc) <= 0.02)) })
# 12CS-own enriched markers, for overlap
e_cs <- { fp <- af(is_cs); fc <- af(cult); (fp >= 0.25 & fc <= 0.02) | ((1 - fp) >= 0.25 & (1 - fc) <= 0.02) }
summ <- data.table(n_precol = sum(is_pre), n_12CS = sum(is_cs), n_cultivated_ref = sum(cult),
  precol_enriched = length(hits), null_mean = mean(nullc), null_max = max(nullc),
  n_segments_ge3 = segs[n_markers >= 3, .N],
  frac_hits_12CS_carry_ge_1of9 = mean(cs_carry > 0), median_12CS_carry = median(cs_carry),
  cs12_enriched = sum(e_cs), overlap_precol_cs12 = sum(e_cs[hits]))
fwrite(summ, file.path(OUT, "precol_enrichment_summary.tsv"), sep = "\t")
print(summ); options(width = 200); print(segs[n_markers >= 3][order(-n_markers)][1:min(.N, 25)])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
