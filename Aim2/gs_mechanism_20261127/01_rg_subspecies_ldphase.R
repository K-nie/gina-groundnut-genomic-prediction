# 01_rg_subspecies_ldphase.R
# Author: Benjamin Narh-Madey
#
# Analysis 1 (mechanism behind H1): why does genomic prediction fail across
# the hypogaea (C1) / fastigiata (C2) boundary?
#  (a) Between-subspecies genetic correlation r_g per trait. Each trait is
#      split into two "traits" (value in C1 lines, value in C2 lines) and a
#      bivariate GBLUP is fitted (BGLR::Multitrait, RKHS kernel = VanRaden G on
#      all 283 phenotyped lines, unstructured genetic covariance, unstructured
#      residual, cycle as fixed effect). r_g = cov / sqrt(var1 var2) per
#      posterior sample. r_g near 1: the same marker effects act in both
#      subspecies; r_g well below 1: effects differ.
#      Positive control: the same model on two random halves of C2 (expected
#      r_g ~ 1), to show what the method returns when effects are shared.
#  (b) LD-phase consistency (de Roos et al. 2008): correlation, across marker
#      pairs, of signed LD r between C1 and C2, by physical distance bin. The
#      within-subspecies reference is two disjoint random C2 subsets of the same
#      size as C1 (Precol and 12CS lines excluded from all groups).
suppressPackageStartupMessages({ library(data.table); library(BGLR) })
set.seed(20261127)
P   <- "."
OUT <- file.path(P, "Aim2", "gs_mechanism_20261127")
IN  <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); G <- gx$G
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "DFF", "DM", "PHM_cm", "PL_mm", "PW_mm", "SL_mm", "SW_mm", "SHpct", "ELS_SV", "LLS_SV", "RS_SV")
NIT <- 12000; BURN <- 2000; THIN <- 10

unvech_r <- function(v) v[, 2] / sqrt(v[, 1] * v[, 3])
fit_bivar <- function(y1, y2, ids, cyc, tag) {
  Y <- cbind(y1, y2); K <- G[ids, ids]
  pre <- file.path(OUT, "bglr_tmp", paste0(tag, "_")); dir.create(dirname(pre), showWarnings = FALSE)
  f <- Multitrait(y = Y, ETA = list(list(X = matrix(cyc), model = "FIXED"), list(K = K, model = "RKHS", Cov = list(type = "UN"))),
                  resCov = list(type = "DIAG"), nIter = NIT, burnIn = BURN, thin = THIN, saveAt = pre, verbose = FALSE)
  om <- as.matrix(read.table(paste0(pre, "Omega_2.dat")))[-(1:(BURN / THIN)), , drop = FALSE]
  r <- unvech_r(om)
  data.table(r_g = mean(r), r_lo = quantile(r, .025), r_hi = quantile(r, .975), P_rg_lt_0.5 = mean(r < 0.5),
             var1 = mean(om[, 1]), var2 = mean(om[, 3]), n_samples = length(r))
}
res <- list()
for (tr in TRAITS) {
  d <- ph[trait == tr & is.finite(y_c) & cluster %in% c("C1", "C2")][order(geno, cycle == "LC")][!duplicated(geno)]
  ids <- d$geno; cyc <- as.numeric(d$cycle == "LC")
  y1 <- ifelse(d$cluster == "C1", d$y_c, NA); y2 <- ifelse(d$cluster == "C2", d$y_c, NA)
  r <- fit_bivar(y1, y2, ids, cyc, paste0("sub_", tr))
  res[[length(res) + 1]] <- cbind(data.table(trait = tr, contrast = "C1_vs_C2", n1 = sum(!is.na(y1)), n2 = sum(!is.na(y2))), r)
  if (tr %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "RS_SV", "PHM_cm")) {
    c2 <- which(d$cluster == "C2"); h <- sample(c2, floor(length(c2) / 2))
    y1c <- ifelse(seq_along(ids) %in% h, d$y_c, NA); y2c <- ifelse(seq_along(ids) %in% setdiff(c2, h), d$y_c, NA)
    r <- fit_bivar(y1c, y2c, ids, cyc, paste0("ctrl_", tr))
    res[[length(res) + 1]] <- cbind(data.table(trait = tr, contrast = "C2half_vs_C2half_control", n1 = sum(!is.na(y1c)), n2 = sum(!is.na(y2c))), r)
  }
  cat(tr, "done\n")
}
res <- rbindlist(res); fwrite(res, file.path(OUT, "rg_between_subspecies.tsv"), sep = "\t")
options(width = 200); print(res[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 2) else z)])

## (b) LD phase consistency ---------------------------------------------------------
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds")); Gm <- gf$genotfinal; nm <- gf$accessions
map <- fread(file.path(P, "Aim2", "gwas_2026", "marker_map.tsv"))[match(colnames(Gm), marker)]
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(nm, name)]
cl <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max)
ok <- !grepl("Preco|12CS", nm)
c1 <- which(cl == 1 & ok); c2 <- which(cl == 2 & ok)
c2a <- sample(c2, length(c1)); c2b <- sample(setdiff(c2, c2a), min(length(c1), length(c2) - length(c1)))
maf <- function(idx) { p <- colMeans(Gm[idx, ], na.rm = TRUE) / 2; pmin(p, 1 - p) }
keep <- which(maf(c1) >= 0.05 & maf(c2) >= 0.05 & !grepl("scaffold", map$chr))
mp <- map[keep][, j := keep][order(chr, pos)]
pairs <- mp[, { o <- list(); for (a in seq_len(.N)) { b <- which(pos > pos[a] & pos - pos[a] <= 2e6); if (length(b)) o[[a]] <- data.table(j1 = j[a], j2 = j[b], d = pos[b] - pos[a]) }; rbindlist(o) }, by = chr]
ldr <- function(idx) { X <- Gm[idx, ]; mapply(function(a, b) suppressWarnings(cor(X[, a], X[, b], use = "pairwise.complete.obs")), pairs$j1, pairs$j2) }
pairs[, `:=`(r_C1 = ldr(c1), r_C2a = ldr(c2a), r_C2b = ldr(c2b))]
pairs[, bin := cut(d, c(0, 1e5, 2.5e5, 5e5, 1e6, 2e6), labels = c("0-100kb", "100-250kb", "250-500kb", "0.5-1Mb", "1-2Mb"))]
ph_c <- pairs[is.finite(r_C1) & is.finite(r_C2a) & is.finite(r_C2b), .(n_pairs = .N,
  phase_C1_vs_C2 = cor(r_C1, r_C2a), phase_C2a_vs_C2b = cor(r_C2a, r_C2b),
  mean_r2_C1 = mean(r_C1^2), mean_r2_C2 = mean(r_C2a^2)), by = bin][order(bin)]
fwrite(ph_c, file.path(OUT, "ld_phase_consistency.tsv"), sep = "\t")
cat("groups: C1", length(c1), " C2a", length(c2a), " C2b", length(c2b), " markers", length(keep), "\n"); print(ph_c)
unlink(file.path(OUT, "bglr_tmp"), recursive = TRUE)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
