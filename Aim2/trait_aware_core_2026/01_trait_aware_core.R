# 01_trait_aware_core.R
# Author: Benjamin Narh-Madey
#
# Pure-R greedy trait-aware core selection. Compares the 2019 Rami
# marker-only Corehunter cores (set300 / set250 / set200) against a
# greedy core selected to jointly maximise marker diversity and
# trait dispersion.
#
# Objective for greedy add-one:
#   score(S) = w_M * mean pairwise IBS distance over S
#            + w_P * mean pairwise trait Euclidean distance over S (z-scored)
# with w_M = w_P = 0.5 by default. The greedy walk seeds with the
# empty set, then adds the accession that maximises the score gain
# until |S| = K. Always-selected = the breeder top10 list from
# Rami's coreh.R (123 lines minus 7 removed = 116).
#
# Inputs:
#   reproducibility_2026/genotfinal.rds       1049 x 8429 dosage
#   phenotype_met_2026/blues_long.tsv         per-trait BLUEs
#   gs_feasibility_2026/accession_bridge.tsv  T_code <-> geno_name
#   Coresets.xlsx                             Rami 2019 cores + breeder top10
#
# Outputs:
#   trait_aware_core_K{200,250,300}.tsv  membership table
#   compare_to_rami.tsv                  Jaccard overlap with Rami cores
#   figures/                              PNG + PDF diagnostics
#
# References:
#   Brown AHD. 1989. Core collections: a practical approach to genetic
#     resources management. Genome 31:818-824.
#   Frankel OH. 1984. Genetic perspectives of germplasm conservation.
#   De Beukelaer H et al. 2018. Core Hunter 3: flexible core subset
#     selection. BMC Bioinformatics 19:203.
#   Schoen DJ, Brown AHD. 1993. Conservation of allelic richness in
#     wild crop relatives. PNAS 90:10623-10627.

suppressPackageStartupMessages({
  library(data.table)
  library(openxlsx)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "trait_aware_core_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Load full genotype matrix
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal
indivnames <- gf$accessions
n_full <- length(indivnames)
cat(sprintf("full panel: %d accessions x %d markers\n", n_full, ncol(G)))

# Coresets.xlsx for Rami cores + breeder top10
cs <- as.data.table(read.xlsx(file.path(PROJ, "Coresets.xlsx"),
                              sheet = "Coresets", check.names = FALSE))
setnames(cs, make.names(colnames(cs)))
rami_set300 <- cs$name[!is.na(cs$set300) & cs$set300 == 1]
rami_set250 <- cs$name[!is.na(cs$set250) & cs$set250 == 1]
rami_set200 <- cs$name[!is.na(cs$set200) & cs$set200 == 1]
breeder_top <- cs$name[!is.na(cs$breederstpop10) & cs$breederstpop10 == 1]
# Match the Rami removed list from coreh.R (7 lines excluded)
removed <- c("Gh2-42_GhaII-OBOLO","Gh2-49_GhaII-AGBEYEYE","Sn-10_Sen-H75-0",
             "Ug-12_Oug-SERENUT 8R UG","Gh1-38_Gha-KPANIELLI",
             "Ml-48_ Mal-ICGVIS 14877","Tg-12_Tog-HG12")
breeder_top <- setdiff(breeder_top, removed)
cat(sprintf("breeder top10 (post removed): %d\n", length(breeder_top)))

# Mean-impute NAs in marker matrix for distance computation
G_imp <- G
col_means <- colMeans(G_imp, na.rm = TRUE)
na_idx <- which(is.na(G_imp), arr.ind = TRUE)
if (nrow(na_idx) > 0) G_imp[na_idx] <- col_means[na_idx[, 2]]

# Phenotype side: trait BLUEs from S1+S2 mean. Limit to traits shared SC + LC.
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]

# Wide BLUEs per (cycle, T_code, trait) over season-mean
blues_wide <- dcast(blues[, .(cycle = substr(env, 4, 5),
                              T_code = treatment, trait,
                              season = substr(env, 1, 2), BLUE)],
                    cycle + T_code + trait ~ season, value.var = "BLUE")
blues_wide[, mean_S1S2 := rowMeans(.SD, na.rm = TRUE), .SDcols = c("S1","S2")]
blues_wide <- merge(blues_wide,
                    bridge[, .(cycle, T_code, geno_name)],
                    by = c("cycle","T_code"))

# Use 8 traits matched across both cycles + both seasons
traits <- c("DFF","DM","PHM_cm","PL_mm","PW_mm","SL_mm","SW_mm","SHpct")
ph_long <- blues_wide[!is.na(geno_name) & trait %in% traits,
                      .(geno_name, trait, mean_S1S2)]
ph_wide <- dcast(ph_long, geno_name ~ trait,
                 value.var = "mean_S1S2", fun.aggregate = mean)
# z-score traits to put them on a common scale
ph_mat <- as.matrix(ph_wide[, -1])
ph_mat <- scale(ph_mat, center = TRUE, scale = TRUE)
rownames(ph_mat) <- ph_wide$geno_name
ph_acc <- rownames(ph_mat)

cat(sprintf("phenotyped accessions: %d\n", length(ph_acc)))

# --- Greedy selection -------------------------------------------------------
# Score = w_M * mean pairwise IBS dist (on G_imp standardised) +
#         w_P * mean pairwise trait Euclidean dist (already z-scored).
# Treat un-phenotyped accessions as contributing 0 to phenotype-distance
# components (effectively the marker-only score). Hybrid approach.

W_M <- 0.5
W_P <- 0.5

# Pre-compute pairwise distances on the full panel for marker side (~1049 x 1049).
# Memory: 1049^2 x 8 bytes ~= 9 MB. Fine.
cat("computing pairwise marker distance...\n")
t0 <- Sys.time()
# Manhattan/2 distance (IBS distance)
IBS_dist <- as.matrix(dist(G_imp, method = "manhattan")) / (2 * ncol(G_imp))
cat(sprintf("  %.1f s\n", as.numeric(Sys.time() - t0, units = "secs")))

# Phenotype distance: 282 x 282 (only phenotyped). For pairs where one
# accession is un-phenotyped, treat the contribution as 0.
cat("computing pairwise phenotype distance (matched subset only)...\n")
PH_dist <- as.matrix(dist(ph_mat, method = "euclidean")) / ncol(ph_mat)
ph_idx_in_full <- match(ph_acc, indivnames)
cat(sprintf("  matched: %d / %d phenotyped accessions are in full genotype matrix\n",
            sum(!is.na(ph_idx_in_full)), length(ph_acc)))
ph_idx_in_full <- ph_idx_in_full[!is.na(ph_idx_in_full)]
# Build full 1049x1049 phenotype-distance matrix with 0 for missing pairs
PH_dist_full <- matrix(0, nrow = n_full, ncol = n_full)
phenotyped_in_full <- ph_acc %in% indivnames
ph_acc_in_full <- ph_acc[phenotyped_in_full]
ph_idx <- match(ph_acc_in_full, indivnames)
PH_dist_full[ph_idx, ph_idx] <- PH_dist[match(ph_acc_in_full, rownames(PH_dist)),
                                         match(ph_acc_in_full, rownames(PH_dist))]
rownames(PH_dist_full) <- colnames(PH_dist_full) <- indivnames

# Greedy add-one: at each step pick accession j that maximises
#   delta_score = (1/(|S|+1)) * [sum_{i in S}(W_M * IBS_dist[i,j] + W_P * PH_dist_full[i,j])
#                                - (|S|/|S|+1) * current_mean_pairwise_score]
# Simpler: just track sum of distances over current set and pick the
# accession that maximally INCREASES the sum-of-distances per increment.
greedy_select <- function(K, always = breeder_top, never = NULL,
                          w_M = W_M, w_P = W_P) {
  pool <- setdiff(indivnames, never)
  start_in <- intersect(always, pool)
  start_ix <- match(start_in, indivnames)
  if (length(start_in) > K) {
    stop(sprintf("|always.selected| > K (%d > %d)", length(start_in), K))
  }
  current_ix <- start_ix
  scored_marker <- function(j) {
    # marker distance gain = sum_{i in current} IBS_dist[i, j]
    if (length(current_ix) == 0) return(0)
    sum(IBS_dist[current_ix, j])
  }
  scored_pheno <- function(j) {
    if (length(current_ix) == 0) return(0)
    sum(PH_dist_full[current_ix, j])
  }
  remaining <- setdiff(seq_along(indivnames), c(current_ix,
                                                 which(indivnames %in% never)))
  while (length(current_ix) < K) {
    # Compute gain per candidate
    gain_M <- vapply(remaining, scored_marker, numeric(1))
    gain_P <- vapply(remaining, scored_pheno,  numeric(1))
    gain <- w_M * gain_M + w_P * gain_P
    best <- remaining[which.max(gain)]
    current_ix <- c(current_ix, best)
    remaining <- setdiff(remaining, best)
  }
  indivnames[current_ix]
}

# Run for K = 300, 250, 200 — but reuse the K = 300 selection nested
core300 <- greedy_select(300, never = grep("Preco", indivnames, value = TRUE))
# For 250 and 200, prune the 300 set by removing the lowest-contribution
# accessions (greedy backward elimination from set300, never removing
# always-selected breeder top).
prune_to <- function(set, target_K) {
  ix <- match(set, indivnames)
  always_ix <- match(breeder_top, indivnames)
  while (length(ix) > target_K) {
    rem_pool <- setdiff(ix, always_ix)
    if (length(rem_pool) == 0) break
    # Drop the one whose removal least reduces the sum-of-pairwise-distances
    drops <- vapply(rem_pool, function(j) {
      others <- setdiff(ix, j)
      sum(W_M * IBS_dist[others, j] + W_P * PH_dist_full[others, j])
    }, numeric(1))
    drop_ix <- rem_pool[which.min(drops)]
    ix <- setdiff(ix, drop_ix)
  }
  indivnames[ix]
}
core250 <- prune_to(core300, 250)
core200 <- prune_to(core250, 200)

cat(sprintf("\nGreedy trait-aware cores: 200=%d, 250=%d, 300=%d\n",
            length(core200), length(core250), length(core300)))

# Save membership tables
write_set <- function(set, K) {
  d <- data.table(name = set)
  d[, in_rami300 := name %in% rami_set300]
  d[, in_rami250 := name %in% rami_set250]
  d[, in_rami200 := name %in% rami_set200]
  d[, in_breederTop := name %in% breeder_top]
  fwrite(d, file.path(OUT, sprintf("trait_aware_core_K%d.tsv", K)), sep = "\t")
}
write_set(core200, 200)
write_set(core250, 250)
write_set(core300, 300)

# Jaccard / overlap with Rami
compare <- function(new, old, label) {
  inter <- length(intersect(new, old))
  uni   <- length(union(new, old))
  data.table(
    set = label,
    n_new = length(new), n_rami = length(old),
    intersect = inter, only_new = length(setdiff(new, old)),
    only_rami = length(setdiff(old, new)), jaccard = inter / uni
  )
}
cmp <- rbindlist(list(
  compare(core200, rami_set200, "set200"),
  compare(core250, rami_set250, "set250"),
  compare(core300, rami_set300, "set300")
))
fwrite(cmp, file.path(OUT, "compare_to_rami.tsv"), sep = "\t")
cat("\n--- comparison to Rami 2019 marker-only cores ---\n")
print(cmp)

# Diversity diagnostics: He, MAF, rare allele retention, trait dispersion
# Re-use the audit diversity helpers
diversity_diagnostic <- function(set_names, label) {
  idx <- match(set_names, indivnames)
  sub <- G[idx, , drop = FALSE]
  s  <- colSums(sub, na.rm = TRUE)
  n2 <- 2 * colSums(!is.na(sub))
  p  <- ifelse(n2 == 0, NA_real_, s / n2)
  maf <- pmin(p, 1 - p)
  he  <- 2 * p * (1 - p)
  # Trait dispersion: sum-of-variances across the 8 trait z-scores (only
  # for accessions in phenotyped subset)
  pheno_in_set <- intersect(set_names, ph_acc)
  ph_idx <- match(pheno_in_set, ph_acc)
  trait_var <- if (length(ph_idx) > 5) sum(apply(ph_mat[ph_idx, , drop = FALSE],
                                                  2, var, na.rm = TRUE)) else NA_real_
  data.table(
    set = label,
    n  = length(set_names),
    n_phenotyped = length(pheno_in_set),
    markers_segregating = sum(!is.na(maf) & maf > 0),
    mean_maf = mean(maf, na.rm = TRUE),
    mean_He  = mean(he, na.rm = TRUE),
    trait_var_total = trait_var
  )
}
diag <- rbindlist(list(
  diversity_diagnostic(indivnames,  "full_1049"),
  diversity_diagnostic(rami_set300, "rami_300"),
  diversity_diagnostic(core300,     "trait_aware_300"),
  diversity_diagnostic(rami_set250, "rami_250"),
  diversity_diagnostic(core250,     "trait_aware_250"),
  diversity_diagnostic(rami_set200, "rami_200"),
  diversity_diagnostic(core200,     "trait_aware_200")
))
fwrite(diag, file.path(OUT, "diversity_comparison.tsv"), sep = "\t")
cat("\n--- diversity comparison ---\n")
print(diag)

# Figure: Jaccard overlap bar
p1 <- ggplot(cmp, aes(set, jaccard)) +
  geom_col(width = 0.6, fill = "#1b6ca8") +
  geom_text(aes(label = sprintf("%.2f", jaccard)),
            vjust = -0.5, size = 4) +
  ylim(0, 1) +
  labs(x = NULL, y = "Jaccard overlap (trait-aware vs Rami marker-only)",
       title = "Trait-aware vs Rami 2019 cores",
       subtitle = "Same K, same always-selected breeder top10; greedy w_M = w_P = 0.5") +
  theme_minimal(base_size = 11)
save_fig(p1, "fig1_jaccard_vs_rami", 7, 5)

# Figure: trait variance comparison
diag_for_plot <- diag[set != "full_1049"]
diag_for_plot[, scheme := ifelse(grepl("rami", set), "Rami marker-only", "Trait-aware (greedy)")]
diag_for_plot[, k_set := sub(".*_", "", set)]
p2 <- ggplot(diag_for_plot, aes(k_set, trait_var_total, fill = scheme)) +
  geom_col(position = position_dodge(0.7), width = 0.6) +
  scale_fill_manual(values = c("Rami marker-only" = "#7f7f7f",
                                "Trait-aware (greedy)" = "#d62728")) +
  labs(x = "Core size", y = "Total trait variance retained (sum over 8 z-scored traits)",
       fill = NULL,
       title = "Trait dispersion in the core: marker-only vs trait-aware") +
  theme_minimal(base_size = 11)
save_fig(p2, "fig2_trait_variance", 7, 5)

cat(sprintf("\nOutputs in: %s\n", OUT))
