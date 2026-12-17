# 01_build_main_tables.R
# Author: Benjamin Narh-Madey
#
# Main-text Tables 1-5 of the GINA rewrite, written as markdown straight from
# the cleaned analysis outputs (27 Nov 2026 re-run), so no value is typed.
#   Table 1 <- gs_structure_aware_20261126 (paired design, corrected t-test)
#   Table 2 <- simulation_20261127/pooled_ratio_dependent.tsv (8 effective traits)
#   Table 3 <- trait_means_20261215/trait_means_by_subspecies.tsv
#   Table 4 <- gwas_pooled_20261126 null tables + locus_effects_by_subspecies
#   Table 5 <- gs_reaction_norm_20261127 + gs_multitrait_20261127
suppressPackageStartupMessages(library(data.table))
P  <- normalizePath(file.path("..", "..", ".."))  # project root; run from this folder
A2 <- file.path(P, "Aim2"); OUT <- file.path(P, "Manuscript", "rewrite_20261126", "tables")
tl <- c(Hundred_SeedWgt_g = "Hundred-seed weight", Hundred_PodWgt_g = "Hundred-pod weight", PL_mm = "Pod length",
  SW_mm = "Seed width", SHpct = "Shelling %", DFF = "Days to first flower", DM = "Days to maturity", PHM_cm = "Plant height", PW_mm = "Pod width", SL_mm = "Seed length", RS_SV = "Rust severity", ELS_SV = "ELS severity", LLS_SV = "LLS severity")
f2 <- function(x) formatC(x, format = "f", digits = 2); neg <- function(s) gsub("-", "−", s)
fp <- function(p) neg(ifelse(p < 0.001, formatC(p, format = "e", digits = 1), ifelse(p < 0.01, formatC(p, format = "f", digits = 4), formatC(p, format = "f", digits = 3))))
## Table 1
cv <- fread(file.path(A2, "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))
tt <- fread(file.path(A2, "gs_structure_aware_20261126", "corrected_resampled_ttest.tsv"))[design == "paired_pooled_cycles"]
t1 <- merge(cv[, .(trait, target, within, cross)], tt[, .(trait, target, mean_d, ci_lo, ci_hi, p, p_holm)], by = c("trait", "target"))
# rows: seed and pod weight, plus every trait with at least one interval excluding zero (both targets)
keep <- unique(c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", t1[ci_lo > 0 | ci_hi < 0, trait]))
t1 <- t1[trait %in% keep]
t1[, ord := match(trait, c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "PL_mm", "SW_mm", "SHpct", "RS_SV", "ELS_SV", "LLS_SV", "DFF", "DM", "PHM_cm", "PW_mm", "SL_mm"))]; setorder(t1, ord, target)
L1 <- c("| Trait | Target | Within | Cross | Within − cross (95% CI) | p | p (Holm) |", "|---|---|---|---|---|---|---|",
  t1[, sprintf("| %s | %s | %s | %s | %s (%s, %s) | %s | %s |", tl[trait], target, neg(f2(within)), neg(f2(cross)), neg(f2(mean_d)),
    neg(ifelse(abs(ci_lo) < 0.005, formatC(ci_lo, format = "f", digits = 3), f2(ci_lo))), neg(f2(ci_hi)), fp(p), fp(p_holm))])
## Table 2
pr <- fread(file.path(A2, "simulation_20261127", "pooled_ratio_dependent.tsv"))[h2_set == "all" & (n_eff_traits %in% c(8, 1))]
t2 <- dcast(pr, set + observed ~ rho, value.var = c("sim_mean", "lo95", "hi95"))
cell <- function(m, l, h) neg(sprintf("%s (%s, %s)", f2(m), f2(l), f2(h)))
L2 <- c("| Test set | Tests (effective traits) | Observed | ρ = 1 | ρ = 0.5 | ρ = 0 |", "|---|---|---|---|---|---|",
  t2[, sprintf("| %s | %s | %s | %s | %s | %s |", fifelse(set == "all_26", "All traits", "Seed and pod weight"), fifelse(set == "all_26", "26 (8)", "4 (1)"),
    f2(observed), cell(sim_mean_1, lo95_1, hi95_1), cell(sim_mean_0.5, lo95_0.5, hi95_0.5), cell(sim_mean_0, lo95_0, hi95_0))][c(1, 2)])
## Table 4 (GWAS null thresholds)
G <- file.path(A2, "gwas_pooled_20261126")
nl <- rbind(fread(file.path(G, "valid_null_thresholds.tsv"))[, model := "K"], fread(file.path(G, "qk_valid_null_thresholds.tsv"))[, model := "Q+K, label"],
  fread(file.path(G, "qcont_valid_null_thresholds.tsv"))[, model := "Q+K, ancestry"])
mp <- unique(fread(file.path(G, "emmax_pooled_all.tsv"))[, .(marker, chr, pos)])
nl <- merge(nl, mp, by.x = "top_marker", by.y = "marker", all.x = TRUE)
lf <- fread(file.path(A2, "gwas_locus_by_subspecies_20261127", "locus_effects_by_subspecies.tsv"))
nl <- merge(nl, unique(lf[, .(top_marker = marker, trait, f1 = freq_inc_C1, f2 = freq_inc_C2)]), by = c("top_marker", "trait"), all.x = TRUE)
nl[, ord := match(trait, c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV"))][, mo := match(model, c("K", "Q+K, label", "Q+K, ancestry"))]
setorder(nl, ord, mo)
nl[, status := fifelse(p_parametric < 0.05 & p_whitened_perm < 0.05, "significant", fifelse(p_parametric < 0.10 & p_whitened_perm < 0.10, "suggestive", "—"))]
L4 <- c("| Trait | Model | Top marker (Chr, Mb) | −log₁₀ p | p_GW para. / perm. | Call | Increasing-allele freq. C1 / C2 |", "|---|---|---|---|---|---|---|",
  nl[, sprintf("| %s | %s | %s (%s, %s) | %s | %s / %s | %s | %s |", tl[trait], model, top_marker, sub("^Ara(du|ip)\\.", "", chr), formatC(pos / 1e6, format = "f", digits = 2),
    f2(obs_max), formatC(p_parametric, format = "f", digits = 3), formatC(p_whitened_perm, format = "f", digits = 3), status,
    fifelse(is.na(f1), "—", sprintf("%.3f / %.3f", f1, f2)))])
## Table 3 (phenotype means by subspecies)
tm <- fread(file.path(A2, "trait_means_20261215", "trait_means_by_subspecies.tsv"))
# Manuscript style for small p: 4.9×10^-7^, not 4.9e-07.
ph3 <- function(p) vapply(p, function(x) {
  if (x >= 0.001) return(formatC(x, format = "f", digits = if (x < 0.1) 3 else 2))
  e <- formatC(x, format = "e", digits = 1)
  sprintf("%s×10^%d^", sub("e.*", "", e), as.integer(sub(".*e", "", e)))
}, character(1))
sgn2 <- function(x) neg(sprintf("%s%s", ifelse(x >= 0, "+", ""), formatC(x, format = "f", digits = 2)))
L3 <- c("| Trait | Lines (C1 / C2) | C1 mean ± SD | C2 mean ± SD | C2 − C1, adjusted (SE) | p (Holm) |", "|---|---|---|---|---|---|",
  tm[, sprintf("| %s | %d / %d | %s | %s | %s (%s) | %s |", trait, n_C1, n_C2, mean_sd_C1, mean_sd_C2,
    sgn2(diff_C2_minus_C1_adj), formatC(se, format = "f", digits = 2), ph3(p_holm))])

## Table 5 (predictive ability with and without season information)
rn <- fread(file.path(A2, "gs_reaction_norm_20261127", "reaction_norm_cv_summary.tsv"))
rn_rows <- rbindlist(lapply(c("CV1", "CV2"), function(k)
  rbindlist(lapply(c("LC", "SC", "Both"), function(cy) {
    d <- if (cy == "Both") rn[cv == k] else rn[cv == k & cycle == cy]
    data.table(cv = k, trial = cy, base = mean(d$M1), si = mean(d$M2))
  }))))
mt <- fread(file.path(A2, "gs_multitrait_20261127", "mt_seedweight_cv_summary.tsv"))
f3 <- function(x) formatC(x, format = "f", digits = 3)
sgn <- function(x) neg(sprintf("%s%s", ifelse(x >= 0, "+", ""), f3(x)))
L5 <- c("| Comparison | Target | Trial | Baseline | Season-informed | Difference | Season-1 traits only |", "|---|---|---|---|---|---|---|",
  rn_rows[, sprintf("| Reaction norm | %s | %s | %s | %s | %s | – |", cv, trial, f3(base), f3(si), sgn(si - base))],
  mt[, sprintf("| Multi-trait | %s | S2 | %s | %s | %s | %s |", tl[focal], f3(ST), f3(MT), sgn(MT_minus_ST), f3(PHEN))])
writeLines(c("## Table 1", L1, "", "## Table 2", L2, "", "## Table 3", L3, "",
             "## Table 4", L4, "", "## Table 5", L5), file.path(OUT, "main_tables.md"))
cat(readLines(file.path(OUT, "main_tables.md")), sep = "\n")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
