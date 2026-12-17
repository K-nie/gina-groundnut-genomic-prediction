# 04_build_supplementary_S4_S16.R
# Author: Benjamin Narh-Madey
#
# Supplementary Tables S4-S16 (review round 8, 14 Dec 2026): every Results
# statistic that had no table now has one. Values are read straight from the
# analysis outputs (no typed values) and rounded to 3 decimals. Numbered in
# order of first citation in the Results.
#   S4  pooled vs within training set, matched folds       gs_structure_aware_20261126
#   S5  within vs cross under BayesB, RKHS, non-admixed GBLUP  robustness_20261127
#   S6  LD-phase consistency by marker distance             gs_mechanism_20261127, robustness_20261127
#   S7  single-trial variance components and Cullis H2      phenotype_twostage_20261126
#   S8  two-season variance components, r_B, LRT, rank retention, per-season residual check
#   S9  genome-wide null thresholds, three subspecies codings  gwas_pooled_20261126
#   S10 top-marker robustness and effects by subspecies     robustness_20261127, gwas_locus_by_subspecies_20261127
#   S11 curated literature QTL                              literature_qtl_verified_20261126
#   S12 learning curves, Daetwyler fits and break-even      gs_learning_curves_gain_20261127
#   S13 reaction-norm model (CV1, CV2)                      gs_reaction_norm_20261127
#   S14 multi-trait prediction of seed and pod weight       gs_multitrait_20261127
#   S15 disease and seed-weight genetic correlations        gs_multitrait_20261127, robustness_20261127
#   S16 trait-aware core vs published GINA core             core_validation_20261126
# Run from this folder: Rscript 04_build_supplementary_S4_S16.R
suppressPackageStartupMessages(library(data.table))
P  <- normalizePath(file.path("..", "..", ".."))  # project root; run from this folder
A2 <- file.path(P, "Aim2")
rd <- function(f) fread(file.path(A2, f))
tl <- c(Hundred_SeedWgt_g = "Hundred-seed weight", Hundred_PodWgt_g = "Hundred-pod weight", SW_mm = "Seed width", SL_mm = "Seed length",
  PW_mm = "Pod width", PL_mm = "Pod length", SHpct = "Shelling percentage", PHM_cm = "Plant height", DFF = "Days to first flower",
  DM = "Days to maturity", ELS_SV = "Early leaf spot severity", LLS_SV = "Late leaf spot severity", RS_SV = "Rust severity")
lab <- function(x) fifelse(x %in% names(tl), tl[x], x)
tg  <- function(x) fifelse(x == "C1", "C1 hypogaea", fifelse(x == "C2", "C2 fastigiata", x))
r3  <- function(d) { for (j in names(d)) if (is.double(d[[j]])) set(d, j = j, value = signif(round(d[[j]], 3), 6)); d }
out <- list()

pv <- rd("gs_structure_aware_20261126/pooled_vs_within_matched.tsv")
out$S4 <- pv[, .(Trait = lab(trait), Target = tg(target), `Training set` = arm, `Within (full)` = within_full, `Arm accuracy` = arm_acc,
  `Arm - within` = d, `95% CI low` = lo, `95% CI high` = hi, J, p, `p (Holm)` = p_holm)]

gm <- rd("robustness_20261127/subspecies_gap_models_summary.tsv")
out$S5 <- gm[, .(Trait = lab(trait), Target = tg(target), Model = model, n_train, Within = within, Cross = cross,
  `Within - cross` = d, `95% interval low` = d_lo, `95% interval high` = d_hi, `Within - cross, GBLUP paired` = d_GBLUP_primary)]

ld1 <- rd("gs_mechanism_20261127/ld_phase_consistency.tsv"); ld2 <- rd("robustness_20261127/ld_phase_alt_maf010.tsv")
out$S6 <- merge(ld1[, .(Distance = bin, `Marker pairs` = n_pairs, `C1 vs C2` = phase_C1_vs_C2, `C2 half vs C2 half` = phase_C2a_vs_C2b,
  `Mean r2 C1` = mean_r2_C1, `Mean r2 C2` = mean_r2_C2)],
  ld2[, .(Distance = bin, `Marker pairs, all lines MAF >= 0.10` = n_pairs, `C1 vs C2, all lines MAF >= 0.10` = phase_allC1_vs_allC2,
  `C1 half vs C1 half, MAF >= 0.10` = phase_C1a_vs_C1b)], by = "Distance", sort = FALSE)

h2 <- rd("phenotype_twostage_20261126/single_trial_variance_H2.tsv")
out$S7 <- h2[, .(Trial = env, Trait = lab(trait), `Genotypes` = n_geno, Plots = n_plots, `s2 genotype` = s2G, `s2 block` = s2block,
  `s2 replicate` = s2rep, `s2 residual` = s2e, `H2 (Cullis)` = H2_cullis, `Mean PEV of difference` = vbar_delta)]

vc <- rd("phenotype_twostage_20261126/two_season_variance_components.tsv")
rr <- rd("robustness_20261127/season_rank_retention.tsv"); hr <- rd("robustness_20261127/season_hetres_sommer.tsv")
s8 <- merge(vc, rr, by = c("cycle", "trait")); s8 <- merge(s8, hr[, .(cycle, trait, r_B_hetres)], by = c("cycle", "trait"))
out$S8 <- s8[, .(Trial = cycle, Trait = lab(trait), Genotypes = n_geno, Plots = n_plots, `s2 G` = s2G, `s2 GxS` = s2GxS, `s2 residual` = s2e,
  r_B, `s2 GxS / s2 G` = GxS_to_G, `H2 across seasons` = H2_cullis_across, `LRT GxS` = LRT_GxS, `p GxS (halved)` = p_GxS,
  `Spearman S1-S2` = spearman, `Spearman low` = sp_lo, `Spearman high` = sp_hi, `Top-20% retention` = top20_retention,
  `Retention low` = top_lo, `Retention high` = top_hi, `r_B, per-season residual` = r_B_hetres)]

nl <- rbindlist(list(
  rd("gwas_pooled_20261126/valid_null_thresholds.tsv")[, coding := "None (K only)"],
  rd("gwas_pooled_20261126/qk_valid_null_thresholds.tsv")[, coding := "K = 3 cluster label"],
  rd("gwas_pooled_20261126/qcont_valid_null_thresholds.tsv")[, coding := "Continuous ancestry Q1, Q2"]), use.names = TRUE)
out$S9 <- nl[, .(Trait = lab(trait), `Subspecies coding` = coding, n, Markers = m, `Top marker` = top_marker, `Max -log10 p` = obs_max,
  `Threshold, parametric 5%` = thr_parametric95, `p genome-wide, parametric` = p_parametric,
  `Threshold, permutation 5%` = thr_whitened_perm95, `p genome-wide, permutation` = p_whitened_perm)][order(Trait, `Subspecies coding`)]

rb <- rd("robustness_20261127/gwas_robustness.tsv"); le <- rd("gwas_locus_by_subspecies_20261127/locus_effects_by_subspecies.tsv")
s10 <- merge(rb, le[, !c("chr"), with = FALSE], by = c("marker", "trait", "source"))
out$S10 <- s10[, .(Marker = marker, Trait = lab(trait), Model = source, Chromosome = sub("^Ara(du|ip)\\.", "", chr), `Position (bp)` = pos,
  `-log10 p primary` = nlogp_primary, `-log10 p LOCO kinship` = nlogp_LOCO, `-log10 p SC only` = nlogp_SC, `SC same direction` = dir_SC_matches,
  `-log10 p LC only` = nlogp_LC, `LC same direction` = dir_LC_matches, `-log10 p inverse-normal` = nlogp_invnorm, `-log10 p raw BLUE` = nlogp_rawBLUE,
  `Subsample top within 1 Mb` = subsample_top_within_1Mb, `Subsample -log10 p >= 3` = subsample_cand_nlogp_ge3,
  `Freq. increasing allele C1` = freq_inc_C1, `C2` = freq_inc_C2, `C3` = freq_inc_C3, `Effect pooled (SD)` = b_pooled, `SE pooled` = se_pooled,
  `Effect C1` = b_C1, `SE C1` = se_C1, `n C1` = n_C1, `Effect C2` = b_C2, `SE C2` = se_C2, `n C2` = n_C2, `z heterogeneity` = z_het, `p heterogeneity` = p_het)]

lq <- rd("literature_qtl_verified_20261126/literature_qtl_verified.tsv")
out$S11 <- lq[, .(Trait = trait, Chromosome = chr, `Start (bp)` = start_bp, `End (bp)` = end_bp, `Peak (bp)` = peak_bp, Assembly = assembly,
  Markers = markers, Population = population, Citation = citation, DOI = doi, `Location in source` = where_in_paper, `Position check` = verification_status)]

ls <- rd("gs_learning_curves_gain_20261127/learning_curve_sensitivity.tsv")
out$S12 <- ls[, .(Trait = lab(trait), Subspecies = tg(subspecies), `H2 within trial` = H2, `N current` = N_now, `PA current` = PA_now,
  `Break-even, current` = breakeven_now, `h2 fixed fit` = h2_fixed, `Me fixed fit` = Me_fixed, `h2 free fit` = h2_free, `Me free fit` = Me_free,
  `PA 300, fixed` = PA_fix300, `Break-even 300, fixed` = breakeven_fix300, `low` = breakeven_fix300_lo, `high` = breakeven_fix300_hi,
  `PA 500, fixed` = PA_fix500, `Break-even 500, fixed` = breakeven_fix500, `low ` = breakeven_fix500_lo, `high ` = breakeven_fix500_hi,
  `PA 300, free` = PA_free300, `Break-even 300, free` = breakeven_free300, `PA 500, free` = PA_free500, `Break-even 500, free` = breakeven_free500)]

rn <- rd("gs_reaction_norm_20261127/reaction_norm_cv_summary.tsv")
out$S13 <- rn[, .(Trait = lab(trait), Trial = cycle, Lines = n_lines, Scheme = cv, `Main-effect model` = M1, `Reaction-norm model` = M2, Gain = gain_M2)]

mt <- rd("gs_multitrait_20261127/mt_seedweight_cv_summary.tsv")
out$S14 <- mt[, .(Trait = lab(focal), Lines = n, `Single-trait GBLUP` = ST, `Multi-trait` = MT, `Season-1 traits only` = PHEN,
  `Multi - single` = MT_minus_ST, `Min over repeats` = MT_minus_ST_min, `Max over repeats` = MT_minus_ST_max)]

rg <- rd("gs_multitrait_20261127/disease_seedweight_genetic_correlations.tsv"); rq <- rd("robustness_20261127/disease_rg_reml_vs_bayes.tsv")
s15 <- merge(rg, rq[, .(trait1, trait2, rg_REML)], by = c("trait1", "trait2"), all.x = TRUE)
out$S15 <- s15[, .(`Trait 1` = lab(trait1), `Trait 2` = lab(trait2), `r_g (Bayesian)` = r_g, `95% CrI low` = lo, `95% CrI high` = hi,
  `r_g (REML)` = rg_REML, `Phenotypic r` = r_p, `Lines` = n_pairs)]

cvd <- rd("core_validation_20261126/core_validation_summary.tsv")
out$S16 <- cvd[, .(`Core size` = K, Validation = validation, Core = core, `Phenotyped lines in core` = n_pheno, Spread = spread,
  `Random-core mean` = null_mean, `Percentile vs random` = null_pct, `GINA core spread` = gina_spread, `% vs GINA core` = pct_vs_GINA)]

for (k in names(out)) { d <- r3(copy(out[[k]])); stopifnot(nrow(d) > 0)
  fwrite(d, paste0("Supplementary_Table_", k, ".tsv"), sep = "\t"); cat(k, nrow(d), "rows,", ncol(d), "columns\n") }
writeLines(capture.output(sessionInfo()), "sessionInfo_04.txt")
