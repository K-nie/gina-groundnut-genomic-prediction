# 01_build_supplementary_tables.R
# Author: Benjamin Narh-Madey
#
# Supplementary Tables S1-S3 for the GINA rewrite (26 Nov 2026), written
# straight from the analysis outputs (no typed values).
#   S1  within vs cross prediction, both designs, with the corrected resampled
#       t-test (26 + 26 tests)       <- gs_structure_aware_20261126
#   S2  single-trait cross/within ratios, paired design (26)
#   S3  exploratory association scans (36 + 12 + 36 scans, Supplementary Note 2)
suppressPackageStartupMessages(library(data.table))
P   <- normalizePath(file.path("..", "..", ".."))  # project root; run from this folder
A2  <- file.path(P, "Aim2"); OUT <- file.path(P, "Manuscript", "rewrite_20261126", "supplementary")
tl <- c(Hundred_SeedWgt_g = "Hundred-seed weight", Hundred_PodWgt_g = "Hundred-pod weight", SW_mm = "Seed width", SL_mm = "Seed length",
  PW_mm = "Pod width", PL_mm = "Pod length", SHpct = "Shelling percentage", PHM_cm = "Plant height", DFF = "Days to first flower",
  DM = "Days to maturity", ELS_SV = "Early leaf spot severity", LLS_SV = "Late leaf spot severity", RS_SV = "Rust severity")
r3 <- function(x) round(x, 3)
tt <- fread(file.path(A2, "gs_structure_aware_20261126", "corrected_resampled_ttest.tsv"))
cv <- fread(file.path(A2, "gs_structure_aware_20261126", "structure_aware_cv_summary.tsv"))
wt <- fread(file.path(A2, "gs_structure_aware_20261126", "within_cycle_deconfounded_summary.tsv"))
a <- merge(cv[, .(trait, target, n_train, within, cross)], tt[design == "paired_pooled_cycles", .(trait, target, J, mean_d, ci_lo, ci_hi, p, p_holm)], by = c("trait", "target"))
a[, `:=`(design = "Paired, both trials", trial = "LC + SC")]
b <- merge(wt[, .(trait, trial = cycle, target, n_train, within, cross)], tt[design == "within_one_trial", .(trait, target, trial = cycle, J, mean_d, ci_lo, ci_hi, p, p_holm)], by = c("trait", "target", "trial"))
b[, design := "Within one trial"]
s1 <- rbind(a, b, use.names = TRUE)
stopifnot(nrow(s1) == 52, !anyNA(s1$mean_d))
s1 <- s1[, .(Design = design, Trial = trial, Trait = tl[trait], Target = fifelse(target == "C1", "C1 hypogaea", "C2 fastigiata"),
  n_train, Within = r3(within), Cross = r3(cross), `Within - cross` = r3(mean_d), `95% CI low` = r3(ci_lo), `95% CI high` = r3(ci_hi),
  J, p = signif(p, 3), `p (Holm)` = signif(p_holm, 3))][order(Design, Trait, Target)]
s2 <- cv[, .(Trait = tl[trait], Target = fifelse(target == "C1", "C1 hypogaea", "C2 fastigiata"), Within = r3(within), Cross = r3(cross),
  `Cross / within` = r3(cross / within))][order(Trait, Target)]
e1 <- fread(file.path(A2, "gwas_2026_fixed_20261126", "gwas_expanded_per_trait_summary.tsv"))[, .(Family = "All traits x cycle", Subspecies = "Both", Cycle = cycle, Trait = trait, n = n_acc, max_nlogp, n_above_4, n_above_bonf)]
e2 <- fread(file.path(A2, "disease_gwas_2026_fixed_20261126", "disease_gwas_per_trait.tsv"))[, .(Family = "Disease x cycle", Subspecies = "Both", Cycle = cycle, Trait = paste(disease, metric), n = n_acc, max_nlogp, n_above_4, n_above_bonf)]
e3 <- fread(file.path(A2, "within_cluster_gwas_2026_fixed_20261126", "within_cluster_per_trait_summary.tsv"))[, .(Family = "Within subspecies", Subspecies = fifelse(cluster == 1, "C1 hypogaea", "C2 fastigiata"), Cycle = cycle, Trait = trait, n = n_acc, max_nlogp, n_above_4, n_above_bonf)]
s3 <- rbind(e1, e2, e3); s3[, max_nlogp := round(max_nlogp, 2)]
setnames(s3, c("max_nlogp", "n_above_4", "n_above_bonf"), c("Max -log10 p", "Markers -log10 p >= 4", "Markers above Bonferroni (5.23)"))
stopifnot(nrow(s3) == 84)
fwrite(s1, file.path(OUT, "Supplementary_Table_S1.tsv"), sep = "\t")
fwrite(s2, file.path(OUT, "Supplementary_Table_S2.tsv"), sep = "\t")
fwrite(s3, file.path(OUT, "Supplementary_Table_S3.tsv"), sep = "\t")
cat("S1", nrow(s1), " S2", nrow(s2), " S3", nrow(s3), "\n")
cat("S1 paired positive:", s1[Design == "Paired, both trials", sum(`Within - cross` > 0)], " CI>0:", s1[Design == "Paired, both trials", sum(`95% CI low` > 0)],
    " Holm<0.05:", s1[, sum(`p (Holm)` < 0.05)], "\n")
cat("S1 within-trial positive:", s1[Design == "Within one trial", sum(`Within - cross` > 0)], " CI>0:", s1[Design == "Within one trial", sum(`95% CI low` > 0)], "\n")
cat("S3 marker-wise hits by family:\n"); print(s3[`Markers above Bonferroni (5.23)` > 0, .N, by = Family])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
