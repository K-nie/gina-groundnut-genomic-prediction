# Trait means by subspecies (line BLUEs used in all analyses) and by trial x season (entry BLUEs).
# Run from this folder:  Rscript 01_trait_means.R
ph <- read.delim("../analysis_inputs_20261126/phenotypes_long.tsv")
traits <- c(Hundred_SeedWgt_g = "Hundred-seed weight (g)", Hundred_PodWgt_g = "Hundred-pod weight (g)",
            PL_mm = "Pod length (mm)", PW_mm = "Pod width (mm)", SL_mm = "Seed length (mm)", SW_mm = "Seed width (mm)",
            SHpct = "Shelling (%)", PHM_cm = "Plant height (cm)", DFF = "Days to first flower", DM = "Days to maturity",
            ELS_SV = "ELS (AUDPC)", LLS_SV = "LLS (AUDPC)", RS_SV = "Rust (AUDPC)")
ph <- ph[ph$trait %in% names(traits) & ph$cluster %in% c("C1", "C2"), ]
ph$cluster <- factor(ph$cluster); ph$cycle <- factor(ph$cycle)
f <- function(v) sprintf("%.1f ± %.1f", mean(v), sd(v))
out <- do.call(rbind, lapply(names(traits), function(t) {
  d <- ph[ph$trait == t, ]
  m <- lm(y ~ cycle + cluster, data = d)            # subspecies difference adjusted for trial
  a <- anova(m)
  b <- coef(summary(m))["clusterC2", ]
  data.frame(trait = traits[[t]], code = t, source = d$source[1],
             # Distinct lines, not rows. One C1 genotype (Ug-164_Oug-ICGV SM 06518)
             # has two entries, so sum() over rows returned 92 where there are 91
             # lines, and every C1 count in Table 3 was one too high. Fixed 2026-12-16.
             n_C1 = length(unique(d$geno[d$cluster == "C1"])),
             n_C2 = length(unique(d$geno[d$cluster == "C2"])),
             n_C1_LC = length(unique(d$geno[d$cluster == "C1" & d$cycle == "LC"])),
             n_C2_LC = length(unique(d$geno[d$cluster == "C2" & d$cycle == "LC"])),
             mean_sd_C1 = f(d$y[d$cluster == "C1"]), mean_sd_C2 = f(d$y[d$cluster == "C2"]),
             range_all = sprintf("%.1f–%.1f", min(d$y), max(d$y)),
             diff_C2_minus_C1_adj = round(b[["Estimate"]], 2), se = round(b[["Std. Error"]], 2),
             F_cluster = round(a["cluster", "F value"], 2), df2 = a["Residuals", "Df"], p = a["cluster", "Pr(>F)"])
}))
out$p_holm <- p.adjust(out$p, "holm")
print(out[, c("trait","n_C1","n_C2","n_C1_LC","n_C2_LC","mean_sd_C1","mean_sd_C2","diff_C2_minus_C1_adj","se","F_cluster","p","p_holm")], digits = 3)
write.table(out, "trait_means_by_subspecies.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# Trial x season means of entry BLUEs (all entries, genotyped or not)
bl <- read.delim("../phenotype_met_2026/blues_long.tsv")
tr2 <- intersect(names(traits), unique(bl$trait))
bl <- bl[bl$trait %in% tr2, ]
env <- do.call(rbind, lapply(split(bl, list(bl$trait, bl$env), drop = TRUE), function(d)
  data.frame(trait = traits[[d$trait[1]]], env = d$env[1], n = nrow(d), mean = mean(d$BLUE), sd = sd(d$BLUE),
             min = min(d$BLUE), max = max(d$BLUE), mean_SE = mean(d$SE))))
env <- env[order(match(env$trait, traits), env$env), ]
env[, c("mean","sd","min","max","mean_SE")] <- round(env[, c("mean","sd","min","max","mean_SE")], 2)
print(env, row.names = FALSE)
write.table(env, "trait_means_by_trial_season.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
