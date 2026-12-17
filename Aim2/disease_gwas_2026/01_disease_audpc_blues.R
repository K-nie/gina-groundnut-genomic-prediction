# 01_disease_audpc_blues.R
# Author: Benjamin Narh-Madey
#
# Disease-trait pipeline:
#   1. Aggregate F / S / E timepoint scores into AUDPC per plot per
#      disease per metric (trapezoidal rule, equal intervals).
#   2. Fit alpha-lattice mixed model per env x disease_aggregate to
#      extract BLUEs + Cullis H2.
#   3. Hand off to script 02 for GWAS.
#
# Diseases scored:
#   ELS = Early Leaf Spot, LLS = Late Leaf Spot, RS = Rust
# Metrics:
#   _SV  = severity score (1-9 ordinal groundnut foliar-disease scale)
#   _INC = incidence (% leaflets affected)
# Timepoints:
#   F = first flowering, S = mid, E = end (harvest)
#
# AUDPC formula for equal intervals (no exact dates available):
#   AUDPC = (F + S)/2 + (S + E)/2 = (F + 2*S + E) / 2

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(emmeans)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "disease_gwas_2026")

dat <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "long_disease.tsv"))
dat[, value := suppressWarnings(as.numeric(value))]
dat[, rep   := suppressWarnings(as.integer(rep))]
dat[, block := suppressWarnings(as.integer(block))]
dat[, env   := paste(season, cycle, sep = "_")]
dat[, treatment := as.character(treatment)]

# Quarantine same as agronomic
dat[, drop_reason := ""]
dat[treatment == "" | is.na(treatment), drop_reason := paste(drop_reason, "missing_treatment", sep = ";")]
dat[is.na(rep) | is.na(block),          drop_reason := paste(drop_reason, "missing_rep_or_block", sep = ";")]
dat[is.na(value),                        drop_reason := paste(drop_reason, "missing_value", sep = ";")]
clean <- dat[drop_reason == ""]
cat(sprintf("clean disease rows: %d / %d\n", nrow(clean), nrow(dat)))

# Pivot wide per plot x disease across timepoints
clean[, disease := substr(trait, 1, 3)]      # ELS, LLS, RSE -> need to fix RS
clean[grepl("^ELS", trait), disease := "ELS"]
clean[grepl("^LLS", trait), disease := "LLS"]
clean[grepl("^RS",  trait), disease := "RS"]
clean[, metric  := ifelse(grepl("_SV$",  trait), "SV", "INC")]
clean[, timept  := substr(trait, regmatches(trait, regexpr("[FSE]_", trait)),
                          regmatches(trait, regexpr("[FSE]_", trait)))]
# Simpler: pull the letter between disease and _
clean[, timept := substr(trait, 4, 4)]       # ELS_F_SV -> "F"; works for LLS too
clean[grepl("^RS", trait), timept := substr(trait, 3, 3)]   # RS+timepoint+metric

# Wide pivot per (plot, env, treatment, disease, metric) across F/S/E
wide <- dcast(clean,
              env + season + cycle + treatment + rep + block + plot +
                disease + metric ~ timept,
              value.var = "value", fun.aggregate = mean)
# Compute AUDPC = (F + 2*S + E) / 2
wide[, AUDPC := (F + 2 * S + E) / 2]
wide[is.nan(AUDPC) | is.infinite(AUDPC), AUDPC := NA]
# Bonus: also keep the per-timepoint values for sanity later
wide[, late_score := E]   # end-stage score often used as a single summary

cat(sprintf("\nAUDPC rows: %d\n", nrow(wide)))
cat(sprintf("Non-NA AUDPC: %d (%.1f%%)\n",
            sum(!is.na(wide$AUDPC)), 100 * mean(!is.na(wide$AUDPC))))

# Fit alpha-lattice mixed model per env x disease x metric to extract BLUEs
fit_one <- function(d) {
  d <- d[!is.na(AUDPC)]
  if (nrow(d) < 30 || uniqueN(d$treatment) < 5) return(NULL)
  d[, Trt_f := factor(treatment)]
  d[, Rep_f := factor(rep)]
  d[, Block_f := factor(paste(rep, block, sep = "_"))]
  res <- list()
  m_f <- tryCatch(
    lmer(AUDPC ~ Trt_f + (1|Rep_f) + (1|Block_f), data = d,
         control = lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4),
                               check.nobs.vs.nlev  = "ignore",
                               check.nobs.vs.nRE   = "ignore")),
    error = function(e) NULL)
  if (!is.null(m_f)) {
    em <- tryCatch(emmeans(m_f, "Trt_f"), error = function(e) NULL)
    if (!is.null(em)) {
      blu <- as.data.table(em)
      res$blues <- blu[, .(treatment = as.character(Trt_f),
                            BLUE = emmean, SE)]
    }
  }
  m_r <- tryCatch(
    lmer(AUDPC ~ (1|Trt_f) + (1|Rep_f) + (1|Block_f), data = d,
         control = lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4),
                               check.nobs.vs.nlev  = "ignore",
                               check.nobs.vs.nRE   = "ignore")),
    error = function(e) NULL)
  if (!is.null(m_r)) {
    vc <- as.data.frame(VarCorr(m_r))
    sigma_g  <- vc$vcov[vc$grp == "Trt_f"]
    sigma_e  <- sigma(m_r)^2
    if (length(sigma_g) == 0) sigma_g <- 0
    n_reps <- uniqueN(d$rep)
    pv <- attr(ranef(m_r, condVar = TRUE)$Trt_f, "postVar")
    if (!is.null(pv) && sigma_g > 0) {
      pev <- mean(apply(pv, 3, function(M) M[1,1]), na.rm = TRUE)
      H2_cullis <- max(0, 1 - pev / (2 * sigma_g))
    } else H2_cullis <- NA_real_
    H2_std <- if (sigma_g > 0) sigma_g / (sigma_g + sigma_e / n_reps) else NA_real_
    res$her <- data.table(var_g = sigma_g, var_e = sigma_e,
                          H2_cullis = H2_cullis, H2_std = H2_std,
                          n_acc = uniqueN(d$treatment), n_reps = n_reps)
  }
  res
}

blues_all <- list(); her_all <- list()
combos <- unique(wide[, .(env, disease, metric)])
for (i in seq_len(nrow(combos))) {
  e <- combos$env[i]; ds <- combos$disease[i]; mt <- combos$metric[i]
  d <- wide[env == e & disease == ds & metric == mt]
  out <- fit_one(d)
  if (!is.null(out$blues)) {
    out$blues[, `:=`(env = e, disease = ds, metric = mt)]
    blues_all[[length(blues_all) + 1L]] <- out$blues
  }
  if (!is.null(out$her)) {
    out$her[, `:=`(env = e, disease = ds, metric = mt)]
    her_all[[length(her_all) + 1L]] <- out$her
  }
}
blues_dt <- rbindlist(blues_all, fill = TRUE)
her_dt   <- rbindlist(her_all,   fill = TRUE)
setcolorder(blues_dt, c("env","disease","metric","treatment","BLUE","SE"))
setcolorder(her_dt,   c("env","disease","metric","n_acc","n_reps",
                         "var_g","var_e","H2_cullis","H2_std"))
fwrite(blues_dt, file.path(OUT, "disease_blues.tsv"), sep = "\t")
fwrite(her_dt,   file.path(OUT, "disease_heritability.tsv"), sep = "\t")

cat("\n--- disease heritability per (env, disease, metric) ---\n")
print(her_dt[order(env, disease, metric),
             .(env, disease, metric,
               H2_cullis = round(H2_cullis, 2),
               H2_std    = round(H2_std,    2),
               n_acc, n_reps)])

# Across-season repeatability for each (cycle, disease, metric)
wide_seas <- dcast(blues_dt[, .(treatment, disease, metric, BLUE,
                                  cycle = substr(env, 4, 5),
                                  season = substr(env, 1, 2))],
                    cycle + treatment + disease + metric ~ season,
                    value.var = "BLUE")
rep_dt <- wide_seas[, .(n_geno = sum(!is.na(S1) & !is.na(S2)),
                         r_Pear  = if (sum(!is.na(S1) & !is.na(S2)) > 5)
                                     cor(S1, S2, use = "pairwise") else NA_real_,
                         r_Spear = if (sum(!is.na(S1) & !is.na(S2)) > 5)
                                     cor(S1, S2, method = "spearman", use = "pairwise") else NA_real_),
                    by = .(cycle, disease, metric)]
fwrite(rep_dt, file.path(OUT, "disease_across_season_r.tsv"), sep = "\t")
print(rep_dt)
