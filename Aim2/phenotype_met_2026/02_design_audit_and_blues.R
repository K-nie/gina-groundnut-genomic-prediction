# 02_design_audit_and_blues.R
# Author: Benjamin Narh-Madey
#
# Trial-design audit, plot-level QC, per-trait BLUEs and Cullis H2 for the
# APGCORSET MET (S1 + S2, each split into Shortcycle (SC) and Longcycle (LC)).
#
# Design observed (from T-code analysis):
#   - SC: 192 treatments, balanced 3 reps with alpha-lattice blocks
#   - LC: 108 treatments, balanced 3 reps with alpha-lattice blocks
#   - Treatment (T-code) is the canonical within-trial genotype ID; Accession
#     strings carry the human-readable name but are sometimes empty / mangled.
#     The model uses Treatment as the genotype factor.
#
# Mixed model (alpha-lattice with incomplete blocks within reps):
#   value ~ Treatment + (1|Rep) + (1|Rep:Block)             [BLUEs fit]
#   value ~ (1|Treatment) + (1|Rep) + (1|Rep:Block)         [H2 fit]
#
# Outputs (under phenotype_met_2026/):
#   design_audit.tsv              per env: n_treatments, n_reps, n_blocks
#   qc_quarantined_plots.tsv      rows dropped from the BLUE fit
#   blues_long.tsv                long: env, trait, treatment, accession, BLUE, SE
#   heritability_cullis.tsv       env x trait: H2, var(g), var(e)
#
# References:
#   Cullis BR, Smith AB, Coombes NE. 2006. JABES 11:381-393.
#   Piepho HP, Mohring J. 2007. Genetics 177:1881-1888.
#   Patterson HD, Williams ER. 1976. Biometrika 63:83-92.

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(emmeans)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "phenotype_met_2026")
stopifnot(dir.exists(OUT))

dat <- fread(file.path(OUT, "long_agronomic.tsv"))
cat(sprintf("rows in: %d\n", nrow(dat)))

dat[, value := suppressWarnings(as.numeric(value))]
dat[, rep   := suppressWarnings(as.integer(rep))]
dat[, block := suppressWarnings(as.integer(block))]
dat[, env   := paste(season, cycle, sep = "_")]
dat[, env   := factor(env, levels = c("S1_SC","S1_LC","S2_SC","S2_LC"))]
dat[, treatment := as.character(treatment)]

# Treatment-to-accession lookup: prefer the most-frequent non-empty spelling
acc_lookup <- dat[!(accession == "" | accession_garbage == 1),
                  .N, by = .(env, treatment, accession)][order(env, treatment, -N)]
acc_lookup <- acc_lookup[, head(.SD, 1), by = .(env, treatment),
                         .SDcols = "accession"]
setnames(acc_lookup, "accession", "accession_canonical")

# Quarantine rules (T-code is the genotype, so name-garbage no longer drops a row)
dat[, drop_reason := ""]
dat[treatment == "" | is.na(treatment), drop_reason := paste(drop_reason, "missing_treatment", sep = ";")]
dat[is.na(rep) | is.na(block),          drop_reason := paste(drop_reason, "missing_rep_or_block", sep = ";")]
dat[is.na(value),                        drop_reason := paste(drop_reason, "missing_value", sep = ";")]

# Per-plot all-zero rule: if every trait scored for a given plot is exactly 0,
# treat as unscored (a peanut-data convention from the worksheet — confirmed by
# the LC T12 row in both seasons).
plot_mean <- dat[, .(plot_mean = mean(value, na.rm = TRUE)), by = .(env, plot)]
zero_plots <- plot_mean[is.finite(plot_mean) & plot_mean == 0, .(env, plot)]
dat <- merge(dat, zero_plots[, .(env, plot, zero_plot = TRUE)],
             by = c("env","plot"), all.x = TRUE)
dat[is.na(zero_plot), zero_plot := FALSE]
dat[zero_plot == TRUE, drop_reason := paste(drop_reason, "plot_all_zero", sep = ";")]

quarantined <- dat[drop_reason != ""]
clean       <- dat[drop_reason == ""]
cat(sprintf("quarantined: %d rows; clean: %d rows\n",
            nrow(quarantined), nrow(clean)))
fwrite(quarantined[, .(season, cycle, env, treatment, accession, rep, block,
                       plot, trait, value, drop_reason)],
       file.path(OUT, "qc_quarantined_plots.tsv"), sep = "\t")

# --- Design audit (per env) --------------------------------------------------
design_env <- clean[, .(
  n_plots       = uniqueN(plot),
  n_treatments  = uniqueN(treatment),
  n_reps        = uniqueN(rep),
  n_blocks_max  = uniqueN(paste(rep, block, sep = "_")),
  mean_acc_per_block = round(uniqueN(plot) / uniqueN(paste(rep, block, sep = "_")), 1)
), by = env]
fwrite(design_env, file.path(OUT, "design_audit.tsv"), sep = "\t")
print(design_env)

# --- Connectedness: treatments x reps ----------------------------------------
con_tab <- clean[, .(n_reps_with_data = uniqueN(rep)), by = .(env, treatment)]
con_summary <- con_tab[, .(treatments_in_all_reps = sum(n_reps_with_data == 3)),
                       by = env]
fwrite(con_summary, file.path(OUT, "design_connectedness.tsv"), sep = "\t")
print(con_summary)

# --- BLUEs per (env, trait) --------------------------------------------------
fit_one <- function(d, env_label, trait_label) {
  d <- d[!is.na(value)]
  if (nrow(d) < 30 || uniqueN(d$treatment) < 5) {
    return(list(reason = "too_few_rows"))
  }
  d[, Trt_f   := factor(treatment)]
  d[, Rep_f   := factor(rep)]
  d[, Block_f := factor(paste(rep, block, sep = "_"))]
  res <- list()

  # Fixed-treatment fit for BLUEs
  m_f <- tryCatch(
    lmer(value ~ Trt_f + (1|Rep_f) + (1|Block_f), data = d,
         control = lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4),
                               check.nobs.vs.nlev  = "ignore",
                               check.nobs.vs.nRE   = "ignore")),
    error = function(e) NULL)
  if (!is.null(m_f)) {
    em <- tryCatch(emmeans(m_f, "Trt_f"), error = function(e) NULL)
    if (!is.null(em)) {
      blu <- as.data.table(em)
      blu[, treatment := as.character(Trt_f)]
      res$blues <- blu[, .(treatment, BLUE = emmean, SE)]
    }
  }

  # Random-treatment fit for H2
  m_r <- tryCatch(
    lmer(value ~ (1|Trt_f) + (1|Rep_f) + (1|Block_f), data = d,
         control = lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4),
                               check.nobs.vs.nlev  = "ignore",
                               check.nobs.vs.nRE   = "ignore")),
    error = function(e) NULL)
  if (!is.null(m_r)) {
    vc       <- as.data.frame(VarCorr(m_r))
    sigma_g  <- vc$vcov[vc$grp == "Trt_f"]
    sigma_b  <- vc$vcov[vc$grp == "Block_f"]
    sigma_r  <- vc$vcov[vc$grp == "Rep_f"]
    sigma_e  <- sigma(m_r)^2
    if (length(sigma_g) == 0) sigma_g <- 0
    if (length(sigma_b) == 0) sigma_b <- 0
    if (length(sigma_r) == 0) sigma_r <- 0
    n_reps   <- uniqueN(d$rep)
    # Cullis H2 = 1 - mean(PEV) / (2 * var_g)
    pv <- attr(ranef(m_r, condVar = TRUE)$Trt_f, "postVar")
    if (!is.null(pv) && sigma_g > 0) {
      pev <- mean(apply(pv, 3, function(M) M[1,1]), na.rm = TRUE)
      H2_cullis <- max(0, 1 - pev / (2 * sigma_g))
    } else {
      H2_cullis <- NA_real_
    }
    H2_std <- if (sigma_g > 0) sigma_g / (sigma_g + sigma_e / n_reps) else NA_real_
    res$her <- data.table(var_g = sigma_g, var_block = sigma_b,
                          var_rep = sigma_r, var_e = sigma_e,
                          H2_cullis = H2_cullis, H2_std = H2_std,
                          n_acc = uniqueN(d$treatment), n_reps = n_reps)
  }
  res
}

blues_all <- list()
her_all   <- list()
combos <- unique(clean[, .(env, trait)])
for (i in seq_len(nrow(combos))) {
  e <- as.character(combos$env[i]); tr <- combos$trait[i]
  d <- clean[env == e & trait == tr]
  out <- fit_one(d, e, tr)
  if (!is.null(out$blues)) {
    out$blues[, `:=`(env = e, trait = tr)]
    blues_all[[length(blues_all) + 1L]] <- out$blues
  }
  if (!is.null(out$her)) {
    out$her[, `:=`(env = e, trait = tr)]
    her_all[[length(her_all) + 1L]] <- out$her
  }
}
blues <- rbindlist(blues_all, fill = TRUE)
her   <- rbindlist(her_all,   fill = TRUE)

# Attach canonical accession name to BLUEs
blues <- merge(blues, acc_lookup[, .(env, treatment, accession_canonical)],
               by = c("env", "treatment"), all.x = TRUE)
setcolorder(blues, c("env","trait","treatment","accession_canonical","BLUE","SE"))
setcolorder(her,   c("env","trait","n_acc","n_reps","var_g","var_block","var_rep",
                     "var_e","H2_cullis","H2_std"))

fwrite(blues, file.path(OUT, "blues_long.tsv"), sep = "\t")
fwrite(her,   file.path(OUT, "heritability_cullis.tsv"), sep = "\t")

cat(sprintf("\nBLUE rows: %d  (treatment x trait x env)\n", nrow(blues)))
cat(sprintf("trait-env combos with H2 computed: %d\n", nrow(her)))
cat("\n--- heritability summary ---\n")
print(her[order(env, -H2_cullis), .(env, trait, n_acc, n_reps,
                                    var_g = round(var_g, 3),
                                    var_e = round(var_e, 3),
                                    H2_cullis = round(H2_cullis, 3),
                                    H2_std    = round(H2_std,    3))])
