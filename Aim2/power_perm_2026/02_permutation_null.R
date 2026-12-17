# 02_permutation_null.R
# Author: Benjamin Narh-Madey
#
# Phenotype-permutation null distribution for the two top GWAS hits:
#   - SC Hundred_SeedWgt_g: AX-147217820 on Aradu.A03 at 123,007,478 bp, -log10p=4.29
#   - LC Hundred_PodWgt_g:  AX-176823812 on Aradu.A01 at 7,062,568   bp, -log10p=4.88
#
# Method: shuffle the phenotype vector while keeping the genotype matrix
# fixed; run the same K + 5 PC rrBLUP GWAS; record the maximum -log10(p)
# across markers. Repeat N times. Empirical p-value = fraction of
# permutations whose max -log10(p) >= observed.
#
# This tests how unusual our top hit is under the null hypothesis that
# the phenotype has no association with any marker, accounting for the
# population structure and the multiple-testing correction implicit in
# taking the maximum.

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "power_perm_2026")

# Genotypes
G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
matched_geno <- G_obj$accessions
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
idx <- match(matched_geno, gf$accessions)
M <- gf$genotfinal[idx, , drop = FALSE]
rownames(M) <- matched_geno
M_centered <- M - 1
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues_S2 <- blues[grepl("^S2_", env)]
blues_S2[, cycle := substr(env, 4, 5)]
ph <- merge(blues_S2[trait %in% c("Hundred_PodWgt_g","Hundred_SeedWgt_g"),
                     .(cycle, T_code = treatment, trait, BLUE)],
            bridge[, .(cycle, T_code, geno_name)],
            by = c("cycle","T_code"))

N_PERMS <- 500
SEED    <- 20260604L

run_one_gwas <- function(d, K_full) {
  d <- d[!is.na(geno_name) & !is.na(BLUE)]
  keep <- match(d$geno_name, rownames(M_centered))
  M_sub <- M_centered[keep, , drop = FALSE]
  rownames(M_sub) <- d$geno_name
  Mt <- t(M_sub)
  geno_df <- data.frame(marker = map$marker, chr = map$chr, pos = map$pos,
                        Mt, check.names = FALSE, stringsAsFactors = FALSE)
  pheno_df <- data.frame(gid = d$geno_name, y = d$BLUE,
                         stringsAsFactors = FALSE)
  G_sub <- K_full[d$geno_name, d$geno_name]
  res <- tryCatch(GWAS(pheno = pheno_df, geno = geno_df, K = G_sub,
                       plot = FALSE, n.PC = 5),
                  error = function(e) NULL)
  if (is.null(res)) return(NULL)
  out <- as.data.table(res); setnames(out, "y", "neglog10p")
  out
}

permutation_null <- function(cyc, trait_, top_marker_id, n_perms = N_PERMS) {
  d_obs <- ph[cycle == cyc & trait == trait_, .(geno_name, BLUE)]
  cat(sprintf("[%s %s] n=%d, top marker = %s\n",
              cyc, trait_, nrow(d_obs), top_marker_id))
  # Observed run
  obs_res <- run_one_gwas(d_obs, G_obj$G)
  if (is.null(obs_res)) stop("observed run failed")
  obs_top   <- obs_res$neglog10p[obs_res$marker == top_marker_id]
  obs_max   <- max(obs_res$neglog10p, na.rm = TRUE)
  obs_top_marker <- obs_res$marker[which.max(obs_res$neglog10p)]
  cat(sprintf("  observed max -log10p = %.2f at %s; named hit -log10p = %.2f\n",
              obs_max, obs_top_marker, obs_top))

  # Permutations
  set.seed(SEED)
  perm_max <- numeric(n_perms)
  perm_top_at_named <- numeric(n_perms)
  t0 <- Sys.time()
  for (i in seq_len(n_perms)) {
    d_perm <- copy(d_obs)
    d_perm$BLUE <- sample(d_perm$BLUE)
    res <- run_one_gwas(d_perm, G_obj$G)
    if (is.null(res)) { perm_max[i] <- NA; next }
    perm_max[i] <- max(res$neglog10p, na.rm = TRUE)
    perm_top_at_named[i] <- res$neglog10p[res$marker == top_marker_id]
    if (i %% 50 == 0) {
      elap <- as.numeric(Sys.time() - t0, units = "secs")
      cat(sprintf("  perm %d/%d, elapsed %.0fs, est total %.0f min\n",
                  i, n_perms, elap, elap / i * n_perms / 60))
    }
  }

  emp_p_max <- mean(perm_max >= obs_max, na.rm = TRUE)
  emp_p_named <- mean(perm_top_at_named >= obs_top, na.rm = TRUE)
  cat(sprintf("\n[%s %s] EMPIRICAL p(max GWAS) = %.4f, p(at named hit) = %.4f\n",
              cyc, trait_, emp_p_max, emp_p_named))
  list(cyc = cyc, trait = trait_, named_marker = top_marker_id,
       observed_top = obs_top, observed_max = obs_max,
       perm_max = perm_max, perm_top_at_named = perm_top_at_named,
       emp_p_max = emp_p_max, emp_p_named = emp_p_named)
}

res_A03 <- permutation_null("SC", "Hundred_SeedWgt_g",
                            "AX-147217820", n_perms = N_PERMS)
res_A01 <- permutation_null("LC", "Hundred_PodWgt_g",
                            "AX-176823812", n_perms = N_PERMS)

summary_dt <- data.table(
  comparison = c("SC SeedWgt A03 distal",
                 "LC PodWgt  A01 ~7 Mb"),
  marker     = c(res_A03$named_marker, res_A01$named_marker),
  observed_named = c(res_A03$observed_top, res_A01$observed_top),
  observed_max   = c(res_A03$observed_max, res_A01$observed_max),
  empirical_p_max     = c(res_A03$emp_p_max, res_A01$emp_p_max),
  empirical_p_named   = c(res_A03$emp_p_named, res_A01$emp_p_named),
  n_perms             = c(N_PERMS, N_PERMS)
)
fwrite(summary_dt, file.path(OUT, "permutation_summary.tsv"), sep = "\t")
print(summary_dt)
saveRDS(list(A03 = res_A03, A01 = res_A01),
        file.path(OUT, "permutation_null_full.rds"))
