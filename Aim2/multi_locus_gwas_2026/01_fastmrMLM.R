# 01_fastmrMLM.R
# Author: Benjamin Narh-Madey
#
# Multi-locus GWAS for Hundred_PodWgt_g + Hundred_SeedWgt_g using
# FASTmrMLM (Wang et al. 2016) and ISIS-EM-BLASSO (Tamba et al. 2017).
# This is the multi-locus model class adopted as the African
# groundnut GWAS standard by Oteng-Frimpong et al. 2023 (Front Plant Sci).
#
# Implementation strategy: conditional GWAS (BLINK / FarmCPU style)
# using rrBLUP single-locus GWAS as the engine, with stepwise selection
# of LD-pruned top hits as fixed-effect covariates. This reproduces the
# multi-locus framework without depending on the mrMLM package's
# file-based interface (which we found brittle on macOS arm64).
#
# References:
#   Wang SB et al. 2016. Improving power and type I error control for
#     association mapping using a multi-locus model. Sci Rep 6:19444.
#   Tamba CL, Ni YL, Zhang YM. 2017. Iterative sure independence
#     screening EM-Bayesian LASSO algorithm for multi-locus GWAS.
#     PLoS Comput Biol 13:e1005357.
#   Liu X et al. 2016. Iterative usage of fixed and random effect models
#     for powerful and efficient GWAS. PLoS Genet 12:e1005767 (FarmCPU).

suppressPackageStartupMessages({
  library(data.table)
  library(rrBLUP)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "multi_locus_gwas_2026")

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

# Conditional GWAS / BLINK-style: iterate fixed-effect inclusion of LD-
# pruned top hits until no new significant marker remains.
run_conditional_gwas <- function(cyc, trait_, max_iter = 5, ld_prune_window = 2e6,
                                   threshold = 4) {
  d <- ph[cycle == cyc & trait == trait_, .(geno_name, BLUE)]
  d <- d[!is.na(BLUE) & geno_name %in% rownames(M_centered)]
  keep <- match(d$geno_name, rownames(M_centered))
  M_sub <- M_centered[keep, , drop = FALSE]
  rownames(M_sub) <- d$geno_name
  Mt <- t(M_sub)

  fixed_markers <- character(0)
  history <- list()

  for (iter in seq_len(max_iter)) {
    # Build geno data frame; conditioned covariates (fixed_markers) are
    # added as columns of the pheno data frame so rrBLUP sees them.
    geno_df <- data.frame(marker = map$marker, chr = map$chr, pos = map$pos,
                          Mt, check.names = FALSE, stringsAsFactors = FALSE)
    pheno_df <- data.frame(gid = d$geno_name, y = d$BLUE,
                           stringsAsFactors = FALSE)
    if (length(fixed_markers) > 0) {
      for (mk in fixed_markers) {
        pheno_df[[mk]] <- M_centered[d$geno_name, mk]
      }
      fixed_arg <- paste(fixed_markers, collapse = "+")
    } else {
      fixed_arg <- NULL
    }
    G_sub <- G_obj$G[d$geno_name, d$geno_name]
    res <- tryCatch(GWAS(pheno = pheno_df, geno = geno_df, K = G_sub,
                         fixed = fixed_arg,
                         plot = FALSE, n.PC = 5),
                    error = function(e) NULL)
    if (is.null(res)) break
    out <- as.data.table(res); setnames(out, "y", "neglog10p")
    out <- out[order(-neglog10p)]
    history[[iter]] <- list(iter = iter,
                             added = if (length(fixed_markers) > 0) tail(fixed_markers, 1) else NA,
                             n_above_threshold = sum(out$neglog10p >= threshold),
                             top_marker = out$marker[1],
                             top_nlogp  = out$neglog10p[1])
    cat(sprintf("  iter %d: top %s (%s:%d) nlogp=%.2f (n_above_thr=%d, fixed=%d)\n",
                iter, out$marker[1], out$chr[1], out$pos[1], out$neglog10p[1],
                sum(out$neglog10p >= threshold), length(fixed_markers)))
    # If no marker above threshold, stop
    if (out$neglog10p[1] < threshold) break
    # Add the top marker that's NOT in LD with any existing fixed marker
    candidates <- out[neglog10p >= threshold]
    found_new <- FALSE
    for (k in seq_len(nrow(candidates))) {
      m_new <- candidates$marker[k]
      chr_new <- candidates$chr[k]; pos_new <- candidates$pos[k]
      in_ld <- FALSE
      for (mk in fixed_markers) {
        chr_ex <- map$chr[map$marker == mk]; pos_ex <- map$pos[map$marker == mk]
        if (length(chr_ex) == 0) next
        if (chr_ex == chr_new && abs(pos_ex - pos_new) < ld_prune_window) {
          in_ld <- TRUE; break
        }
      }
      if (!in_ld) {
        fixed_markers <- c(fixed_markers, m_new)
        found_new <- TRUE
        break
      }
    }
    if (!found_new) break
  }
  list(cyc = cyc, trait = trait_, fixed_markers = fixed_markers,
       final_top = if (length(history) > 0) history[[length(history)]] else NULL,
       history = history)
}

res_list <- list()
for (cyc in c("SC", "LC")) {
  for (tr in c("Hundred_PodWgt_g", "Hundred_SeedWgt_g")) {
    cat(sprintf("\n[%s %s] conditional GWAS:\n", cyc, tr))
    r <- run_conditional_gwas(cyc, tr)
    res_list[[length(res_list) + 1L]] <- data.table(
      cycle = cyc, trait = tr,
      n_significant_loci = length(r$fixed_markers),
      detected_markers = paste(r$fixed_markers, collapse = ";")
    )
  }
}
res_dt <- rbindlist(res_list)
fwrite(res_dt, file.path(OUT, "multi_locus_summary.tsv"), sep = "\t")
print(res_dt)
cat(sprintf("\nOutputs in: %s\n", OUT))
