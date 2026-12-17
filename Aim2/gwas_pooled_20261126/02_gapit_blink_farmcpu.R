# 02_gapit_blink_farmcpu.R
# Author: Benjamin Narh-Madey
#
# Multi-locus check of the pooled scan (01_pooled_gwas.R): GAPIT 4.1 BLINK and
# FarmCPU on the same 283-line inputs, y_c phenotype, cycle covariate and the
# BIC-chosen number of PCs from emmax_pooled_summary.tsv.
suppressPackageStartupMessages({ library(data.table) })
P   <- "."
OUT <- file.path(P, "Aim2", "gwas_pooled_20261126"); IN <- file.path(P, "Aim2", "analysis_inputs_20261126")
ph <- fread(file.path(IN, "phenotypes_long.tsv")); gx <- readRDS(file.path(IN, "geno_phenotyped_lines.rds")); M <- gx$M; map <- gx$map
TRAITS <- c("Hundred_SeedWgt_g", "Hundred_PodWgt_g", "ELS_SV", "LLS_SV", "RS_SV")
summ <- fread(file.path(OUT, "emmax_pooled_summary.tsv"))
## GAPIT BLINK / FarmCPU ---------------------------------------------------------
gapit_ok <- requireNamespace("GAPIT", quietly = TRUE)
if (gapit_ok) {
  suppressPackageStartupMessages(library(GAPIT))
  chr_num <- function(ch) { s <- sub("^Ara(du|ip)\\.", "", ch); as.integer(sub("^[AB]", "", s)) + ifelse(substr(s, 1, 1) == "B", 10L, 0L) }
  gres <- list(); owd <- getwd()
  for (tr in TRAITS) {
    d <- ph[trait == tr & is.finite(y_c)][order(geno, cycle == "LC")][!duplicated(geno)]
    lines <- d$geno; Ms <- M[lines, ]; keepm <- apply(Ms, 2, function(z) { p <- mean(z) / 2; min(p, 1 - p) >= 0.05 }); Ms <- Ms[, keepm]
    mp <- map[match(colnames(Ms), marker)]
    GD <- data.frame(taxa = lines, Ms, check.names = FALSE)
    GM <- data.frame(SNP = colnames(Ms), Chromosome = chr_num(mp$chr), Position = mp$pos)
    Y  <- data.frame(taxa = lines, y = d$y_c)
    CV <- data.frame(taxa = lines, cycle = as.numeric(d$cycle == "LC"))
    k  <- summ[trait == tr]$PCs_BIC
    for (mdl in c("BLINK", "FarmCPU")) {
      wd <- file.path(OUT, "gapit", paste(tr, mdl, sep = "_")); dir.create(wd, recursive = TRUE, showWarnings = FALSE); setwd(wd)
      g <- tryCatch(GAPIT(Y = Y, GD = GD, GM = GM, CV = CV, PCA.total = k, model = mdl, file.output = FALSE),
                    error = function(e) { cat("GAPIT error", tr, mdl, conditionMessage(e), "\n"); NULL })
      setwd(owd)
      if (!is.null(g) && !is.null(g$GWAS)) {
        gw <- as.data.table(g$GWAS); pcol <- grep("^P\\.value$", names(gw), value = TRUE)[1]
        gres[[paste(tr, mdl)]] <- gw[, .(trait = tr, model = mdl, marker = SNP, chr_num = Chromosome, pos = Position, p = get(pcol))]
      }
    }
  }
  if (length(gres)) {
    gres <- rbindlist(gres, fill = TRUE); gres[, nlogp := -log10(p)]
    fwrite(gres, file.path(OUT, "gapit_blink_farmcpu_all.tsv"), sep = "\t")
    top <- gres[, .SD[order(-nlogp)][1:3], by = .(trait, model)]
    fwrite(top, file.path(OUT, "gapit_top3.tsv"), sep = "\t"); print(top)
  }
}
print(summ)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
