# 04_outflank_selection_scan.R
# Author: Benjamin Narh-Madey
#
# OutFLANK (Whitlock & Lotterhos 2015) F_ST-outlier scan that fits
# the demographic null F_ST distribution from the neutral majority of
# loci, then ranks each marker against that null. Companion to the
# allele-frequency F_ST + pi scans in scripts 01 - 03; closes the
# reviewer concern that allele-frequency-only selection tests can be
# false-positive-prone in structured panels.
#
# Reference:
#   Whitlock MC, Lotterhos KE. 2015. Reliable detection of loci
#     responsible for local adaptation. Am Nat 186 (Suppl 1): S24-S36.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(OutFLANK)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "selection_scans_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal
indivnames <- gf$accessions

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
keep_rows <- !is.na(clust)
M <- M[keep_rows, , drop = FALSE]
clust <- clust[keep_rows]
cat(sprintf("OutFLANK input: %d acc x %d markers; cluster sizes:\n",
            nrow(M), ncol(M)))
print(table(clust))

# OutFLANK input format: matrix coded 0/1/2/9, rows = individuals
M_int <- M
M_int[is.na(M_int)] <- 9
M_int <- matrix(as.integer(M_int), nrow = nrow(M_int), ncol = ncol(M_int),
                dimnames = list(rownames(M_int), colnames(M_int)))

fst_in <- MakeDiploidFSTMat(SNPmat = M_int,
                            locusNames = colnames(M),
                            popNames = paste0("C", clust))
fst_in <- as.data.table(fst_in)
fst_in[, MAF := pmin(meanAlleleFreq, 1 - meanAlleleFreq)]
cat(sprintf("MakeDiploidFSTMat: %d loci\n", nrow(fst_in)))

# Standard OutFLANK call. Trim outliers iteratively to fit the neutral
# F_ST null. Hmin = 0.1 filters very low-information markers; the
# upper / lower right-tail trim defaults are the package defaults.
of <- OutFLANK(FstDataFrame = fst_in,
               NumberOfSamples = 3,        # 3 populations (C1 / C2 / C3)
               qthreshold = 0.05,
               Hmin = 0.1)

res <- as.data.table(of$results)
res[, qvalues := pmin(qvalues, 1)]
fwrite(res, file.path(OUT, "outflank_results.tsv"), sep = "\t")

cat(sprintf("OutFLANK null: meanFst = %.4f, dfInferred = %.2f\n",
            of$FSTNoCorrbar, of$dfInferred))
cat(sprintf("OutFLANK outliers (q < 0.05, FST > meanFST): %d / %d\n",
            sum(res$OutlierFlag == TRUE, na.rm = TRUE), nrow(res)))

# Bring in chromosome / position for the Manhattan
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
res <- merge(res, map, by.x = "LocusName", by.y = "marker", all.x = TRUE)
chr_levels <- c(paste0("Aradu.A0", c(1:9,"10")),
                 paste0("Araip.B0", c(1:9,"10")))
res[, chr := factor(chr, levels = chr_levels)]
res <- res[!is.na(chr) & !is.na(pos)]
chr_max <- res[, .(max_pos = max(pos, na.rm = TRUE)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
res <- merge(res, chr_max[, .(chr, offset)], by = "chr")
res[, cumpos := pos + offset]
chr_centers <- res[, .(center = mean(cumpos, na.rm = TRUE)), by = chr][order(chr)]
res[, alt_band := as.integer(chr) %% 2]

# Top outliers (q < 0.05) if any, else top-FST candidates as labelled set.
n_outliers <- sum(res$OutlierFlag == TRUE, na.rm = TRUE)
outliers <- res[OutlierFlag == TRUE]
top_lab <- if (n_outliers > 0) {
  outliers[order(-FST)][1:min(8, .N)]
} else {
  res[order(-FST)][1:8]
}
top_lab[, chr_short := sub("Aradu\\.|Araip\\.", "", as.character(chr))]
top_lab[, lab := sprintf("%s\n%s:%.1f Mb  FST=%.2f  q=%.2f",
                          LocusName, chr_short, pos / 1e6, FST, qvalues)]
label_caption <- if (n_outliers > 0) {
  sprintf("Red = q < 0.05 vs OutFLANK null F_ST distribution (meanFST = %.3f, df = %.1f). Top 8 outliers labelled.",
          of$FSTNoCorrbar, of$dfInferred)
} else {
  sprintf("OutFLANK fitted null meanFST = %.3f, df = %.1f. No markers reach q < 0.05 against this null - the panel's subspecies split saturates the genome-wide F_ST baseline. Top 8 markers by raw F_ST labelled as candidates.",
          of$FSTNoCorrbar, of$dfInferred)
}

# Manhattan
p_manh <- ggplot(res, aes(cumpos, FST, colour = factor(alt_band))) +
  geom_point(size = 0.5, alpha = 0.65) +
  geom_point(data = top_lab,
             aes(cumpos, FST), inherit.aes = FALSE,
             colour = "#d62728", size = 3.0, shape = 18) +
  geom_text_repel(data = top_lab,
                  aes(cumpos, FST, label = lab),
                  inherit.aes = FALSE, size = 2.8,
                  colour = "grey15", segment.size = 0.3,
                  max.overlaps = 30, force = 8, box.padding = 0.55,
                  seed = 20260608) +
  geom_hline(yintercept = of$FSTNoCorrbar, colour = "grey45",
             linetype = "dashed", linewidth = 0.4) +
  scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#7f7f7f"),
                      guide = "none") +
  scale_x_continuous(breaks = chr_centers$center,
                     labels = sub("Aradu\\.|Araip\\.", "",
                                  chr_centers$chr),
                     expand = c(0.005, 0.005)) +
  labs(x = NULL, y = expression(F[ST])) +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_fig_pair(p_manh, FIG, "fig_outflank_manhattan", w = 14, h = 6.5)

# QQ-style plot of OutFLANK F_ST against the inferred null chi-sq
res[, F_expected := qchisq(ppoints(.N)[rank(FST)], df = of$dfInferred) *
                    of$FSTNoCorrbar / of$dfInferred]
top_lab_qq <- res[LocusName %in% top_lab$LocusName]
p_qq <- ggplot(res, aes(F_expected, FST)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey45",
              linetype = "dashed", linewidth = 0.4) +
  geom_point(size = 0.6, alpha = 0.6, colour = "#1f77b4") +
  geom_point(data = top_lab_qq, aes(F_expected, FST),
             colour = "#d62728", size = 2.0, shape = 18) +
  labs(x = "Expected F_ST under the OutFLANK null",
       y = "Observed F_ST",
       title = "OutFLANK F_ST QQ - observed vs demographic null",
       subtitle = "Diagonal = perfect fit to the null. Red = q < 0.05 outliers. Upper-tail departure = signal of selection above the demographic baseline.") +
  theme_q1()
save_fig_pair(p_qq, FIG, "fig_outflank_qq", w = 8, h = 6)

cat(sprintf("Wrote 2 paired OutFLANK figures in %s\n", FIG))
