# 03_roh_per_cluster.R
# Author: Benjamin Narh-Madey
#
# Runs of homozygosity (ROH) per K = 3 sNMF cluster. Direct visualisation
# of inbreeding history; the long-ROH segments are the genomic signature
# of recent close mating in the C3 (Senegal-isolated) lineage and
# complement the LD-based Ne and f3 results.
#
# Method (Ceballos et al. 2018; Howrigan et al. 2011):
#   - Sliding-window homozygosity scan per accession.
#   - A window is "homozygous" if it contains >= n_hom homozygous calls
#     and <= n_het heterozygous calls.
#   - Runs are consecutive homozygous windows; lengths converted to Mb
#     using the genome-wide map.
#   - F_ROH = sum(L_ROH) / L_autosome.
#
# Reference:
#   Ceballos FC, Joshi PK, Clark DW, Ramsay M, Wilson JF. 2018.
#     Runs of homozygosity: windows into population history and trait
#     architecture. Nat Rev Genet 19:220-234.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "c3_demography_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal
indivnames <- gf$accessions
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
keep <- !is.na(clust)
M <- M[keep, , drop = FALSE]
clust <- clust[keep]
acc_keep <- indivnames[keep]
cat(sprintf("ROH input: %d accessions, %d markers\n",
            nrow(M), ncol(M)))

map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]
anchored_chrs <- c(paste0("Aradu.A0", c(1:9,"10")),
                    paste0("Araip.B0", c(1:9,"10")))
ok_mk <- which(map$chr %in% anchored_chrs)
M <- M[, ok_mk]
map <- map[ok_mk]
map[, chr := factor(chr, levels = anchored_chrs)]

# Window-based ROH scan: 25-marker sliding window, step = 5 markers,
# allow at most 1 het and at most 2 missing per window. Runs merged if
# >= 5 consecutive homozygous windows ( = at least ~ 1 Mb on the array
# given mean marker spacing).
WIN_MK   <- 25L
STEP_MK  <- 5L
HET_MAX  <- 1L
MISS_MAX <- 2L
MIN_RUN  <- 5L     # consecutive windows
MIN_KB   <- 1000   # 1 Mb minimum total length

scan_roh_one <- function(geno_row, chrom, pos) {
  is_het  <- (geno_row == 1)
  is_miss <- is.na(geno_row)
  runs <- list()
  for (ch in unique(chrom)) {
    idx <- which(chrom == ch)
    n   <- length(idx)
    if (n < WIN_MK) next
    win_starts <- seq(1, n - WIN_MK + 1, by = STEP_MK)
    win_homoz  <- vapply(win_starts, function(s) {
      cells <- idx[s:(s + WIN_MK - 1)]
      h <- sum(is_het[cells], na.rm = TRUE)
      m <- sum(is_miss[cells])
      h <= HET_MAX && m <= MISS_MAX
    }, logical(1))
    rle_h <- rle(win_homoz)
    end_idx <- cumsum(rle_h$lengths)
    start_idx <- end_idx - rle_h$lengths + 1
    for (k in seq_along(rle_h$values)) {
      if (rle_h$values[k] && rle_h$lengths[k] >= MIN_RUN) {
        first_mk <- idx[win_starts[start_idx[k]]]
        last_mk  <- idx[min(win_starts[end_idx[k]] + WIN_MK - 1, n)]
        L_bp <- pos[last_mk] - pos[first_mk]
        if (L_bp / 1e3 < MIN_KB) next
        runs[[length(runs) + 1L]] <- data.table(
          chr = ch,
          start_pos = pos[first_mk],
          end_pos   = pos[last_mk],
          L_kb      = L_bp / 1e3,
          n_markers = last_mk - first_mk + 1L
        )
      }
    }
  }
  rbindlist(runs, fill = TRUE)
}

cat("scanning ROH ...\n")
all_runs <- list()
t0 <- Sys.time()
for (i in seq_len(nrow(M))) {
  r <- scan_roh_one(M[i, ], as.character(map$chr), map$pos)
  if (nrow(r) > 0) {
    r[, accession := acc_keep[i]]
    r[, cluster_lbl := paste0("C", clust[i])]
    all_runs[[length(all_runs) + 1L]] <- r
  }
  if (i %% 100 == 0) cat(sprintf("  %d / %d  (%.0fs)\n",
                                   i, nrow(M),
                                   as.numeric(Sys.time() - t0, units = "secs")))
}
roh_dt <- rbindlist(all_runs)
fwrite(roh_dt, file.path(OUT, "roh_segments_per_accession.tsv"), sep = "\t")

# F_ROH = sum(L_ROH) / L_autosome
chr_lens <- map[, .(len_bp = max(pos, na.rm = TRUE)), by = chr]
L_aut <- sum(chr_lens$len_bp)
froh <- roh_dt[, .(F_ROH = sum(L_kb * 1e3, na.rm = TRUE) / L_aut,
                    n_segments = .N,
                    mean_L_Mb = mean(L_kb, na.rm = TRUE) / 1e3),
                by = .(accession, cluster_lbl)]
# Accessions with no ROH at the MIN_KB threshold need to be included with 0
zeros <- data.table(accession = acc_keep[!acc_keep %in% froh$accession],
                    cluster_lbl = paste0("C", clust[!acc_keep %in% froh$accession]),
                    F_ROH = 0, n_segments = 0, mean_L_Mb = NA_real_)
froh <- rbind(froh, zeros, fill = TRUE)
froh[, cluster_lbl := factor(cluster_lbl, levels = c("C1","C2","C3"))]
fwrite(froh, file.path(OUT, "F_ROH_per_accession.tsv"), sep = "\t")

per_cluster <- froh[, .(median_F_ROH = median(F_ROH),
                        mean_F_ROH   = mean(F_ROH),
                        mean_n_segments = mean(n_segments),
                        mean_total_Mb = mean(mean_L_Mb * n_segments, na.rm = TRUE)),
                    by = cluster_lbl]
fwrite(per_cluster, file.path(OUT, "F_ROH_per_cluster.tsv"), sep = "\t")
print(per_cluster)

# ----- Figure 1: F_ROH distribution per cluster (violin + box)
p1 <- ggplot(froh, aes(cluster_lbl, F_ROH, fill = cluster_lbl)) +
  geom_violin(alpha = 0.4, scale = "width", linewidth = 0.4) +
  geom_boxplot(width = 0.2, outlier.size = 0.6) +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = NULL, y = expression(F[ROH])) +
  theme_q1()

# ----- Figure 2: ROH segment length distribution per cluster (density)
roh_dt[, cluster_lbl := factor(cluster_lbl, levels = c("C1","C2","C3"))]
p2 <- ggplot(roh_dt, aes(L_kb / 1e3, colour = cluster_lbl,
                          fill = cluster_lbl)) +
  geom_density(alpha = 0.18, linewidth = 0.9) +
  scale_x_continuous(trans = "log10",
                     labels = scales::number_format(accuracy = 0.1)) +
  scale_colour_manual(values = pal_cluster, name = "Cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = "ROH segment length (Mb, log scale)",
       y = "Density") +
  theme_q1()

p_combo <- p1 / p2 + plot_layout(heights = c(1, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 16))
save_fig_pair(p_combo, FIG, "fig_roh_F_and_length", w = 11, h = 10)

cat(sprintf("Wrote ROH figures in %s\n", FIG))
