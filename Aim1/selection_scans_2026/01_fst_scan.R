# 01_fst_scan.R
# Author: Benjamin Narh-Madey
#
# Per-marker Fst between the K = 3 sNMF clusters on the full
# 1,049-accession panel. Identifies markers in the upper tail of the
# Fst distribution as candidate selection signatures (or
# population-structure-discriminating markers).
#
# Fst definition:
#   Nei 1973 Gst = (HT - HS) / HT
#   where HT = 2 p_total (1 - p_total) is total expected heterozygosity
#   and HS = mean_k of 2 p_k (1 - p_k) is mean within-cluster expected
#   heterozygosity. Weights each cluster equally.
#
# Three pairwise comparisons (C1 vs C2, C1 vs C3, C2 vs C3) and the
# global 3-population Fst are reported.
#
# References:
#   Nei M. 1973. Analysis of gene diversity in subdivided populations.
#     PNAS 70:3321-3323.
#   Weir BS, Cockerham CC. 1984. Estimating F-statistics for the
#     analysis of population structure. Evolution 38:1358-1370.
#   Holsinger KE, Weir BS. 2009. Genetics in geographically structured
#     populations: defining, estimating and interpreting F_ST.
#     Nat Rev Genet 10:639-650.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "selection_scans_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
TAB  <- file.path(OUT, "tables");  dir.create(TAB, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal           # 1049 x 8429, dosage 0/1/2/NA
indivnames <- gf$accessions

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
stopifnot(!any(is.na(clust)))
cat("accessions per cluster:\n")
print(table(clust))

map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

# Compute allele frequency per cluster per marker
af <- list()
for (k in sort(unique(clust))) {
  rows_k <- which(clust == k)
  af[[paste0("p_", k)]] <- colMeans(M[rows_k, ], na.rm = TRUE) / 2
}
af_dt <- as.data.table(af)
af_dt[, marker := colnames(M)]
af_dt[, chr := map$chr]
af_dt[, pos := map$pos]
setcolorder(af_dt, c("marker","chr","pos"))

# Nei Gst (3-population): equal weights
He <- function(p) 2 * p * (1 - p)
af_dt[, p_avg := (p_1 + p_2 + p_3) / 3]
af_dt[, HS    := (He(p_1) + He(p_2) + He(p_3)) / 3]
af_dt[, HT    := He(p_avg)]
af_dt[, Fst_3pop := ifelse(HT > 0, (HT - HS) / HT, NA_real_)]

# Pairwise Fst (Hudson 1992 style for 2 populations)
pair_fst <- function(p1, p2) {
  pa <- (p1 + p2) / 2
  HT <- 2 * pa * (1 - pa)
  HS <- (2 * p1 * (1 - p1) + 2 * p2 * (1 - p2)) / 2
  ifelse(HT > 0, (HT - HS) / HT, NA_real_)
}
af_dt[, Fst_C1C2 := pair_fst(p_1, p_2)]
af_dt[, Fst_C1C3 := pair_fst(p_1, p_3)]
af_dt[, Fst_C2C3 := pair_fst(p_2, p_3)]

fwrite(af_dt, file.path(OUT, "fst_per_marker.tsv"), sep = "\t")

# Headline distribution stats
cat("\n--- Fst distribution ---\n")
for (col in c("Fst_3pop","Fst_C1C2","Fst_C1C3","Fst_C2C3")) {
  v <- af_dt[[col]]
  cat(sprintf("  %-9s: median = %.3f, 95%%ile = %.3f, 99%%ile = %.3f\n",
              col, median(v, na.rm = TRUE),
              quantile(v, 0.95, na.rm = TRUE),
              quantile(v, 0.99, na.rm = TRUE)))
}

# Top 1% selection candidates per comparison
top_per_comparison <- function(col) {
  thr <- quantile(af_dt[[col]], 0.99, na.rm = TRUE)
  out <- af_dt[get(col) >= thr,
               .(marker, chr, pos, p_1, p_2, p_3,
                 Fst = get(col), comparison = col)]
  setorderv(out, "Fst", -1L)
  out
}
top_3pop <- top_per_comparison("Fst_3pop")
top_C1C2 <- top_per_comparison("Fst_C1C2")
top_C1C3 <- top_per_comparison("Fst_C1C3")
top_C2C3 <- top_per_comparison("Fst_C2C3")
all_top <- rbindlist(list(top_3pop, top_C1C2, top_C1C3, top_C2C3))
fwrite(all_top, file.path(TAB, "fst_top1pct_candidates.tsv"), sep = "\t")
cat(sprintf("\nTop-1%% candidates: 3-pop = %d, C1-C2 = %d, C1-C3 = %d, C2-C3 = %d\n",
            nrow(top_3pop), nrow(top_C1C2), nrow(top_C1C3), nrow(top_C2C3)))

# Manhattan-style Fst plot (3-pop)
anchored <- af_dt[grepl("^(Aradu|Araip)", chr)]
chr_levels <- c(paste0("Aradu.A0", 1:9), "Aradu.A10",
                paste0("Araip.B0", 1:9), "Araip.B10")
anchored[, chr := factor(chr, levels = chr_levels)]
chr_max <- anchored[, .(max_pos = max(pos)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
anchored <- merge(anchored, chr_max[, .(chr, offset)], by = "chr")
anchored[, cumpos := pos + offset]
chr_centers <- anchored[, .(center = mean(cumpos)), by = chr]
thr <- quantile(anchored$Fst_3pop, 0.99, na.rm = TRUE)

p <- ggplot(anchored, aes(cumpos, Fst_3pop, colour = chr)) +
  geom_point(size = 0.6, alpha = 0.7) +
  geom_hline(yintercept = thr, colour = "#d62728", linetype = "dashed") +
  scale_x_continuous(breaks = chr_centers$center,
                     labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                     expand = c(0.01, 0.01)) +
  scale_colour_manual(values = rep(c("#1b6ca8","#7f7f7f"), 10),
                      guide = "none") +
  labs(x = NULL, y = "F_ST (K = 3 clusters)",
       title = sprintf("F_ST scan across the K = 3 sNMF clusters (top 1%% threshold = %.3f)", thr)) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7))
save_fig(p, "fig_fst_manhattan_3pop", 11, 4.5)

# Per-pairwise Manhattan as 3-panel grid
make_pair_panel <- function(col, title) {
  thr <- quantile(anchored[[col]], 0.99, na.rm = TRUE)
  ggplot(anchored, aes_string("cumpos", col, colour = "chr")) +
    geom_point(size = 0.4, alpha = 0.7) +
    geom_hline(yintercept = thr, colour = "#d62728", linetype = "dashed") +
    scale_x_continuous(breaks = chr_centers$center,
                       labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                       expand = c(0.01, 0.01)) +
    scale_colour_manual(values = rep(c("#1b6ca8","#7f7f7f"), 10),
                        guide = "none") +
    labs(x = NULL, y = "F_ST", title = title) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 6),
          plot.title = element_text(size = 10))
}
suppressPackageStartupMessages({
  library(patchwork)
})
p_pair <- make_pair_panel("Fst_C1C2",
                          "C1 (East African Hypogaea) vs C2 (West/South Fastigiata)") /
          make_pair_panel("Fst_C1C3",
                          "C1 (East African) vs C3 (Senegal-isolated)") /
          make_pair_panel("Fst_C2C3",
                          "C2 (West/South) vs C3 (Senegal-isolated)")
save_fig(p_pair, "fig_fst_manhattan_pairwise", 11, 9)

cat(sprintf("\nWritten: %s\n", file.path(OUT, "fst_per_marker.tsv")))
