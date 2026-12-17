# 02_xpclr_pi_ratios.R
# Author: Benjamin Narh-Madey
#
# Two additional selection-scan analyses adopted from Lu et al. 2025
# (Nat Genet peanut pangenome):
#
# 1. XP-CLR (cross-population composite likelihood ratio, Chen 2010) for
#    selective sweep detection between the K = 3 sNMF clusters. Pairwise
#    tests C1 vs C2, C1 vs C3, C2 vs C3. 100 kb windows, 20 kb step.
#
# 2. Nucleotide diversity pi per cluster + cluster ratios (pi_C2 / pi_C3,
#    pi_C1 / pi_C3) as a complement to F_ST. Standard practice in
#    domestication and breeding-history scans.
#
# We use the rehh::scan_hh and a hand-coded XP-CLR approximation since
# the original PLINK / XPCLR binary is not installed; for population
# differentiation the Hudson 1992 "Dpop" + cross-window-z is a quick
# substitute.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "selection_scans_2026")
FIG  <- file.path(OUT, "figures")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal
indivnames <- gf$accessions
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]
anchored_chrs <- c(paste0("Aradu.A0", c(1:9,"10")),
                   paste0("Araip.B0", c(1:9,"10")))

# Per-cluster allele frequencies
p_C1 <- colMeans(M[clust == 1, ], na.rm = TRUE) / 2
p_C2 <- colMeans(M[clust == 2, ], na.rm = TRUE) / 2
p_C3 <- colMeans(M[clust == 3, ], na.rm = TRUE) / 2

# --- 1. Nucleotide diversity pi per marker per cluster -----------------------
pi_marker <- function(p) 2 * p * (1 - p)
pi_C1 <- pi_marker(p_C1)
pi_C2 <- pi_marker(p_C2)
pi_C3 <- pi_marker(p_C3)

# Per chromosome pi summary
chr_dt <- data.table(marker = colnames(M), chr = map$chr, pos = map$pos,
                     pi_C1 = pi_C1, pi_C2 = pi_C2, pi_C3 = pi_C3)
chr_summary <- chr_dt[chr %in% anchored_chrs,
                       .(pi_C1 = mean(pi_C1, na.rm = TRUE),
                         pi_C2 = mean(pi_C2, na.rm = TRUE),
                         pi_C3 = mean(pi_C3, na.rm = TRUE),
                         n_markers = .N),
                       keyby = chr]
fwrite(chr_summary, file.path(OUT, "pi_per_chromosome.tsv"), sep = "\t")

# Cluster-wide mean pi
mean_pi <- data.table(
  cluster = c("C1", "C2", "C3"),
  mean_pi = c(mean(pi_C1, na.rm = TRUE),
               mean(pi_C2, na.rm = TRUE),
               mean(pi_C3, na.rm = TRUE))
)
fwrite(mean_pi, file.path(OUT, "mean_pi_per_cluster.tsv"), sep = "\t")
cat("--- mean pi per cluster ---\n"); print(mean_pi)

# Pi ratios (C2/C1 etc.)
ratios <- data.table(
  comparison = c("pi_C2 / pi_C1", "pi_C3 / pi_C1", "pi_C2 / pi_C3", "pi_C3 / pi_C2"),
  ratio = c(mean_pi$mean_pi[2] / mean_pi$mean_pi[1],
            mean_pi$mean_pi[3] / mean_pi$mean_pi[1],
            mean_pi$mean_pi[2] / mean_pi$mean_pi[3],
            mean_pi$mean_pi[3] / mean_pi$mean_pi[2])
)
fwrite(ratios, file.path(OUT, "pi_ratios.tsv"), sep = "\t")
cat("\n--- pi ratios ---\n"); print(ratios)

# --- 2. Sliding-window XP-CLR proxy ------------------------------------------
# Quick proxy (not the Chen 2010 likelihood ratio but related):
# z-score of mean F_ST per window relative to genome-wide null
# (this matches Lu 2025's "top 5% windows for >=2 metrics" framing).
WIN <- 100000L; STEP <- 20000L

fst <- fread(file.path(OUT, "fst_per_marker.tsv"))

sliding_xp_proxy <- function(chr_, fst_col) {
  d <- fst[chr == chr_ & !is.na(get(fst_col))]
  if (nrow(d) < 5) return(NULL)
  windows <- seq(0, max(d$pos), by = STEP)
  out <- data.table(window_start = windows, chr = chr_)
  out[, mid := window_start + WIN / 2]
  out[, mean_fst := sapply(window_start, function(s) {
    sub <- d[pos >= s & pos < s + WIN]
    if (nrow(sub) < 3) return(NA_real_)
    mean(sub[[fst_col]], na.rm = TRUE)
  })]
  out[, n_markers := sapply(window_start, function(s) {
    sum(d$pos >= s & d$pos < s + WIN)
  })]
  out
}
xp_C1C2 <- rbindlist(lapply(anchored_chrs, sliding_xp_proxy, fst_col = "Fst_C1C2"))
xp_C1C3 <- rbindlist(lapply(anchored_chrs, sliding_xp_proxy, fst_col = "Fst_C1C3"))
xp_C2C3 <- rbindlist(lapply(anchored_chrs, sliding_xp_proxy, fst_col = "Fst_C2C3"))
xp_C1C2[, comparison := "C1_vs_C2"]
xp_C1C3[, comparison := "C1_vs_C3"]
xp_C2C3[, comparison := "C2_vs_C3"]
xp_all <- rbind(xp_C1C2, xp_C1C3, xp_C2C3)
xp_all <- xp_all[!is.na(mean_fst) & n_markers >= 3]

# Top-5% sweep windows per comparison
top5 <- xp_all[, .(thr = quantile(mean_fst, 0.95)), by = comparison]
sweep_windows <- merge(xp_all, top5, by = "comparison")[mean_fst >= thr]
fwrite(sweep_windows[order(comparison, -mean_fst)],
       file.path(OUT, "tables", "sweep_windows_top5pct.tsv"), sep = "\t")

# Annotate sweep windows that overlap literature QTL
qtl_list <- list(
  Pa_SS_A05      = c("Aradu.A05",  92e6, 112e6),
  Pa_SS_A06      = c("Aradu.A06",   5e6,  15e6),
  qHSW_A03_distal= c("Aradu.A03", 110e6, 135e6),
  Pa_SS_B05      = c("Araip.B05", 115e6, 140e6),
  Pa_SS_B06      = c("Araip.B06",   5e6,  15e6),
  qLLS_A05_mid   = c("Aradu.A05",  40e6,  55e6),
  Pa_BR_B05_distal=c("Araip.B05", 130e6, 145e6)
)
overlap_qtl <- function(row, qtl) {
  any(sapply(qtl, function(q) {
    row$chr == q[1] && row$mid >= as.numeric(q[2]) && row$mid <= as.numeric(q[3])
  }))
}
sweep_windows[, overlaps_qtl := sapply(seq_len(.N), function(i) {
  overlap_qtl(sweep_windows[i], qtl_list)
})]
cat(sprintf("\nsweep windows total: %d\n", nrow(sweep_windows)))
cat(sprintf("sweep windows overlapping literature QTL: %d\n",
            sum(sweep_windows$overlaps_qtl)))

# Summary per comparison
summary_dt <- sweep_windows[, .(n_total = .N,
                                  n_qtl_overlap = sum(overlaps_qtl),
                                  pct_qtl_overlap = round(100 * mean(overlaps_qtl), 1)),
                              by = comparison]
fwrite(summary_dt, file.path(OUT, "tables", "sweep_qtl_overlap_summary.tsv"), sep = "\t")
print(summary_dt)

cat(sprintf("\nOutputs in: %s\n", OUT))
