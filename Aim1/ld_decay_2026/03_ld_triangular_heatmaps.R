# 03_ld_triangular_heatmaps.R
# Author: Benjamin Narh-Madey
#
# Triangular LD-block heatmaps (Haploview / LDheatmap canonical style)
# around the two GWAS lead SNPs:
#   - A03 distal SC SeedWgt: AX-147217820 at Aradu.A03:123,007,478
#   - A01 ~7 Mb LC PodWgt:   AX-176823812 at Aradu.A01:7,062,568
#
# Plus clean per-cluster decay curves with bootstrap ribbons replacing
# the previous spaghetti-line figure.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "ld_decay_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf  <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M   <- gf$genotfinal
indivnames <- gf$accessions
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]

# --- Triangular LD heatmap helper ------------------------------------------
# For a chromosome region (chr, start_bp, end_bp), compute pairwise r2 for
# every retained marker pair within the region and draw a rotated-square
# triangular heatmap (markers on diagonal; cells above = r2 between pairs).
ld_triangle <- function(chr_, hard_cap_bp, lead_pos, label, lead_marker,
                        maf_thresh = 0.05) {
  # Window: hard cap on physical distance from the lead (±hard_cap_bp)
  idx_ch <- which(map$chr == chr_ &
                  map$pos >= lead_pos - hard_cap_bp &
                  map$pos <= lead_pos + hard_cap_bp)
  if (length(idx_ch) < 10) return(NULL)
  M_ch <- M[, idx_ch, drop = FALSE]
  p    <- colMeans(M_ch, na.rm = TRUE) / 2
  maf  <- pmin(p, 1 - p)
  keep <- which(maf >= maf_thresh)
  if (length(keep) < 10) return(NULL)
  M_ch <- M_ch[, keep, drop = FALSE]
  pos_bp <- map$pos[idx_ch][keep]
  ord <- order(pos_bp)
  pos_kb <- pos_bp[ord] / 1e3
  M_ch <- M_ch[, ord, drop = FALSE]
  marker_ids <- colnames(M_ch)
  n_mk <- length(pos_kb)
  cat(sprintf("  %s: %d markers in ±%.0f kb of lead (MAF >= %.2f)\n",
              label, n_mk, hard_cap_bp / 1e3, maf_thresh))

  # Pairwise r2 between every marker pair
  r2 <- matrix(NA_real_, n_mk, n_mk)
  for (i in seq_len(n_mk - 1)) {
    x <- M_ch[, i]
    for (j in seq(i + 1, n_mk)) {
      y <- M_ch[, j]
      ok <- !is.na(x) & !is.na(y)
      if (sum(ok) < 30) next
      r2[i, j] <- suppressWarnings(cor(x[ok], y[ok]))^2
    }
  }

  spacing_kb <- median(diff(pos_kb))
  lead_kb <- lead_pos / 1e3
  lead_idx <- which(marker_ids == lead_marker)
  if (length(lead_idx) == 0) {
    lead_idx <- which.min(abs(pos_kb - lead_kb))
  }
  ij <- which(!is.na(r2), arr.ind = TRUE)
  r2_dt <- data.table(i = ij[, 1], j = ij[, 2],
                      midpoint = (pos_kb[ij[, 1]] + pos_kb[ij[, 2]]) / 2,
                      halfdist = (pos_kb[ij[, 2]] - pos_kb[ij[, 1]]) / 2,
                      r2       = r2[ij])

  # ------ Triangle ------
  p_tri <- ggplot(r2_dt, aes(midpoint, halfdist, fill = r2)) +
    geom_tile(width = spacing_kb * 1.4, height = spacing_kb * 1.4) +
    geom_vline(xintercept = lead_kb, colour = "#d62728",
               linetype = "dashed", linewidth = 0.6) +
    annotate("text", x = lead_kb, y = max(r2_dt$halfdist) * 0.95,
             label = "Lead SNP", colour = "#d62728", size = 4,
             vjust = 1, hjust = -0.1, fontface = "bold") +
    scale_fill_gradientn(colours = c("#f7fbff","#deebf7","#9ecae1",
                                      "#4292c6","#08519c","#08306b"),
                         limits = c(0, 1), name = expression(r^2)) +
    coord_fixed(ratio = 1) +
    labs(x = NULL, y = "Half pairwise distance (kb)",
         title = label,
         subtitle = sprintf("Triangular LD heatmap; %d markers in ±%.0f kb of the lead SNP (MAF ≥ %.2f).",
                            n_mk, hard_cap_bp / 1e3, maf_thresh)) +
    theme_q1() +
    theme(legend.position = "right",
          axis.text.x = element_blank(), axis.ticks.x = element_blank())

  # ------ r2 vs distance from lead (LocusZoom-style row beneath) ------
  if (lead_idx <= n_mk) {
    r2_to_lead <- if (lead_idx == 1) {
      r2[1, 2:n_mk]
    } else if (lead_idx == n_mk) {
      r2[1:(n_mk - 1), n_mk]
    } else {
      c(r2[1:(lead_idx - 1), lead_idx], r2[lead_idx, (lead_idx + 1):n_mk])
    }
    pos_other <- pos_kb[-lead_idx]
    r2_lead_dt <- data.table(pos_kb = pos_other,
                             r2     = r2_to_lead,
                             dist_to_lead = pos_other - lead_kb)
    r2_lead_dt[, bin_r2 := cut(r2,
                                breaks = c(-Inf, 0.2, 0.4, 0.6, 0.8, 1.01),
                                labels = c("<0.2","0.2-0.4","0.4-0.6",
                                            "0.6-0.8",">0.8"),
                                right = FALSE)]
    pal_r2 <- c("<0.2" = "#bdbdbd", "0.2-0.4" = "#9ecae1",
                "0.4-0.6" = "#4292c6", "0.6-0.8" = "#2171b5",
                ">0.8" = "#08306b")
    p_row <- ggplot(r2_lead_dt, aes(pos_kb, r2, colour = bin_r2)) +
      geom_point(size = 2.4, alpha = 0.9) +
      geom_vline(xintercept = lead_kb, colour = "#d62728",
                 linetype = "dashed", linewidth = 0.6) +
      scale_colour_manual(values = pal_r2, name = expression(r^2~with~lead),
                          drop = FALSE) +
      scale_y_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
      labs(x = sprintf("Position on %s (kb)", chr_),
           y = expression(r^2~with~lead~SNP)) +
      theme_q1() +
      theme(legend.position = "right")
    p_tri / p_row + plot_layout(heights = c(2.4, 1), guides = "collect")
  } else {
    p_tri
  }
}

lead_A03 <- 123007478L
lead_A01 <- 7062568L

cat("computing A03 LD triangle (±5 Mb window)...\n")
p_A03 <- ld_triangle("Aradu.A03", hard_cap_bp = 5e6,
                     lead_pos = lead_A03,
                     lead_marker = "AX-147217820",
                     label = "Aradu.A03 — LD around the SC SeedWgt lead SNP (123 Mb)")
cat("computing A01 LD triangle (±5 Mb window)...\n")
p_A01 <- ld_triangle("Aradu.A01", hard_cap_bp = 5e6,
                     lead_pos = lead_A01,
                     lead_marker = "AX-176823812",
                     label = "Aradu.A01 — LD around the LC PodWgt lead SNP (7.06 Mb)")

if (!is.null(p_A03)) save_fig_pair(p_A03, FIG, "fig_ld_triangle_A03_SeedWgt", w = 12, h = 9)
if (!is.null(p_A01)) save_fig_pair(p_A01, FIG, "fig_ld_triangle_A01_PodWgt", w = 12, h = 9)

# --- Per-cluster LD decay curves with bootstrap ribbons --------------------
# Use the existing per-chr ld_pairs_subsample.tsv for the global panel; for
# per-cluster we recompute by sampling pairs within each cluster.
WIN_BP <- 5e6L; MAX_PAIRS_PER_CHR <- 1500L
set.seed(20260608)

anchored_chrs <- c(paste0("Aradu.A0", c(1:9, "10")),
                   paste0("Araip.B0", c(1:9, "10")))

compute_decay <- function(rows, label) {
  M_sub <- M[rows, , drop = FALSE]
  p <- colMeans(M_sub, na.rm = TRUE) / 2
  maf <- pmin(p, 1 - p)
  keep <- which(maf >= 0.05)
  M_sub <- M_sub[, keep, drop = FALSE]
  map_sub <- map[keep]
  pair_rows <- list()
  for (ch in anchored_chrs) {
    idx <- which(map_sub$chr == ch)
    if (length(idx) < 20) next
    pos_ch <- map_sub$pos[idx]
    M_ch <- M_sub[, idx, drop = FALSE]
    ord <- order(pos_ch); pos_ch <- pos_ch[ord]; M_ch <- M_ch[, ord, drop = FALSE]
    n_mk <- length(pos_ch)
    inner <- list()
    for (i in seq_len(n_mk - 1)) {
      js <- (i + 1):n_mk
      d <- pos_ch[js] - pos_ch[i]
      js <- js[d <= WIN_BP]
      if (length(js) == 0) next
      inner[[length(inner) + 1L]] <- data.table(
        i = i, j = js, d = pos_ch[js] - pos_ch[i])
    }
    pairs <- rbindlist(inner)
    if (nrow(pairs) > MAX_PAIRS_PER_CHR) {
      pairs <- pairs[sample.int(nrow(pairs), MAX_PAIRS_PER_CHR)]
    }
    r2 <- numeric(nrow(pairs))
    for (k in seq_len(nrow(pairs))) {
      x <- M_ch[, pairs$i[k]]; y <- M_ch[, pairs$j[k]]
      ok <- !is.na(x) & !is.na(y)
      if (sum(ok) < 30) { r2[k] <- NA_real_; next }
      r2[k] <- suppressWarnings(cor(x[ok], y[ok]))^2
    }
    pairs[, `:=`(r2 = r2, chr = ch, subset = label)]
    pair_rows[[length(pair_rows) + 1L]] <- pairs[!is.na(r2)]
  }
  rbindlist(pair_rows)
}

cat("computing per-cluster decay pairs...\n")
pair_dt <- rbindlist(list(
  compute_decay(seq_along(indivnames), "All_1049"),
  compute_decay(which(clust == 1),     "C1"),
  compute_decay(which(clust == 2),     "C2"),
  compute_decay(which(clust == 3),     "C3")
))

# Bin distance and compute mean r2 + bootstrap CI per subset
pair_dt[, d_kb := d / 1e3]
pair_dt[, dist_bin := cut(d_kb,
                          breaks = c(0, 5, 25, 50, 100, 250, 500,
                                     1000, 2000, 3000, 4000, 5000),
                          labels = c("0-5","5-25","25-50","50-100",
                                      "100-250","250-500","500-1000",
                                      "1-2 Mb","2-3 Mb","3-4 Mb","4-5 Mb"),
                          include.lowest = TRUE)]
boot_mean <- function(v, B = 200) {
  if (length(v) < 5) return(c(mean = NA, lo = NA, hi = NA))
  bs <- replicate(B, mean(sample(v, replace = TRUE)))
  c(mean = mean(v), lo = quantile(bs, 0.025, names = FALSE),
    hi = quantile(bs, 0.975, names = FALSE))
}
agg <- pair_dt[, {
  bs <- boot_mean(r2)
  list(mean_r2 = bs[1], lo = bs[2], hi = bs[3], n = .N,
       d_mid_kb = median(d_kb))
}, by = .(subset, dist_bin)]
agg <- agg[!is.na(mean_r2)]
agg[, subset := factor(subset, levels = c("All_1049","C1","C2","C3"))]

pal <- c(All_1049 = "#7f7f7f", C1 = "#1f77b4", C2 = "#2ca02c", C3 = "#d62728")
p_decay <- ggplot(agg, aes(d_mid_kb, mean_r2, colour = subset, fill = subset)) +
  geom_ribbon(aes(ymin = lo, ymax = hi, colour = NULL), alpha = 0.18) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  scale_x_log10(breaks = c(5, 50, 500, 5000),
                labels = c("5 kb","50 kb","500 kb","5 Mb")) +
  scale_colour_manual(values = pal, name = "Subset",
                      labels = c(All_1049 = "Whole panel (n=1049)",
                                  C1 = "C1 East African (n=293)",
                                  C2 = "C2 W/S African (n=645)",
                                  C3 = "C3 Senegal (n=111)")) +
  scale_fill_manual(values = pal, guide = "none") +
  geom_hline(yintercept = 0.1, linetype = "dashed", colour = "grey50",
             linewidth = 0.4) +
  labs(x = "Physical distance (log scale)",
       y = expression(Mean~r^2~"(with 95% bootstrap CI)"),
       title = "LD decay: whole panel vs K = 3 clusters",
       subtitle = "Within-cluster decay (441 kb to 1.03 Mb half-decay) is sharper than the panel-wide curve (1.86 Mb).\nGlobal decay is inflated by between-cluster admixture LD.",
       caption = "Bootstrap CI from 200 resamples per distance bin. MAF ≥ 0.05 within each subset.") +
  theme_q1()
save_fig_pair(p_decay, FIG, "fig_ld_decay_curves_clean", w = 11, h = 6)

cat(sprintf("Wrote LD triangular + clean decay figures in %s\n", FIG))
