# 03_pi_distributions.R
# Author: Benjamin Narh-Madey
#
# Per-cluster nucleotide diversity (π) distributions and ratios.
# Reproduces the Lu 2025 (Nat Genet peanut pangenome) "diversity bottleneck"
# figure style.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "selection_scans_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal; indivnames <- gf$accessions
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M), marker)]

p1_freq <- colMeans(M[clust == 1, ], na.rm = TRUE) / 2
p2_freq <- colMeans(M[clust == 2, ], na.rm = TRUE) / 2
p3_freq <- colMeans(M[clust == 3, ], na.rm = TRUE) / 2
pi_marker <- function(p) 2 * p * (1 - p)
pi_dt <- data.table(marker = colnames(M), chr = map$chr, pos = map$pos,
                    C1 = pi_marker(p1_freq),
                    C2 = pi_marker(p2_freq),
                    C3 = pi_marker(p3_freq))

# Fig 1: per-cluster π density
long_pi <- melt(pi_dt[!is.na(C1) & !is.na(C2) & !is.na(C3),
                       .(C1, C2, C3)],
                variable.name = "cluster", value.name = "pi")
medians <- long_pi[, .(med = median(pi)), by = cluster]
p1 <- ggplot(long_pi, aes(pi, colour = cluster, fill = cluster)) +
  geom_density(alpha = 0.25, linewidth = 0.9) +
  geom_vline(data = medians, aes(xintercept = med, colour = cluster),
             linetype = "dashed", linewidth = 0.5) +
  scale_colour_manual(values = pal_cluster, name = "Cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = "Per-marker nucleotide diversity (π)",
       y = "Density",
       title = "Per-cluster nucleotide diversity (π) distribution",
       subtitle = "Senegal-isolated C3 (n = 111) is shifted left — the Lu 2025 (Nat Genet) bottleneck signature.\nMedian π: C1 = 0.245, C2 = 0.239, C3 = 0.076.",
       caption = "π_i = 2 p_i (1 − p_i) per marker; MAF unfiltered.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_pi_density_per_cluster", w = 10, h = 6)

# Fig 2: chromosome-level π ratios (sliding 1 Mb window, 200 kb step)
anchored_chrs <- c(paste0("Aradu.A0", c(1:9,"10")),
                   paste0("Araip.B0", c(1:9,"10")))
WIN <- 1e6L; STEP <- 2e5L
sliding_pi <- function(ch) {
  d <- pi_dt[chr == ch]
  if (nrow(d) < 5) return(NULL)
  pos_range <- seq(0, max(d$pos), by = STEP)
  out <- data.table(window_start = pos_range, chr = ch)
  out[, mid_Mb := (window_start + WIN / 2) / 1e6]
  out[, pi_C2 := sapply(window_start, function(s) {
    sub <- d[pos >= s & pos < s + WIN]
    if (nrow(sub) < 3) NA_real_ else mean(sub$C2, na.rm = TRUE)
  })]
  out[, pi_C3 := sapply(window_start, function(s) {
    sub <- d[pos >= s & pos < s + WIN]
    if (nrow(sub) < 3) NA_real_ else mean(sub$C3, na.rm = TRUE)
  })]
  out[, pi_C1 := sapply(window_start, function(s) {
    sub <- d[pos >= s & pos < s + WIN]
    if (nrow(sub) < 3) NA_real_ else mean(sub$C1, na.rm = TRUE)
  })]
  out
}
sw <- rbindlist(lapply(anchored_chrs, sliding_pi))
sw[, ratio_C2_C3 := pi_C2 / pi_C3]

sw[, chr := factor(chr, levels = anchored_chrs)]
chr_max <- sw[, .(max_pos = max(mid_Mb, na.rm = TRUE)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
sw <- merge(sw, chr_max[, .(chr, offset)], by = "chr")
sw[, cum_Mb := mid_Mb + offset]
chr_centers <- sw[, .(center = mean(cum_Mb, na.rm = TRUE)), by = chr]

p2 <- ggplot(sw[!is.na(ratio_C2_C3) & is.finite(ratio_C2_C3)],
             aes(cum_Mb, log2(ratio_C2_C3), colour = chr)) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_hline(yintercept = 0, colour = "grey50", linetype = "dashed") +
  scale_colour_manual(values = rep(c("#1f77b4","#7f7f7f"), 10), guide = "none") +
  scale_x_continuous(breaks = chr_centers$center,
                     labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                     expand = c(0.005, 0.005)) +
  labs(x = NULL, y = expression(log[2](pi[C2] / pi[C3])),
       title = "Genome-wide π_C2 / π_C3 ratio (1 Mb sliding window, 200 kb step)",
       subtitle = "Positive bars = C2 retains more diversity than C3 (the Senegal bottleneck region).\nMean ratio across the genome = 3.13 — Senegal is 3× less diverse on average.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_fig_pair(p2, FIG, "fig_pi_C2_over_C3_genome", w = 12, h = 5.5)

cat(sprintf("Wrote π distribution figures in %s\n", FIG))
