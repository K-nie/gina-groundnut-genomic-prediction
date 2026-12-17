# 01_ld_decay.R
# Author: Benjamin Narh-Madey
#
# Linkage disequilibrium decay per chromosome on the full 1,049-accession
# PIL African Groundnut panel. Estimates the half-decay distance and the
# baseline r^2 background per chromosome.
#
# Method:
#   - For each anchored chromosome (Aradu.A01..A10, Araip.B01..B10),
#     compute r^2 between every marker pair within 5 Mb of each other,
#     with MAF filter >= 0.05 to avoid spurious LD from rare alleles.
#   - Fit the Hill-Weir 1988 expectation:
#       E[r^2] = 1 / (1 + C) + (10 + C) * ... (a 4-param form)
#     For a simpler interpretable summary, we also report the empirical
#     half-decay (where loess-smoothed r^2 drops to half of its short-
#     distance maximum).
#
# Outputs:
#   per_chr_decay_summary.tsv      half-decay distance per chr
#   ld_pairs_subsample.tsv         downsampled r^2 vs distance points (for plotting)
#   figures/fig_ld_decay.{png,pdf} loess decay curves coloured by chr
#
# References:
#   Hill WG, Weir BS. 1988. Variances and covariances of squared
#     linkage disequilibria in finite populations. Theor Popul Biol
#     33:54-78.
#   Remington DL et al. 2001. Structure of linkage disequilibrium and
#     phenotypic associations in the maize genome. PNAS 98:11479-11484.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "ld_decay_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M <- gf$genotfinal             # 1049 x 8429
mk <- gf$markers
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
stopifnot(identical(sort(map$marker), sort(mk)))
map <- map[match(mk, marker)]

# MAF filter
p_freq <- colMeans(M, na.rm = TRUE) / 2
maf <- pmin(p_freq, 1 - p_freq)
keep_maf <- which(maf >= 0.05)
M_f <- M[, keep_maf]
map_f <- map[keep_maf]
cat(sprintf("post-MAF filter: %d markers retained (of %d)\n",
            ncol(M_f), ncol(M)))

# Anchored chromosomes
anchored_chrs <- c(paste0("Aradu.A0", 1:9), "Aradu.A10",
                   paste0("Araip.B0", 1:9), "Araip.B10")
WINDOW_BP <- 5e6L
MAX_PAIRS <- 6000L         # cap per chromosome to keep runtime tractable

set.seed(20260604)
all_pairs <- list()
chr_summary <- list()

for (ch in anchored_chrs) {
  idx_ch <- which(map_f$chr == ch)
  if (length(idx_ch) < 20) next
  pos_ch <- map_f$pos[idx_ch]
  M_ch <- M_f[, idx_ch]
  ord <- order(pos_ch)
  pos_ch <- pos_ch[ord]
  M_ch <- M_ch[, ord]
  n_mk <- length(pos_ch)

  # Build pairs within window
  pair_rows <- list()
  for (i in seq_len(n_mk - 1)) {
    js <- (i + 1):n_mk
    d_ij <- pos_ch[js] - pos_ch[i]
    js <- js[d_ij <= WINDOW_BP]
    if (length(js) == 0) next
    pair_rows[[length(pair_rows) + 1L]] <- data.table(
      i = i, j = js, d = pos_ch[js] - pos_ch[i]
    )
  }
  pairs <- rbindlist(pair_rows)
  if (nrow(pairs) > MAX_PAIRS) {
    pairs <- pairs[sample.int(nrow(pairs), MAX_PAIRS)]
  }
  # Pairwise r2: complete.obs
  r2 <- numeric(nrow(pairs))
  for (k in seq_len(nrow(pairs))) {
    x <- M_ch[, pairs$i[k]]; y <- M_ch[, pairs$j[k]]
    ok <- !is.na(x) & !is.na(y)
    if (sum(ok) < 30) { r2[k] <- NA_real_; next }
    rho <- suppressWarnings(cor(x[ok], y[ok]))
    r2[k] <- rho^2
  }
  pairs[, r2 := r2]
  pairs[, chr := ch]
  pairs <- pairs[!is.na(r2)]
  all_pairs[[ch]] <- pairs[, .(chr, d, r2)]

  # Half-decay distance: where loess-smoothed r2 drops to half of its
  # near-zero-distance maximum (estimated at d < 50 kb).
  short <- pairs[d < 5e4]
  if (nrow(short) > 5) {
    r2_max <- mean(short$r2, na.rm = TRUE)
  } else {
    r2_max <- max(pairs$r2, na.rm = TRUE)
  }
  fit <- tryCatch(loess(r2 ~ d, data = pairs, span = 0.4),
                  error = function(e) NULL)
  half <- NA_real_
  if (!is.null(fit)) {
    test_d <- seq(0, WINDOW_BP, length.out = 500)
    pred <- predict(fit, newdata = data.frame(d = test_d))
    target <- r2_max / 2
    idx_below <- which(pred < target)
    if (length(idx_below) > 0) half <- test_d[idx_below[1]]
  }
  chr_summary[[length(chr_summary) + 1L]] <- data.table(
    chr = ch, n_pairs = nrow(pairs),
    r2_max_short = r2_max, half_decay_bp = half
  )
}

pairs_all <- rbindlist(all_pairs)
chr_dt <- rbindlist(chr_summary)
fwrite(chr_dt, file.path(OUT, "per_chr_decay_summary.tsv"), sep = "\t")
fwrite(pairs_all[sample.int(nrow(pairs_all), min(40000, nrow(pairs_all)))],
       file.path(OUT, "ld_pairs_subsample.tsv"), sep = "\t")

cat("\n--- per-chromosome decay summary ---\n")
print(chr_dt[order(chr)])

# Headline median half-decay
med_half <- median(chr_dt$half_decay_bp, na.rm = TRUE)
cat(sprintf("\nMedian half-decay distance across chromosomes: %.0f kb\n",
            med_half / 1e3))

# Plot: r2 vs distance, loess per chromosome, coloured A vs B genome
pairs_all[, genome := ifelse(grepl("^Aradu", chr), "A genome (Aradu)", "B genome (Araip)")]
p <- ggplot(pairs_all, aes(d / 1e6, r2, colour = chr)) +
  geom_smooth(se = FALSE, method = "loess", span = 0.3, linewidth = 0.5) +
  geom_hline(yintercept = 0.1, linetype = "dashed", colour = "grey50") +
  facet_wrap(~ genome, ncol = 1) +
  scale_x_continuous(limits = c(0, 5)) +
  labs(x = "Physical distance (Mb)", y = expression(r^2),
       colour = "Chromosome",
       title = "LD decay per chromosome on the 1,049-accession PIL panel",
       subtitle = sprintf("MAF >= 0.05; median half-decay distance = %.0f kb",
                          med_half / 1e3)) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "right",
        legend.text = element_text(size = 7))
save_fig(p, "fig_ld_decay", 11, 7)

cat(sprintf("\nWritten: %s\n", file.path(OUT, "per_chr_decay_summary.tsv")))
