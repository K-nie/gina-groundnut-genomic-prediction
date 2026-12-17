# 02_within_cluster_decay.R
# Author: Benjamin Narh-Madey
#
# Within-cluster LD decay per K = 3 sNMF cluster. The global LD decay
# from script 01 mixes within-cluster recombination LD with
# between-cluster admixture LD. This script subsets the panel to each
# cluster and runs the decay analysis separately, giving the
# breeder-actionable per-pool LD estimate.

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
M_full <- gf$genotfinal
indivnames <- gf$accessions
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(M_full), marker)]

Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]

anchored_chrs <- c(paste0("Aradu.A0", 1:9), "Aradu.A10",
                   paste0("Araip.B0", 1:9), "Araip.B10")
WINDOW_BP <- 5e6L
MAX_PAIRS <- 4000L
SEED <- 20260604L

run_decay_for_subset <- function(M_sub, label) {
  # MAF filter within this subset
  p <- colMeans(M_sub, na.rm = TRUE) / 2
  maf <- pmin(p, 1 - p)
  keep <- which(maf >= 0.05)
  M_f <- M_sub[, keep]
  map_f <- map[keep]
  cat(sprintf("[%s] retained %d markers (of %d) after MAF >= 0.05\n",
              label, ncol(M_f), ncol(M_sub)))

  set.seed(SEED)
  chr_rows <- list()
  for (ch in anchored_chrs) {
    idx_ch <- which(map_f$chr == ch)
    if (length(idx_ch) < 20) next
    pos_ch <- map_f$pos[idx_ch]
    M_ch <- M_f[, idx_ch]
    ord <- order(pos_ch); pos_ch <- pos_ch[ord]; M_ch <- M_ch[, ord]
    n_mk <- length(pos_ch)
    pair_rows <- list()
    for (i in seq_len(n_mk - 1)) {
      js <- (i + 1):n_mk
      d_ij <- pos_ch[js] - pos_ch[i]
      js <- js[d_ij <= WINDOW_BP]
      if (length(js) == 0) next
      pair_rows[[length(pair_rows) + 1L]] <- data.table(
        i = i, j = js, d = pos_ch[js] - pos_ch[i])
    }
    pairs <- rbindlist(pair_rows)
    if (nrow(pairs) > MAX_PAIRS) pairs <- pairs[sample.int(nrow(pairs), MAX_PAIRS)]
    r2 <- numeric(nrow(pairs))
    for (k in seq_len(nrow(pairs))) {
      x <- M_ch[, pairs$i[k]]; y <- M_ch[, pairs$j[k]]
      ok <- !is.na(x) & !is.na(y)
      if (sum(ok) < 30) { r2[k] <- NA_real_; next }
      rho <- suppressWarnings(cor(x[ok], y[ok]))
      r2[k] <- rho^2
    }
    pairs[, `:=`(r2 = r2, chr = ch)]
    pairs <- pairs[!is.na(r2)]

    # Half-decay
    short <- pairs[d < 5e4]
    r2_max <- if (nrow(short) > 5) mean(short$r2, na.rm = TRUE) else max(pairs$r2, na.rm = TRUE)
    half <- NA_real_
    fit <- tryCatch(loess(r2 ~ d, data = pairs, span = 0.4),
                    error = function(e) NULL)
    if (!is.null(fit)) {
      td <- seq(0, WINDOW_BP, length.out = 500)
      pr <- predict(fit, newdata = data.frame(d = td))
      ix <- which(pr < r2_max / 2)
      if (length(ix) > 0) half <- td[ix[1]]
    }
    chr_rows[[length(chr_rows) + 1L]] <- data.table(
      subset = label, chr = ch, n_pairs = nrow(pairs),
      r2_max_short = r2_max, half_decay_bp = half)
  }
  rbindlist(chr_rows)
}

cluster_n <- table(clust)
cat("accessions per cluster:\n"); print(cluster_n)

results <- list()
for (k in 1:3) {
  rows <- which(clust == k)
  M_sub <- M_full[rows, , drop = FALSE]
  res <- run_decay_for_subset(M_sub, sprintf("C%d", k))
  results[[k]] <- res
}

# Also include the global from script 01 for side-by-side comparison
global <- fread(file.path(OUT, "per_chr_decay_summary.tsv"))
global[, subset := "all_1049"]
setcolorder(global, c("subset","chr","n_pairs","r2_max_short","half_decay_bp"))

all_dt <- rbind(rbindlist(results), global, fill = TRUE)
fwrite(all_dt, file.path(OUT, "per_chr_decay_within_vs_global.tsv"), sep = "\t")

# Median half-decay per subset
med <- all_dt[, .(median_half_decay_kb = median(half_decay_bp, na.rm = TRUE) / 1e3,
                  n_chr_no_decay      = sum(is.na(half_decay_bp))),
              by = subset]
fwrite(med, file.path(OUT, "within_vs_global_median.tsv"), sep = "\t")
cat("\n--- median half-decay (kb) per subset ---\n")
print(med)

# Figure: per-chromosome half-decay, side by side
plot_dt <- all_dt[!is.na(half_decay_bp)]
plot_dt[, chr := factor(chr, levels = anchored_chrs)]
p <- ggplot(plot_dt, aes(chr, half_decay_bp / 1e3, fill = subset)) +
  geom_col(position = position_dodge(0.7), width = 0.65) +
  scale_fill_manual(values = c(all_1049 = "#7f7f7f",
                                C1 = "#1b6ca8",
                                C2 = "#2ca02c",
                                C3 = "#d62728")) +
  labs(x = NULL, y = "Half-decay distance (kb)",
       fill = "Subset",
       title = "LD half-decay distance per chromosome: per-cluster vs global",
       subtitle = "Within-cluster numbers exclude between-cluster admixture LD") +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8))
save_fig(p, "fig_within_cluster_decay", 12, 5)

cat(sprintf("\nOutputs in: %s\n", OUT))
