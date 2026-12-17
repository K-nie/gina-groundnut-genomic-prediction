# 03_extra_figures.R
# Author: Benjamin Narh-Madey

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "power_perm_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

perm <- readRDS(file.path(OUT, "permutation_null_full.rds"))
summary_dt <- fread(file.path(OUT, "permutation_summary.tsv"))

# Build long table from the saved permutation results
mk_hist_dt <- function(p, label) {
  data.table(comparison = label,
             observed   = p$observed_max,
             perm_max   = p$perm_max,
             perm_named = p$perm_top_at_named)
}
hist_dt <- rbind(
  mk_hist_dt(perm$A03, "SC SeedWgt A03 distal"),
  mk_hist_dt(perm$A01, "LC PodWgt  A01 ~7 Mb")
)
hist_dt[, comparison := factor(comparison,
                               levels = c("SC SeedWgt A03 distal","LC PodWgt  A01 ~7 Mb"))]

# Fig: per-comparison null vs observed for "max across all markers"
p1 <- ggplot(hist_dt, aes(perm_max)) +
  geom_histogram(bins = 30, fill = "#7fbf7b", colour = "white") +
  geom_vline(aes(xintercept = observed), colour = "#d62728",
             linetype = "dashed", linewidth = 0.8) +
  geom_text(data = unique(hist_dt[, .(comparison, observed)]),
            aes(x = observed, y = Inf, label = sprintf("Observed = %.2f", observed)),
            vjust = 2, hjust = -0.05, colour = "#d62728", size = 4) +
  facet_wrap(~ comparison, scales = "free", ncol = 1) +
  labs(x = expression(Maximum~-log[10](p)~"under permuted phenotypes"),
       y = "Count",
       title = "Permutation null vs observed (genome-wide-max −log10p)",
       subtitle = "Dashed red = observed value. A01 hit (genome-wide p = 0.042) sits in the upper tail of the null distribution.",
       caption = "500 phenotype permutations, K + 5 PC rrBLUP GWAS each.") +
  theme_q1()
save_fig_pair(p1, FIG, "fig_permutation_null_histograms", w = 10, h = 8)

# Per-comparison "named SNP" null
p2 <- ggplot(hist_dt, aes(perm_named)) +
  geom_histogram(bins = 30, fill = "#1f77b4", colour = "white") +
  geom_vline(aes(xintercept = observed), colour = "#d62728",
             linetype = "dashed", linewidth = 0.8) +
  facet_wrap(~ comparison, scales = "free", ncol = 1) +
  labs(x = expression(-log[10](p)~at~the~named~marker~under~permuted~phenotypes),
       y = "Count",
       title = "Permutation null at the named SNP",
       subtitle = "Empirical p (named SNP): A03 = 0.002, A01 = 0.000 — both far above the permuted null.",
       caption = "Dashed red = observed -log10p at the named marker.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_permutation_named_snp_null", w = 10, h = 8)

cat(sprintf("Wrote 2 additional paired figures in %s\n", FIG))
