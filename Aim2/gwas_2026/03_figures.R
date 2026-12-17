# 03_figures.R
# Author: Benjamin Narh-Madey
#
# Manhattan + QQ plots for the four GWAS runs (SC + LC x Hundred_PodWgt_g +
# Hundred_SeedWgt_g). Overlay Bonferroni and suggestive (-log10 p = 4) lines.
# Highlight markers on the literature seed-weight chromosomes
# (Aradu.A05, Aradu.A06, Araip.B05, Araip.B06).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

all_g <- fread(file.path(OUT, "gwas_all.tsv"))

# Compute chromosome cumulative position for manhattan
anchored <- all_g[grepl("^(Aradu|Araip)\\.[AB][0-9]+$", chr)]
chr_levels <- c(paste0("Aradu.A0", 1:9), "Aradu.A10",
                paste0("Araip.B0", 1:9), "Araip.B10")
anchored[, chr := factor(chr, levels = chr_levels)]

chr_max <- anchored[, .(max_pos = max(pos)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
anchored <- merge(anchored, chr_max[, .(chr, offset)], by = "chr")
anchored[, cumpos := pos + offset]
chr_centers <- anchored[, .(center = mean(cumpos)), by = chr]

bonf <- -log10(0.05 / nrow(anchored[cycle == "SC" & trait == "Hundred_PodWgt_g"]))

# Highlight chromosomes that carry the literature seed-weight QTL
seedwt_chrs <- c("Aradu.A05","Aradu.A06","Araip.B05","Araip.B06")
anchored[, highlight := chr %in% seedwt_chrs]

make_manhattan <- function(d, title) {
  ggplot(d, aes(cumpos, neglog10p)) +
    geom_point(aes(colour = highlight, alpha = highlight), size = 0.7) +
    geom_hline(yintercept = bonf, colour = "#d62728", linetype = "dashed",
               linewidth = 0.4) +
    geom_hline(yintercept = 4,    colour = "grey50", linetype = "dotted",
               linewidth = 0.4) +
    scale_colour_manual(values = c("TRUE" = "#1b6ca8", "FALSE" = "grey60"),
                        guide = "none") +
    scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.5), guide = "none") +
    scale_x_continuous(breaks = chr_centers$center,
                       labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                       expand = c(0.01, 0.01)) +
    labs(x = NULL, y = expression(-log[10](p)), title = title) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 7),
          plot.title  = element_text(size = 10))
}

manhattans <- list()
for (cyc in c("SC", "LC")) {
  for (tr in c("Hundred_PodWgt_g", "Hundred_SeedWgt_g")) {
    d <- anchored[cycle == cyc & trait == tr]
    if (nrow(d) == 0) next
    p <- make_manhattan(d, sprintf("%s, %s (n = %d)",
                                   cyc, tr,
                                   length(unique(d$marker))))
    save_fig(p, sprintf("manhattan_%s_%s", cyc, tr), 10, 4)
    manhattans[[paste(cyc, tr)]] <- p
  }
}
# 2 x 2 grid
combo <- wrap_plots(manhattans, ncol = 1) +
  plot_annotation(title = "GWAS for 100-pod and 100-seed weight",
                  subtitle = sprintf("Bonferroni (red dashed) = -log10(p) %.2f; suggestive (grey dotted) = -log10(p) 4.00; Aradu.A05/A06 + Araip.B05/B06 highlighted blue",
                                     bonf))
save_fig(combo, "manhattan_all_panels", 11, 11)

# QQ plots per (cycle, trait)
make_qq <- function(d, title) {
  d <- d[!is.na(neglog10p)]
  d <- d[order(-neglog10p)]
  expected <- -log10(ppoints(nrow(d)))
  qq <- data.table(expected = expected, observed = d$neglog10p)
  ggplot(qq, aes(expected, observed)) +
    geom_point(size = 0.7, alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "#d62728") +
    labs(x = expression(Expected~-log[10](p)),
         y = expression(Observed~-log[10](p)),
         title = title) +
    theme_minimal(base_size = 10)
}

qqs <- list()
for (cyc in c("SC","LC")) {
  for (tr in c("Hundred_PodWgt_g","Hundred_SeedWgt_g")) {
    d <- all_g[cycle == cyc & trait == tr]
    if (nrow(d) == 0) next
    p <- make_qq(d, sprintf("QQ: %s %s", cyc, tr))
    qqs[[paste(cyc, tr)]] <- p
  }
}
qq_grid <- wrap_plots(qqs, ncol = 2)
save_fig(qq_grid, "qq_all_panels", 9, 8)

# Top 20 hits per (cycle, trait) table
top20 <- all_g[order(-neglog10p), head(.SD, 20),
               by = .(cycle, trait)]
fwrite(top20, file.path(OUT, "top20_hits_per_trait.tsv"), sep = "\t")

cat("figures + tables in:", FIG, OUT, "\n")
