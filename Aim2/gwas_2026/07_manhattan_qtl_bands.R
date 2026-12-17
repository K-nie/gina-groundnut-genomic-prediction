# 07_manhattan_qtl_bands.R
# Author: Benjamin Narh-Madey
#
# Genome-wide Manhattan for SC Hundred_SeedWgt_g and LC Hundred_PodWgt_g
# with literature QTL intervals drawn as semi-transparent background
# bands. Lead SNPs highlighted + labelled. The "GWAS figure of record"
# for the paper.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gw <- fread(file.path(OUT, "gwas_all.tsv"))
gw <- gw[grepl("^(Aradu|Araip)", chr)]

chr_levels <- c(paste0("Aradu.A0", c(1:9,"10")),
                paste0("Araip.B0", c(1:9,"10")))
gw[, chr := factor(chr, levels = chr_levels)]
chr_max <- gw[, .(max_pos = max(pos, na.rm = TRUE)), by = chr][order(chr)]
chr_max[, offset := c(0, cumsum(as.numeric(max_pos))[-.N])]
gw <- merge(gw, chr_max[, .(chr, offset)], by = "chr")
gw[, cumpos := pos + offset]
chr_centers <- gw[, .(center = mean(cumpos, na.rm = TRUE)), by = chr][order(chr)]

# Literature QTL intervals (same set used in candidate_genes_2026)
qtl <- data.table(
  locus_id = c("Pa_SS_A05","Pa_SS_A06","qHSW_A03_distal","Pa_SS_B05","Pa_SS_B06",
               "qLLS_A05_mid","qELS_B03_mid","Pa_BR_B05_distal","Pa_DTF_A04",
               "Pa_OilC_A07","Pa_RUST_A03_proximal","AhFAD2A","AhFAD2B"),
  chr      = c("Aradu.A05","Aradu.A06","Aradu.A03","Araip.B05","Araip.B06",
               "Aradu.A05","Araip.B03","Araip.B05","Aradu.A04",
               "Aradu.A07","Aradu.A03","Araip.B09","Araip.B09"),
  start    = c(92e6,5e6,110e6,115e6,5e6,40e6,60e6,130e6,40e6,60e6,5e6,1.1e6,132e6),
  end      = c(112e6,15e6,135e6,140e6,15e6,55e6,80e6,145e6,60e6,75e6,20e6,1.4e6,135e6),
  category = c("HSW/HPW","HSW/HPW","HSW","HSW","HPW","Leaf spot","Leaf spot",
               "Branching","Days to flower","Oil","Rust","Oleic","Oleic")
)
qtl[, chr := factor(chr, levels = chr_levels)]
qtl <- merge(qtl, chr_max[, .(chr, offset)], by = "chr")
qtl[, cum_start := start + offset]
qtl[, cum_end   := end   + offset]

pal_cat <- c("HSW/HPW" = "#1f77b4", "HSW" = "#aec7e8", "HPW" = "#9ecae1",
             "Leaf spot" = "#2ca02c", "Branching" = "#fdae6b",
             "Days to flower" = "#fcd6a3", "Oil" = "#9467bd",
             "Rust" = "#d62728", "Oleic" = "#7f7f7f")

# Lead SNPs and labels
leads <- data.table(
  cycle = c("SC","LC"),
  trait = c("Hundred_SeedWgt_g","Hundred_PodWgt_g"),
  marker = c("AX-147217820","AX-176823812")
)

manhattan_one <- function(cyc, trait_, title_lab) {
  d <- gw[cycle == cyc & trait == trait_]
  if (nrow(d) == 0) return(NULL)
  d[, alt_band := as.integer(chr) %% 2]
  lead_row <- d[marker == leads[cycle == cyc & trait == trait_, marker]]
  bonf <- -log10(0.05 / 8429)   # full QC panel (L = 8,429 markers), threshold = 5.23
  ggplot(d) +
    geom_rect(data = qtl,
              aes(xmin = cum_start, xmax = cum_end,
                  ymin = -Inf, ymax = Inf, fill = category),
              alpha = 0.18, colour = NA) +
    geom_point(aes(cumpos, neglog10p, colour = factor(alt_band)),
               size = 0.55, alpha = 0.7) +
    geom_point(data = lead_row,
               aes(cumpos, neglog10p), colour = "#d62728",
               size = 4, shape = 18) +
    geom_text_repel(data = lead_row,
                    aes(cumpos, neglog10p,
                        label = sprintf("%s\n%s:%s, -log10p = %.2f",
                                        marker, chr,
                                        format(pos, big.mark = ","),
                                        neglog10p)),
                    size = 3.4, nudge_y = 0.8, segment.size = 0.3,
                    seed = 20260608, force = 6, box.padding = 0.6) +
    geom_hline(yintercept = bonf, linetype = "dashed",
               colour = "red", linewidth = 0.4) +
    geom_hline(yintercept = 4, linetype = "dotted",
               colour = "grey45", linewidth = 0.4) +
    scale_colour_manual(values = c("0" = "#1f77b4", "1" = "#7f7f7f"),
                        guide = "none") +
    scale_fill_manual(values = pal_cat, name = "Literature QTL") +
    scale_x_continuous(breaks = chr_centers$center,
                       labels = sub("Aradu\\.|Araip\\.", "", chr_centers$chr),
                       expand = c(0.005, 0.005)) +
    labs(x = NULL, y = expression(-log[10](p)), tag = "a") +
    theme_q1() +
    theme(plot.tag = element_text(face = "bold", size = 16)) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
          legend.position = "right")
}

p_SC <- manhattan_one("SC", "Hundred_SeedWgt_g",
                       "SC Hundred-seed weight — GWAS with literature QTL overlay")
p_LC <- manhattan_one("LC", "Hundred_PodWgt_g",
                       "LC Hundred-pod weight — GWAS with literature QTL overlay")

p_combo <- p_SC / p_LC + plot_layout(guides = "collect") &
  theme(legend.position = "right")
save_fig_pair(p_combo, FIG, "fig_manhattan_qtl_overlay", w = 14, h = 10)

# Also keep them separately for slide-friendly use
save_fig_pair(p_SC, FIG, "fig_manhattan_qtl_overlay_SC_SeedWgt", w = 13, h = 5.5)
save_fig_pair(p_LC, FIG, "fig_manhattan_qtl_overlay_LC_PodWgt",  w = 13, h = 5.5)

cat(sprintf("Wrote 3 paired Manhattan-with-QTL figures in %s\n", FIG))
