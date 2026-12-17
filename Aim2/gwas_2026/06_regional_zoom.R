# 06_regional_zoom.R
# Author: Benjamin Narh-Madey
#
# LocusZoom-style regional zoom around the two lead SNPs from the
# focused GWAS:
#   - SC SeedWgt: AX-147217820 on Aradu.A03 at 123,007,478 bp
#   - LC PodWgt:  AX-176823812 on Aradu.A01 at 7,062,568   bp
#
# Top panel: -log10(p) vs position, with the lead SNP highlighted and
# the +/- 500 kb window framed.
# Bottom panel: candidate-gene track from the Bertioli 2016 Aradu GFF,
# showing flagged seed-trait candidate genes as coloured boxes.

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

gw   <- fread(file.path(OUT, "gwas_all.tsv"))
gene <- fread(file.path(PROJ, "Aim1", "candidate_gene_annotation_2026",
                        "candidate_genes_300kb.tsv"))

# Lead-SNP info
leads <- data.table(
  label = c("SC SeedWgt — Aradu.A03:123 Mb",
            "LC PodWgt — Aradu.A01:7.06 Mb"),
  cycle = c("SC","LC"),
  trait = c("Hundred_SeedWgt_g","Hundred_PodWgt_g"),
  chr   = c("Aradu.A03","Aradu.A01"),
  peak  = c(123007478L, 7062568L),
  marker = c("AX-147217820","AX-176823812"),
  gene_window = c("A03_SeedWgt_+/-300kb","A01_PodWgt_+/-300kb")
)
WIN_BP <- 1.5e6L      # ±1.5 Mb regional view (wider than the ±300 kb gene window)

one_zoom <- function(i) {
  lead <- leads[i]
  d_gw  <- gw[cycle == lead$cycle & trait == lead$trait &
                chr == lead$chr &
                pos >= lead$peak - WIN_BP & pos <= lead$peak + WIN_BP]
  if (nrow(d_gw) == 0) return(NULL)
  d_gw[, pos_rel := (pos - lead$peak) / 1e3]   # kb relative to peak
  d_gw[, is_lead := marker == lead$marker]
  d_gw[, MAF_lab := ifelse(is.na(MAF), "n/a", sprintf("MAF = %.2f", MAF))]

  d_gene <- gene[window == lead$gene_window]
  d_gene[, start_kb := (start - lead$peak) / 1e3]
  d_gene[, end_kb   := (end   - lead$peak) / 1e3]
  d_gene[, mid_kb   := (start_kb + end_kb) / 2]
  d_gene[, lbl := ifelse(candidate,
                         sub("(.{1,30}).*", "\\1", note), "")]

  # Top panel: -log10p
  p_top <- ggplot(d_gw, aes(pos_rel, neglog10p)) +
    geom_rect(xmin = -300, xmax = 300, ymin = -0.5,
              ymax = max(d_gw$neglog10p, na.rm = TRUE) + 1,
              fill = "#eaecee", colour = NA, alpha = 0.4) +
    geom_point(aes(colour = is_lead, size = is_lead),
               alpha = 0.85) +
    geom_text_repel(data = d_gw[is_lead == TRUE],
                    aes(label = sprintf("%s (-log10p = %.2f)\nposition %.3f Mb",
                                         marker, neglog10p, lead$peak / 1e6)),
                    size = 3.6, nudge_y = 0.5, segment.size = 0.3,
                    seed = 20260607) +
    scale_colour_manual(values = c("FALSE" = "#7f7f7f", "TRUE" = "#d62728"),
                        guide = "none") +
    scale_size_manual(values = c("FALSE" = 1.8, "TRUE" = 4.0),
                      guide = "none") +
    scale_x_continuous(limits = c(-WIN_BP / 1e3, WIN_BP / 1e3),
                       breaks = seq(-1500, 1500, 500)) +
    geom_hline(yintercept = -log10(0.05 / 8429), linetype = "dashed",
               colour = "red", linewidth = 0.4) +
    geom_hline(yintercept = 4, linetype = "dotted", colour = "grey50",
               linewidth = 0.4) +
    labs(x = NULL, y = expression(-log[10](p)),
         title = lead$label,
         subtitle = sprintf("±%.1f Mb regional view; light-grey band = ±300 kb candidate-gene window. Red dashed = Bonferroni; grey dotted = -log10(p) 4 suggestive.",
                            WIN_BP / 1e6)) +
    theme_q1()

  # Bottom panel: gene track
  if (nrow(d_gene) > 0) {
    d_gene[, type := ifelse(candidate, "Seed-trait candidate", "Other gene")]
    p_bot <- ggplot(d_gene) +
      geom_rect(aes(xmin = start_kb, xmax = end_kb,
                    ymin = 0.4, ymax = 0.6, fill = type),
                colour = NA) +
      geom_text_repel(data = d_gene[candidate == TRUE],
                      aes(x = mid_kb, y = 0.65, label = lbl),
                      size = 3.0, max.overlaps = 15,
                      direction = "y", nudge_y = 0.25,
                      segment.size = 0.2, seed = 20260607) +
      geom_vline(xintercept = 0, linetype = "dashed",
                 colour = "#d62728", linewidth = 0.5) +
      scale_x_continuous(limits = c(-WIN_BP / 1e3, WIN_BP / 1e3),
                         breaks = seq(-1500, 1500, 500)) +
      scale_y_continuous(limits = c(0, 1.2), breaks = NULL) +
      scale_fill_manual(values = c("Seed-trait candidate" = "#1b6ca8",
                                    "Other gene"          = "grey60"),
                        name = NULL) +
      labs(x = sprintf("Distance from %s (kb)", lead$marker), y = NULL) +
      theme_q1() +
      theme(panel.grid.major.y = element_blank())
    p_combo <- p_top / p_bot + plot_layout(heights = c(3, 1.4))
  } else {
    p_combo <- p_top
  }
  save_fig_pair(p_combo, FIG,
                paste0("fig_regional_zoom_", gsub("[^A-Za-z0-9]+","_", lead$label)),
                w = 12, h = 7)
}

for (i in seq_len(nrow(leads))) one_zoom(i)
cat(sprintf("Wrote regional zoom figures in %s\n", FIG))
