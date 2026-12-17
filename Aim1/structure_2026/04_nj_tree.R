# 04_nj_tree.R
# Author: Benjamin Narh-Madey
#
# Neighbor-joining tree of the 1,049-accession panel from bitwise IBS
# distance. Tips coloured by K = 3 sNMF cluster + by country. Canonical
# population-structure figure (Lu et al. 2025; Bertioli et al. 2019).
#
# Rendering changes (2026-06-08): full 360-degree circular layout with
# larger canvas + larger tips + cluster-block colour ring; the previous
# fan layout with 8-degree open angle crammed 1,049 tips into 350 degrees
# and was unreadable at the bundled aspect.

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(adegenet)
  library(poppr)
  library(ggplot2)
  library(ggtree)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G  <- gf$genotfinal; indivnames <- gf$accessions

gl <- new("genlight", gen = G)
indNames(gl) <- indivnames

cat("computing bitwise IBS distance...\n")
t0 <- Sys.time()
d  <- bitwise.dist(gl, percent = TRUE)
attr(d, "Labels") <- indivnames
cat(sprintf("  %.0f s\n", as.numeric(Sys.time() - t0, units = "secs")))

cat("building NJ tree...\n")
tr <- ape::nj(d)

# Annotations
Q3 <- fread(file.path(OUT, "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
country_code <- c(Gh1="Ghana", Gh2="Ghana", Ml="Mali", Mlw="Malawi",
                  Mz="Mozambique", Ng="Niger", Sn="Senegal", Tg="Togo",
                  Ug="Uganda", Zam="Zambia")
meta <- fread(file.path(PROJ, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name")
meta[, country := country_code[Country]]
meta <- meta[match(indivnames, name)]

tip_dt <- data.table(label = indivnames,
                     cluster = factor(paste0("C", clust), levels = c("C1","C2","C3")),
                     country = meta$country)

# Use base R plot.phylo (type = "unrooted", lab4ut = "axial") for the
# readable full-canvas layout. ggtree's circular layout left ~ 60% of the
# canvas blank because of large default margins.
pal_country <- c(Ghana="#1b6ca8", Mali="#2ca02c", Malawi="#7fbf7b",
                 Mozambique="#fdae6b", Niger="#d62728", Senegal="#9467bd",
                 Togo="#e377c2", Uganda="#8c564b", Zambia="#7f7f7f")

draw_tree <- function(outpath, dev = c("png","pdf"),
                       tip_col, legend_dt, title_lab, subtitle_lab,
                       legend_title, show_labels = FALSE) {
  dev <- match.arg(dev)
  # Labelled trees need much more canvas so 1,049 names do not overlap.
  if (dev == "png") {
    w <- if (show_labels) 7800 else 4200
    h <- if (show_labels) 7800 else 4200
    png(outpath, width = w, height = h, res = 300, bg = "white")
  } else {
    w <- if (show_labels) 26 else 14
    h <- if (show_labels) 26 else 14
    pdf(outpath, width = w, height = h)
  }
  on.exit(dev.off(), add = TRUE)
  layout(matrix(c(1, 2), 1, 2, byrow = TRUE), widths = c(4.5, 1))
  par(mar = c(0, 0, 4, 0), xpd = NA)
  tip_idx <- match(tr$tip.label, indivnames)
  if (show_labels) {
    plot.phylo(tr, type = "fan", show.tip.label = TRUE,
                tip.color = tip_col[tip_idx],
                cex = 0.18, edge.width = 0.3,
                edge.color = "grey60", no.margin = FALSE,
                label.offset = 0.002)
    tiplabels(pch = 16, col = tip_col[tip_idx],
               cex = 0.45, frame = "none", adj = 0.5)
  } else {
    plot.phylo(tr, type = "fan", show.tip.label = FALSE,
                edge.width = 0.4, edge.color = "grey55",
                no.margin = FALSE)
    tiplabels(pch = 16, col = tip_col[tip_idx],
               cex = 0.9, frame = "none", adj = 0.5)
  }
  # No-title rule: figure carries no baked-in title/subtitle (caption only).
  # (title_lab / subtitle_lab retained as args for provenance but not drawn.)
  par(mar = c(0, 0, 0, 0))
  plot.new()
  legend("center", legend = legend_dt$lab,
          pch = 16, col = legend_dt$col,
          cex = 1.3, pt.cex = 2.2, bty = "n",
          title = legend_title, title.font = 2)
}

# Cluster colouring
cluster_pal <- pal_cluster[c("C1","C2","C3")]
tip_col_cluster <- cluster_pal[as.character(tip_dt$cluster)]
legend_cluster <- data.frame(lab = names(cluster_pal),
                              col = unname(cluster_pal))
draw_tree(file.path(FIG, "fig_nj_tree_cluster.png"), dev = "png",
           tip_col = tip_col_cluster,
           legend_dt = legend_cluster,
           legend_title = "K = 3 sNMF cluster",
           title_lab = "Neighbour-joining tree (bitwise IBS distance) - K = 3 sNMF cluster",
           subtitle_lab = "n = 1,049 accessions; C3 (Senegal-isolated) forms a tight clade; C1 and C2 split into two large clades.")
draw_tree(file.path(FIG, "fig_nj_tree_cluster.pdf"), dev = "pdf",
           tip_col = tip_col_cluster,
           legend_dt = legend_cluster,
           legend_title = "K = 3 sNMF cluster",
           title_lab = "Neighbour-joining tree (bitwise IBS distance) - K = 3 sNMF cluster",
           subtitle_lab = "n = 1,049 accessions; C3 (Senegal-isolated) forms a tight clade; C1 and C2 split into two large clades.")

# Country colouring
tip_country_col <- pal_country[as.character(tip_dt$country)]
tip_country_col[is.na(tip_country_col)] <- "grey75"
legend_country <- data.frame(lab = names(pal_country),
                              col = unname(pal_country))
draw_tree(file.path(FIG, "fig_nj_tree_country.png"), dev = "png",
           tip_col = tip_country_col,
           legend_dt = legend_country,
           legend_title = "Country of origin",
           title_lab = "Neighbour-joining tree (bitwise IBS distance) - country of origin",
           subtitle_lab = "All 111 Senegalese accessions cluster together (purple); Ugandan / Ghanaian-I form the East African clade; Nigerian / Malian / Togolese / Zambian / Mozambican sit in the Fastigiata clade.")
draw_tree(file.path(FIG, "fig_nj_tree_country.pdf"), dev = "pdf",
           tip_col = tip_country_col,
           legend_dt = legend_country,
           legend_title = "Country of origin",
           title_lab = "Neighbour-joining tree (bitwise IBS distance) - country of origin",
           subtitle_lab = "All 111 Senegalese accessions cluster together (purple); Ugandan / Ghanaian-I form the East African clade; Nigerian / Malian / Togolese / Zambian / Mozambican sit in the Fastigiata clade.")

# Labelled variants — keep the original (dots-only) figures and add a new
# labelled rendering where every accession name is visible. The labelled
# variant uses a much larger canvas and tiny font so 1,049 tip names fit
# the fan layout without overlap.
draw_tree(file.path(FIG, "fig_nj_tree_cluster_labels.png"), dev = "png",
           tip_col = tip_col_cluster,
           legend_dt = legend_cluster,
           legend_title = "K = 3 sNMF cluster",
           title_lab = "Neighbour-joining tree - K = 3 sNMF cluster - all accession labels",
           subtitle_lab = "n = 1,049 accessions labelled by genotype-header ID; cex 0.18 to fit the fan layout.",
           show_labels = TRUE)
draw_tree(file.path(FIG, "fig_nj_tree_cluster_labels.pdf"), dev = "pdf",
           tip_col = tip_col_cluster,
           legend_dt = legend_cluster,
           legend_title = "K = 3 sNMF cluster",
           title_lab = "Neighbour-joining tree - K = 3 sNMF cluster - all accession labels",
           subtitle_lab = "n = 1,049 accessions labelled by genotype-header ID; cex 0.18 to fit the fan layout.",
           show_labels = TRUE)
draw_tree(file.path(FIG, "fig_nj_tree_country_labels.png"), dev = "png",
           tip_col = tip_country_col,
           legend_dt = legend_country,
           legend_title = "Country of origin",
           title_lab = "Neighbour-joining tree - country of origin - all accession labels",
           subtitle_lab = "n = 1,049 accessions labelled by genotype-header ID; cex 0.18 to fit the fan layout.",
           show_labels = TRUE)
draw_tree(file.path(FIG, "fig_nj_tree_country_labels.pdf"), dev = "pdf",
           tip_col = tip_country_col,
           legend_dt = legend_country,
           legend_title = "Country of origin",
           title_lab = "Neighbour-joining tree - country of origin - all accession labels",
           subtitle_lab = "n = 1,049 accessions labelled by genotype-header ID; cex 0.18 to fit the fan layout.",
           show_labels = TRUE)

cat(sprintf("Wrote NJ tree figures (original + labelled variants) in %s\n", FIG))
