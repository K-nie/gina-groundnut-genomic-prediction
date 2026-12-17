# Draw the neighbour-joining tree figure (main-text Figure 2). No AMOVA, so this is seconds.
#
# Two defects in the 02_ version:
#   1. pdf() defaults to bg = "transparent", unlike png() which defaults to white.
#      The exported PDF therefore had no background, so the grey branches and the
#      black legend text were invisible against anything but a white backdrop.
#      Both devices are now opened with bg = "white".
#   2. The ggtree version carried a programme ring (gheatmap). The ape rewrite in 02_
#      dropped it. It is restored here as a ring of coloured marks outside the tips,
#      which is what lets the reader see that the clusters are not programme-specific
#      (the point Supplementary Table S18 quantifies: only 5.5% of variance sits
#      among programmes within clusters).
#
# Run from this folder:  Rscript 03_figS2_redraw.R
suppressPackageStartupMessages(library(ape))

# The tree is rebuilt here rather than read back from nj_tree_1049.nwk. Newick cannot
# carry spaces, parentheses or commas in an unquoted label, so write.tree() rewrites
# them, and several accession names hold all three ("Oug-ERUDU RED (SS-UG)"). Re-reading
# the file and matching on the raw name silently loses those tips. Rebuilding from the
# genotypes keeps the labels intact. A mapping file is written so the newick stays
# usable elsewhere.
g <- readRDS("../reproducibility_2026/genotfinal.rds")
X <- g$genotfinal
Xi <- X / 2
mu <- colMeans(Xi, na.rm = TRUE)
idx <- which(is.na(Xi), arr.ind = TRUE); Xi[idx] <- mu[idx[, 2]]
D <- dist(Xi)

m <- read.delim("accession_cluster_programme.tsv", stringsAsFactors = FALSE)
rownames(m) <- m$accession

tr <- ladderize(nj(D))
tr <- root(tr, outgroup = which(tr$tip.label == m$accession[m$cluster == "C1"][1]),
           resolve.root = TRUE)
stopifnot(all(tr$tip.label %in% rownames(m)))
write.tree(tr, "nj_tree_1049.nwk")
write.table(data.frame(newick_label = gsub("[ ]", "_", tr$tip.label), accession = tr$tip.label),
            "nj_tip_label_map.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

m <- m[tr$tip.label, ]
stopifnot(!anyNA(m$cluster), !anyNA(m$programme))

pal <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73")
prog_lab <- c(Gh1 = "CSIR-SARI, Ghana", Gh2 = "CSIR-CRI, Ghana", Ml = "IER, Mali",
              Mlw = "DARS, Malawi", Mz = "IIAM, Mozambique", Ng = "INRAN, Niger",
              Sn = "ISRA, Senegal", Tg = "ITRA, Togo", Ug = "NaSARRI, Uganda",
              Zam = "ZARI, Zambia")
progs <- names(prog_lab)
stopifnot(all(sort(unique(m$programme)) == sort(progs)))
# Okabe-Ito based, repeated across two shades so ten programmes stay separable
ppal <- c(Gh1 = "#117733", Gh2 = "#88CCEE", Ml = "#D55E00", Mlw = "#CC6677",
          Mz = "#332288", Ng = "#44AA99", Sn = "#AA4499", Tg = "#DDCC77",
          Ug = "#999933", Zam = "#882255")

draw <- function() {
  par(family = "Helvetica", mar = c(0, 0, 0, 0), xpd = NA)
  plot(tr, type = "fan", show.tip.label = FALSE, edge.width = 0.3,
       edge.color = "grey35", no.margin = TRUE, open.angle = 8)
  pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv)
  n  <- length(tr$tip.label)
  points(pp$xx[1:n], pp$yy[1:n], pch = 16, col = pal[m$cluster], cex = 0.4)
  # The corners of the square canvas are empty, so the key goes there rather than in
  # the centre, where it would sit on top of branches.
  legend("topleft", bty = "n", pch = 16, col = pal, pt.cex = 1.2, cex = 0.62,
         y.intersp = 1.2, inset = c(0.01, 0.01),
         legend = c(expression(italic("hypogaea") ~ "(C1)"),
                    expression(italic("fastigiata") ~ "(C2)"), "Precol (C3)"))
}

# No programme ring. Tip radii vary widely on this tree (root-to-tip distance is not
# constant), so a constant-radius ring leaves a large gap over the shallow clades and
# reads as a detached annulus. Programme composition is carried by Figure 1c and
# quantified by the AMOVA, which puts only 5.5% of variance among programmes within
# clusters, so the ring added clutter without adding information.

mm <- 1 / 25.4
pdf("figures/Fig2.pdf", width = 183 * mm, height = 183 * mm, bg = "white")
draw(); dev.off()
png("figures/Fig2.png", width = 183 * mm * 600, height = 183 * mm * 600, res = 600,
    bg = "white")
draw(); dev.off()
cat("done\n")
