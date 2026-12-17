# Render the maximum-likelihood tree as Supplementary Figure S1.
# Author: Benjamin Narh-Madey
#
# Rooting: the panel is 1,049 cultivated Arachis hypogaea accessions and holds no
# outgroup, so no accession can root the tree on external evidence. The tree is
# midpoint-rooted, which places the root at the middle of the longest tip-to-tip
# path. That is a convention, not an inference, and the legend says so.

suppressPackageStartupMessages({
  library(data.table); library(ape); library(phytools)
  library(ggtree); library(ggtreeExtra); library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
HERE <- file.path(PROJ, "Aim1", "ml_tree_20261215")
MFIG <- file.path(PROJ, "Manuscript", "rewrite_20261126", "figures")

tr  <- read.tree(file.path(HERE, "all_markers.treefile"))
key <- fread(file.path(HERE, "tip_key.tsv"))
tr$tip.label <- key$accession[match(tr$tip.label, key$id)]
stopifnot(!anyNA(tr$tip.label))

meta <- fread(file.path(PROJ, "Aim1", "amova_tree_20261215", "accession_cluster_programme.tsv"))
stopifnot(all(tr$tip.label %in% meta$accession))

tr <- ladderize(midpoint.root(tr))

OI  <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73")
lab <- c(C1 = "hypogaea (C1)", C2 = "fastigiata (C2)", C3 = "Precol (C3)")
prog <- c(Gh1 = "CSIR-SARI, Ghana", Gh2 = "CSIR-CRI, Ghana", Ml = "IER, Mali",
          Mlw = "DARS, Malawi", Mz = "IIAM, Mozambique", Ng = "INRAN, Niger",
          Sn = "ISRA, Senegal", Tg = "ITRA, Togo", Ug = "NaSARRI, Uganda",
          Zam = "ZARI, Zambia")
# Ten categories cannot be separated by an eight-colour colourblind-safe palette, so
# a many-category palette is used for the ring. The ring is a provenance annotation
# and no claim in the text turns on telling two programmes apart by colour alone.
ppal <- setNames(as.vector(grDevices::palette.colors(length(prog), "Tableau 10")),
                 unname(prog))

md <- as.data.frame(meta)
md$prog_lab <- factor(prog[md$programme], levels = unname(prog))
md$cluster  <- factor(md$cluster, levels = c("C1", "C2", "C3"))

p <- ggtree(tr, layout = "fan", open.angle = 12, size = 0.18, colour = "grey35") %<+%
  md +
  geom_tippoint(aes(colour = cluster), size = 0.55, stroke = 0) +
  scale_colour_manual(values = OI, labels = lab, name = NULL, na.translate = FALSE,
                      guide = guide_legend(order = 1, nrow = 1, override.aes = list(size = 2)))

# Root-to-tip distance is not constant here, so points drawn at a fixed radius leave
# a gap over the shallow clades. geom_fruit aligns the ring independently of tip
# depth, which is what the annotation needs.
# The ring's data frame carries its own column name. geom_fruit refuses a column
# that already exists on the tree data, and the cluster and programme columns are
# attached to the plot above.
ring <- data.frame(accession = md$accession, ring_prog = md$prog_lab)
# geom_tile's width is in branch-length units, which differ per tree, so it is set
# as a fraction of the tree's depth rather than as a fixed number.
depth <- max(p$data$x, na.rm = TRUE)
p <- p + geom_fruit(data = ring, geom = geom_tile,
                    mapping = aes(y = accession, fill = ring_prog),
                    width = 0.055 * depth, offset = 0.045) +
  scale_fill_manual(values = ppal, name = "Programme",
                    guide = guide_legend(order = 2, nrow = 2))

# Ultrafast-bootstrap support on the deeper splits only. Printing all internal
# labels would be unreadable, and the shallow ones carry no interpretation here.
nd <- as.data.table(p$data)[isTip == FALSE]
nd[, boot := suppressWarnings(as.numeric(label))]
nd <- nd[!is.na(boot) & boot >= 95 & branch.length > quantile(tr$edge.length, 0.995)]
p <- p + geom_point2(data = nd, aes(x = x, y = y), shape = 16, colour = "black",
                     size = 0.65, inherit.aes = FALSE)
cat(sprintf("deep well-supported nodes marked: %d\n", nrow(nd)))

# Branch lengths carry meaning here (substitutions per site under GTR+F+ASC), so
# the panel needs a scale bar. Max root-to-tip depth is 3.34, so a 0.5 bar is a
# readable fraction of the radius.
p <- p + geom_treescale(width = 0.5, x = 0, y = 0, fontsize = 1.9,
                        linesize = 0.25, offset = 12)

p <- p + theme(legend.position = "bottom", legend.box = "vertical",
               legend.box.just = "center", legend.margin = margin(0, 0, 0, 0),
               legend.box.spacing = unit(1, "mm"),
               legend.text = element_text(size = 6.0, family = "Helvetica"),
               legend.title = element_text(size = 6.4, family = "Helvetica"),
               legend.key.size = unit(3.0, "mm"), legend.spacing.y = unit(0.6, "mm"),
               legend.background = element_blank(),
               plot.margin = margin(1, 1, 1, 1, "mm"))

mm <- 1 / 25.4
# cairo_pdf needs X11, which is not present on this machine, so the standard pdf
# device is used with an explicit white background.
ggsave(file.path(HERE, "figures", "Fig2.pdf"), p, width = 183 * mm, height = 205 * mm,
       bg = "white")
ggsave(file.path(HERE, "figures", "Fig2.png"), p, width = 183 * mm, height = 205 * mm,
       dpi = 600, bg = "white")
file.copy(file.path(HERE, "figures", c("Fig2.pdf", "Fig2.png")), MFIG, overwrite = TRUE)

writeLines(capture.output(sessionInfo()), file.path(HERE, "sessionInfo_03.txt"))
cat("done\n")
