# Cophylogenetic comparison of the A and B subgenome trees (Supplementary Figure S3).
# Author: Benjamin Narh-Madey
#
# Groundnut is an allotetraploid. If the clusters in the main tree reflect the real
# division of the collection rather than a quirk of one subgenome, trees built from
# the A markers alone and the B markers alone should place accessions the same way.
# The tanglegram shows that comparison directly, and the Robinson-Foulds distance
# puts a number on it over all 1,049 tips.

suppressPackageStartupMessages({
  library(data.table); library(ape); library(phytools); library(phangorn)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
HERE <- file.path(PROJ, "Aim1", "ml_tree_20261215")
set.seed(20261215)

key  <- fread(file.path(HERE, "tip_key.tsv"))
meta <- fread(file.path(PROJ, "Aim1", "amova_tree_20261215", "accession_cluster_programme.tsv"))

rd <- function(f) {
  t <- read.tree(file.path(HERE, f))
  t$tip.label <- key$accession[match(t$tip.label, key$id)]
  stopifnot(!anyNA(t$tip.label))
  midpoint.root(t)
}
ta <- rd("A_subgenome.treefile"); tb <- rd("B_subgenome.treefile")

# Congruence over the whole tree, before any pruning.
rf  <- RF.dist(ta, tb, normalize = TRUE)
nrf <- RF.dist(ta, tb, normalize = FALSE)
cat(sprintf("Robinson-Foulds A vs B over %d tips: %.0f splits, normalised %.3f\n",
            Ntip(ta), nrf, rf))

# A tanglegram with 1,049 tips is unreadable, so it is drawn on a balanced random
# sample of 20 accessions per cluster. The sample is for display only; the
# Robinson-Foulds value above uses every tip.
samp <- meta[accession %in% ta$tip.label][, .SD[sample(.N, min(20, .N))], by = cluster]
sa <- keep.tip(ta, samp$accession); sb <- keep.tip(tb, samp$accession)

OI  <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73")
co  <- cophylo(sa, sb, rotate = TRUE)
lcol <- OI[meta$cluster[match(co$assoc[, 1], meta$accession)]]

mm <- 1 / 25.4
draw <- function() {
  par(family = "Helvetica")
  plot(co, link.type = "curved", link.lwd = 1.1, link.col = lcol,
       fsize = 0.32, pts = FALSE, ftype = "i")
  legend("bottom", horiz = TRUE, bty = "n", lwd = 2, col = OI, cex = 0.55,
         legend = c(expression(italic("hypogaea") ~ "(C1)"),
                    expression(italic("fastigiata") ~ "(C2)"), "Precol (C3)"))
}
pdf(file.path(HERE, "figures", "FigS1.pdf"), width = 183 * mm, height = 200 * mm, bg = "white")
draw(); dev.off()
png(file.path(HERE, "figures", "FigS1.png"), width = 183 * mm * 600, height = 200 * mm * 600,
    res = 600, bg = "white")
draw(); dev.off()

file.copy(file.path(HERE, "figures", c("FigS1.pdf", "FigS1.png")),
          file.path(PROJ, "Manuscript", "rewrite_20261126", "figures"), overwrite = TRUE)

fwrite(data.table(metric = c("tips", "RF_splits", "RF_normalised", "tanglegram_tips"),
                  value = c(Ntip(ta), nrf, round(rf, 4), Ntip(sa))),
       file.path(HERE, "AB_congruence.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(HERE, "sessionInfo_04.txt"))
cat("done\n")
