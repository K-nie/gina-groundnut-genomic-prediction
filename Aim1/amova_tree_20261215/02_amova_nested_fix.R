# Corrected nested AMOVA and the neighbour-joining tree figure.
#
# Why this script exists. 01_amova_nj.R fitted `d ~ clu/prg` and the two upper
# variance components came back NaN. The cause is the coding, not the data:
# programme codes repeat across clusters (Ugandan accessions, for example, fall
# in both C1 and C2), so `prg` is crossed with `clu`, not nested inside it, and
# pegas cannot form the nested sums of squares. Expressing the lower factor as
# interaction(clu, prg) makes every programme-within-cluster level unique to one
# cluster, which is the strict nesting the hierarchical model requires.
#
# The tree is also redrawn. ggtree on this machine fails against the installed
# ggplot2 ("@mapping must be <ggplot2::mapping>"), so the tree is drawn with
# ape::plot.phylo, the reference plotting routine for a phylo object.
#
# Run from this folder:  Rscript 02_amova_nested_fix.R
suppressPackageStartupMessages({library(pegas); library(ape)})
set.seed(20261215)

g <- readRDS("../reproducibility_2026/genotfinal.rds")
X <- g$genotfinal
Q <- read.delim("../structure_2026/Q_K3.tsv", check.names = FALSE)
stopifnot(identical(Q$name, rownames(X)))
cl <- c("Q1", "Q2", "Q3")[max.col(as.matrix(Q[, c("Q1", "Q2", "Q3")]), ties.method = "first")]
lab <- c(Q1 = NA, Q2 = NA, Q3 = NA); tc <- table(cl)
lab[names(tc)[tc == 293]] <- "C1"; lab[names(tc)[tc == 645]] <- "C2"; lab[names(tc)[tc == 111]] <- "C3"
stopifnot(!anyNA(lab))
cluster   <- factor(lab[cl])
programme <- factor(sub("[-_].*$", "", rownames(X)))

Xi <- X / 2
mu <- colMeans(Xi, na.rm = TRUE)
idx <- which(is.na(Xi), arr.ind = TRUE); Xi[idx] <- mu[idx[, 2]]
D <- dist(Xi)

NPERM <- 999
run <- function(sub, label, nested) {
  d   <- as.dist(as.matrix(D)[sub, sub])
  clu <- droplevels(cluster[sub])
  prg <- droplevels(programme[sub])
  if (nested) {
    # unique level per programme-within-cluster, so the nesting is strict
    pin <- droplevels(interaction(clu, prg, drop = TRUE, sep = ":"))
    a <- amova(d ~ clu/pin, nperm = NPERM)
  } else {
    a <- amova(d ~ clu, nperm = NPERM)
  }
  s2 <- a$varcomp$sigma2; pc <- 100 * s2 / sum(s2)
  data.frame(model = label, source = rownames(a$varcomp), sigma2 = s2, pct = pc,
             p = c(a$varcomp$P.value, NA)[seq_along(s2)], n = length(sub))
}

all   <- seq_len(nrow(X))
sub12 <- which(cluster %in% c("C1", "C2"))
res <- rbind(
  run(all,   "All 1,049: cluster / programme", TRUE),
  run(sub12, "C1 + C2 only: cluster / programme", TRUE),
  run(all,   "All 1,049: cluster only", FALSE),
  run(sub12, "C1 + C2 only: cluster only", FALSE))
res$source <- sub("^clu$", "Among clusters",
             sub("^pin$", "Among programmes within clusters",
             sub("^Error$", "Within programmes", res$source)))
res$source[grepl("cluster only", res$model) & res$source == "Within programmes"] <- "Within clusters"
print(res, digits = 4)
stopifnot(!anyNA(res$pct))
write.table(res, "amova_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

# ---- Neighbour-joining tree (Supplementary Figure S2)
tr <- ladderize(nj(D))
tr <- root(tr, outgroup = which(tr$tip.label == rownames(X)[which(cluster == "C1")[1]]),
           resolve.root = TRUE)
write.tree(tr, "nj_tree_1049.nwk")

pal <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73")
tipcol <- pal[as.character(cluster[match(tr$tip.label, rownames(X))])]
draw <- function() {
  par(family = "Helvetica", mar = c(0, 0, 0, 0), xpd = NA)
  plot(tr, type = "fan", show.tip.label = FALSE, edge.width = 0.3, edge.color = "grey35",
       no.margin = TRUE, open.angle = 8)
  tiplabels(pch = 16, col = tipcol, cex = 0.35)
  legend("bottomleft", bty = "n", pch = 16, col = pal, pt.cex = 1.1, cex = 0.62,
         legend = c(expression(italic("hypogaea") ~ "(C1)"),
                    expression(italic("fastigiata") ~ "(C2)"),
                    "Precol (C3)"))
}
mm <- 1 / 25.4
pdf("figures/FigS2.pdf", width = 183 * mm, height = 183 * mm); draw(); dev.off()
png("figures/FigS2.png", width = 183 * mm * 600, height = 183 * mm * 600, res = 600); draw(); dev.off()

writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
cat("done\n")
