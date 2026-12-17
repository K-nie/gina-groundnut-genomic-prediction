# AMOVA (subspecies cluster / programme) and neighbour-joining tree for the GINA collection.
# Run from this folder:  Rscript 01_amova_nj.R
suppressPackageStartupMessages({library(pegas); library(ape); library(ggtree); library(ggplot2)})
set.seed(20261215)
g  <- readRDS("../reproducibility_2026/genotfinal.rds")
X  <- g$genotfinal                       # 1,049 x 8,429, coded 0/1/2
Q  <- read.delim("../structure_2026/Q_K3.tsv", check.names = FALSE)
stopifnot(identical(Q$name, rownames(X)))
cl <- c("Q1","Q2","Q3")[max.col(as.matrix(Q[, c("Q1","Q2","Q3")]), ties.method = "first")]
print(table(cl))
# map Q columns to the manuscript cluster labels by size: C1 hypogaea 293, C2 fastigiata 645, C3 Precol 111
lab <- c(Q1 = NA, Q2 = NA, Q3 = NA); tc <- table(cl)
lab[names(tc)[tc == 293]] <- "C1"; lab[names(tc)[tc == 645]] <- "C2"; lab[names(tc)[tc == 111]] <- "C3"
stopifnot(!anyNA(lab)); cluster <- factor(lab[cl])
programme <- factor(sub("[-_].*$", "", rownames(X)))
# mean-impute missing calls, scale to allele frequency (0, 0.5, 1)
Xi <- X / 2
mu <- colMeans(Xi, na.rm = TRUE)
idx <- which(is.na(Xi), arr.ind = TRUE); Xi[idx] <- mu[idx[, 2]]
D  <- dist(Xi)                           # Euclidean distance between accessions
NPERM <- 999
run <- function(f, sub, label) {
  d <- as.dist(as.matrix(D)[sub, sub]); clu <- droplevels(cluster[sub]); prg <- droplevels(programme[sub])
  a <- if (f == "nested") amova(d ~ clu/prg, nperm = NPERM) else if (f == "clu") amova(d ~ clu, nperm = NPERM) else amova(d ~ prg, nperm = NPERM)
  s2 <- a$varcomp$sigma2; pc <- 100 * s2 / sum(s2)
  data.frame(model = label, source = rownames(a$varcomp), sigma2 = s2, pct = pc,
             p = c(a$varcomp$P.value, NA)[seq_along(s2)], n = length(sub))
}
all <- seq_len(nrow(X)); sub12 <- which(cluster %in% c("C1","C2"))
res <- rbind(
  run("nested", all,   "All 1,049: cluster / programme"),
  run("nested", sub12, "C1 + C2 only: cluster / programme"),
  run("prg",    all,   "All 1,049: programme only"))
res$source <- sub("^clu$", "Among clusters", sub("^prg$", "Among programmes (within clusters)", sub("^Error$", "Within programmes", res$source)))
res$source[res$model == "All 1,049: programme only" & res$source == "Among programmes (within clusters)"] <- "Among programmes"
print(res, digits = 4)
write.table(res, "amova_results.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(accession = rownames(X), cluster, programme), "accession_cluster_programme.tsv",
            sep = "\t", quote = FALSE, row.names = FALSE)

# Neighbour-joining tree (Supplementary Figure S2)
tr <- nj(D); tr <- ladderize(tr)
tr <- root(tr, outgroup = which(tr$tip.label == rownames(X)[which(cluster == "C1")[1]]), resolve.root = TRUE)
write.tree(tr, "nj_tree_1049.nwk")
meta <- data.frame(label = rownames(X), Cluster = cluster, Programme = programme)
pal  <- c(C1 = "#E69F00", C2 = "#0072B2", C3 = "#009E73")
p <- ggtree(tr, layout = "circular", linewidth = 0.15) %<+% meta +
  geom_tippoint(aes(colour = Cluster), size = 0.35) +
  scale_colour_manual(values = pal, labels = c(C1 = "hypogaea (C1)", C2 = "fastigiata (C2)", C3 = "Precol (C3)"), name = NULL) +
  theme(legend.position = "bottom", text = element_text(family = "Helvetica", size = 7),
        legend.text = element_text(size = 7)) +
  guides(colour = guide_legend(override.aes = list(size = 2)))
pm <- data.frame(Programme = meta$Programme, row.names = meta$label)
p2 <- gheatmap(p, pm, offset = 0.02, width = 0.06, colnames = FALSE, color = NA) +
  scale_fill_manual(values = c(Gh1="#1b9e77",Gh2="#66c2a5",Ml="#d95f02",Mlw="#fc8d62",Mz="#7570b3",
                               Ng="#8da0cb",Sn="#e7298a",Tg="#e78ac3",Ug="#66a61e",Zam="#a6d854"), name = "Programme") +
  theme(legend.position = "bottom", legend.box = "vertical")
ggsave("figures/FigS2.pdf", p2, width = 183, height = 200, units = "mm")
ggsave("figures/FigS2.png", p2, width = 183, height = 200, units = "mm", dpi = 300)
writeLines(capture.output(sessionInfo()), "sessionInfo.txt")
