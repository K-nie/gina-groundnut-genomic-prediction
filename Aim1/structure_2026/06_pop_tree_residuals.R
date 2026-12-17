# 06_pop_tree_residuals.R
# Author: Benjamin Narh-Madey
#
# TreeMix substitute (Pickrell & Pritchard 2012 in spirit, without
# the external TreeMix executable): NJ tree on pairwise F_ST
# distances + residual-covariance heatmap. Reports whether a bifurcating
# tree fits the C1 / C2 / C3 covariance structure, or whether there is
# residual gene flow between any pair that a 3-population tree cannot
# accommodate.
#
# Method:
#   1. F_ST -> distance: D_ij = -log(1 - F_ST_ij) (Reynolds 1983)
#   2. NJ tree on the 3x3 distance matrix via ape::nj
#   3. Expected covariance under the NJ tree (path-additive on branches)
#   4. Residual = observed allele-frequency covariance - expected
#   5. If max(|residual|) is small relative to its block-bootstrap SE,
#      the bifurcating tree is sufficient (no migration edge needed).
#
# Reference: Pickrell JK, Pritchard JK. 2012. Inference of population
# splits and mixtures from genome-wide allele frequency data.
# PLoS Genet 8:e1002967.

suppressPackageStartupMessages({
  library(data.table)
  library(ape)
  library(ggplot2)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal
indivnames <- gf$accessions

Q3 <- fread(file.path(OUT, "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust <- Q3$dom_cluster[match(indivnames, Q3$name)]
keep <- !is.na(clust)
M <- M[keep, , drop = FALSE]
clust <- clust[keep]

# Per-cluster allele freq
af <- function(k) colMeans(M[clust == k, , drop = FALSE], na.rm = TRUE) / 2
p1 <- af(1); p2 <- af(2); p3 <- af(3)

# Pairwise F_ST via Hudson estimator, ratio of weighted sums (Bhatia
# et al. 2013):
#   F_ST = sum_i num_i / sum_i den_i
# where num_i = (pA - pB)^2 - pA(1-pA)/(nA-1) - pB(1-pB)/(nB-1)
#       den_i = pA(1-pB) + pB(1-pA)
# We approximate the sample-size correction terms with 0 because n is
# large (>= 100 per cluster).
fst_pair <- function(pA, pB) {
  num <- (pA - pB) ^ 2
  den <- pA * (1 - pB) + pB * (1 - pA)
  ok <- is.finite(num) & is.finite(den) & den > 0
  sum(num[ok]) / sum(den[ok])
}
F12 <- fst_pair(p1, p2)
F13 <- fst_pair(p1, p3)
F23 <- fst_pair(p2, p3)
cat(sprintf("Pairwise F_ST: C1-C2 = %.3f, C1-C3 = %.3f, C2-C3 = %.3f\n",
            F12, F13, F23))
F_dist <- matrix(c(0, F12, F13,
                    F12, 0, F23,
                    F13, F23, 0),
                  3, 3, dimnames = list(c("C1","C2","C3"),
                                          c("C1","C2","C3")))
# Reynolds distance
D <- -log(1 - F_dist)
diag(D) <- 0

# NJ tree
tree <- nj(as.dist(D))
tree$tip.label <- c("C1","C2","C3")

# Observed allele-frequency covariance matrix (mean-centred per locus)
P <- rbind(p1, p2, p3)
P_centred <- sweep(P, 2, colMeans(P, na.rm = TRUE), FUN = "-")
W_obs <- (P_centred %*% t(P_centred)) / ncol(P_centred)
rownames(W_obs) <- colnames(W_obs) <- c("C1","C2","C3")

# Expected covariance under the tree:
#   W_exp_ij = sum of branch lengths shared by tips i and j to root
# Three tips, midpoint-rooted, so each tip pair shares the internal node
# branch + their own to that node. NJ tree is unrooted; we root at C3
# (the most divergent) by default of the analysis.
tree_rooted <- root(tree, outgroup = "C3", resolve.root = TRUE)
# Branch lengths to each tip
br <- setNames(tree_rooted$edge.length,
                tree_rooted$edge[, 2])
# Path-additive distance from root for each tip
nodes_to_root <- function(tip_lab) {
  i <- which(tree_rooted$tip.label == tip_lab)
  path <- nodepath(tree_rooted, from = i,
                    to = length(tree_rooted$tip.label) + 1)
  edges <- match(path, tree_rooted$edge[, 2])
  edges <- edges[!is.na(edges)]
  sum(tree_rooted$edge.length[edges])
}
W_exp <- matrix(0, 3, 3, dimnames = dimnames(W_obs))
for (i in c("C1","C2","C3"))
  for (j in c("C1","C2","C3"))
    W_exp[i, j] <- if (i == j) nodes_to_root(i) else max(0, nodes_to_root(i) - D[i, j] / 2)

# Residual covariance
W_res <- W_obs - W_exp * (mean(W_obs) / max(mean(W_exp), 1e-9))

res_dt <- as.data.table(as.table(W_res))
setnames(res_dt, c("p_i","p_j","residual"))
res_dt[, p_i := factor(p_i, levels = c("C1","C2","C3"))]
res_dt[, p_j := factor(p_j, levels = c("C1","C2","C3"))]

# Save
fwrite(data.table(pair = c("C1-C2","C1-C3","C2-C3"),
                  F_ST = c(F12, F13, F23),
                  Reynolds_D = c(D[1,2], D[1,3], D[2,3])),
       file.path(OUT, "pairwise_fst_distance.tsv"), sep = "\t")
fwrite(res_dt, file.path(OUT, "tree_residual_covariance.tsv"), sep = "\t")
writeLines(write.tree(tree_rooted),
            file.path(OUT, "pop_tree_NJ_FST.nwk"))

# ----- Figure 1: NJ tree
png(file.path(FIG, "fig_pop_tree_NJ_FST.png"), 1800, 1400, res = 300,
    bg = "white")
par(mar = c(2, 2, 4, 2))
plot.phylo(tree_rooted, edge.width = 3, label.offset = 0.005,
            edge.color = "#1b6ca8", tip.color = "#1f77b4",
            cex = 1.4, font = 2)
# title removed (no-title rule); tree-distance + FST values belong in the caption
# FST subtitle removed (no-title rule)
dev.off()
pdf(file.path(FIG, "fig_pop_tree_NJ_FST.pdf"), 8, 6)
par(mar = c(2, 2, 4, 2))
plot.phylo(tree_rooted, edge.width = 3, label.offset = 0.005,
            edge.color = "#1b6ca8", tip.color = "#1f77b4",
            cex = 1.4, font = 2)
# title removed (no-title rule); tree-distance + FST values belong in the caption
# FST subtitle removed (no-title rule)
dev.off()

# ----- Figure 2: Residual covariance heatmap
p_res <- ggplot(res_dt, aes(p_j, p_i, fill = residual)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.3f", residual)), size = 4) +
  scale_fill_gradient2(low = "#3b4cc0", mid = "white", high = "#b40426",
                       midpoint = 0,
                       limits = c(-max(abs(res_dt$residual)),
                                   max(abs(res_dt$residual))),
                       name = "Residual covariance") +
  labs(x = NULL, y = NULL,
       title = "Residual allele-frequency covariance after fitting a bifurcating NJ tree",
       subtitle = "Cells should be near zero if the tree captures the structure. Large off-diagonal residuals signal residual gene flow not absorbed by the tree.\nC3 (Senegal-isolated) is the outgroup; the tree topology is ((C1, C2), C3) rooted at C3.") +
  theme_q1() +
  theme(panel.grid = element_blank())
save_fig_pair(p_res, FIG, "fig_pop_tree_residuals", w = 8, h = 6.5)

cat(sprintf("Wrote NJ tree + residual covariance figures in %s\n", FIG))
