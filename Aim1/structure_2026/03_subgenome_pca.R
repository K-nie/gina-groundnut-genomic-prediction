# 03_subgenome_pca.R
# Author: Benjamin Narh-Madey
#
# Sub-genome (A vs B) separate PCA on the 1,049-accession panel.
# Tetraploid peanut is allotetraploid AABB, so the A genome (Aradu) and
# the B genome (Araip) carry independent evolutionary histories. Lu et al.
# 2025 (Nat Genet pangenome) report distinct PCA patterns for the two
# sub-genomes: A reflects cultivated-vs-wild differentiation, B reflects
# regional adaptation. We test whether the K = 3 sNMF clusters partition
# differently on the two subgenomes in our African panel.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures")
save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal
indivnames <- gf$accessions
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(G), marker)]

A_idx <- which(map$chr %in% paste0("Aradu.A0", c(1:9, "10")))
B_idx <- which(map$chr %in% paste0("Araip.B0", c(1:9, "10")))
cat(sprintf("A-genome markers: %d, B-genome markers: %d\n",
            length(A_idx), length(B_idx)))

Q3 <- fread(file = file.path(OUT, "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust_map <- Q3[, .(name, dom_cluster)]
meta <- fread(file = file.path(PROJ, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name")
country_code <- c(Gh1 = "Ghana 1", Gh2 = "Ghana 2", Ml = "Mali",
                  Mlw = "Malawi", Mz = "Mozambique", Ng = "Nigeria",
                  Sn = "Senegal", Tg = "Togo", Ug = "Uganda",
                  Zam = "Zambia")
meta[, country := country_code[Country]]
meta <- meta[match(indivnames, meta$name)]

run_sub_pca <- function(idx, label) {
  M <- G[, idx]
  col_means <- colMeans(M, na.rm = TRUE)
  na_ij <- which(is.na(M), arr.ind = TRUE)
  if (nrow(na_ij) > 0) M[na_ij] <- col_means[na_ij[, 2]]
  sd_cols <- apply(M, 2, sd)
  M <- M[, sd_cols > 1e-8]
  pc <- prcomp(M, center = TRUE, scale. = TRUE)
  varexp <- pc$sdev^2 / sum(pc$sdev^2)
  dt <- data.table(name = indivnames,
                   country = meta$country,
                   dom_cluster = factor(clust_map$dom_cluster[match(indivnames, clust_map$name)]),
                   PC1 = pc$x[, 1], PC2 = pc$x[, 2], PC3 = pc$x[, 3])
  dt[, subgenome := label]
  attr(dt, "varexp") <- varexp
  dt
}

cat("computing A-genome PCA...\n")
pc_A <- run_sub_pca(A_idx, "A (Aradu)")
cat("computing B-genome PCA...\n")
pc_B <- run_sub_pca(B_idx, "B (Araip)")

pca_all <- rbind(pc_A, pc_B)
fwrite(pca_all, file.path(OUT, "subgenome_pca_scores.tsv"), sep = "\t")

va <- attr(pc_A, "varexp"); vb <- attr(pc_B, "varexp")
cat(sprintf("\nA-genome PC1+PC2: %.1f%%\nB-genome PC1+PC2: %.1f%%\n",
            100 * sum(va[1:2]), 100 * sum(vb[1:2])))

# Pearson correlation between sub-genome PC1 and PC2
cor_PC1 <- cor(pc_A$PC1, pc_B$PC1)
cor_PC2 <- cor(pc_A$PC2, pc_B$PC2)
cat(sprintf("\nCorrelation between A-genome and B-genome PC1: r = %.3f\n", cor_PC1))
cat(sprintf("Correlation between A-genome and B-genome PC2: r = %.3f\n", cor_PC2))

# Figure: side-by-side PCA coloured by sNMF cluster
plot_pca <- function(d, va_vec, title) {
  ggplot(d, aes(PC1, PC2, colour = dom_cluster)) +
    geom_point(size = 1.8, alpha = 0.8) +
    scale_colour_manual(values = c(`1` = "#1b6ca8", `2` = "#2ca02c", `3` = "#d62728"),
                        name = "sNMF cluster") +
    labs(x = sprintf("PC1 (%.1f%%)", 100 * va_vec[1]),
         y = sprintf("PC2 (%.1f%%)", 100 * va_vec[2]),
         title = title) +
    theme_minimal(base_size = 10)
}
p1 <- plot_pca(pc_A, va, "A-genome (Aradu)")
p2 <- plot_pca(pc_B, vb, "B-genome (Araip)")
p_combo <- p1 + p2 + plot_layout(guides = "collect") &
  plot_annotation(title = "Sub-genome separate PCA on the 1,049 African Groundnut panel",
                  subtitle = sprintf("A-genome PC1 vs B-genome PC1 correlation: r = %.3f", cor_PC1))
save_fig(p_combo, "fig_subgenome_pca_clusters", 11, 5)

# Sub-genome cluster-discrimination: how much variance does cluster
# explain in each subgenome?
anova_A <- summary(aov(PC1 ~ dom_cluster, data = pc_A))[[1]]
anova_B <- summary(aov(PC1 ~ dom_cluster, data = pc_B))[[1]]
ssA <- anova_A$`Sum Sq`; ssB <- anova_B$`Sum Sq`
pve_clust_A <- ssA[1] / sum(ssA); pve_clust_B <- ssB[1] / sum(ssB)
cat(sprintf("\nVariance explained by sNMF cluster on PC1: A-genome %.1f%%, B-genome %.1f%%\n",
            100 * pve_clust_A, 100 * pve_clust_B))

cat(sprintf("\nOutputs in: %s\n", OUT))
