# 05_pca_biplot.R
# Author: Benjamin Narh-Madey
#
# PCA biplot of the 1,049-accession panel coloured by K = 3 sNMF
# cluster with 95% confidence ellipses + country shape. Eigenvalue
# scree inset shows variance explained per PC.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal; indivnames <- gf$accessions

# Mean-impute + drop zero-variance
col_means <- colMeans(M, na.rm = TRUE)
na_ij <- which(is.na(M), arr.ind = TRUE)
if (nrow(na_ij) > 0) M[na_ij] <- col_means[na_ij[, 2]]
sd_cols <- apply(M, 2, sd)
M <- M[, sd_cols > 1e-8]
cat(sprintf("PCA input: %d acc × %d markers\n", nrow(M), ncol(M)))

pc <- prcomp(M, center = TRUE, scale. = TRUE)
varexp <- pc$sdev^2 / sum(pc$sdev^2)

# Cluster + country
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

pca_dt <- data.table(name = indivnames,
                     cluster = factor(paste0("C", clust),
                                      levels = c("C1","C2","C3")),
                     country = meta$country,
                     PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                     PC3 = pc$x[, 3], PC4 = pc$x[, 4])
fwrite(pca_dt, file.path(OUT, "pca_full_scores.tsv"), sep = "\t")

# Fig 1: PC1 vs PC2 with cluster ellipses, country shape
pal_country <- c(Ghana="#1f77b4", Mali="#2ca02c", Malawi="#7fbf7b",
                 Mozambique="#fdae6b", Niger="#d62728", Senegal="#9467bd",
                 Togo="#e377c2", Uganda="#8c564b", Zambia="#7f7f7f")
shp <- c(Ghana=15, Mali=16, Malawi=17, Mozambique=18, Niger=15,
         Senegal=16, Togo=17, Uganda=18, Zambia=15)

p_main <- ggplot(pca_dt, aes(PC1, PC2)) +
  stat_ellipse(aes(colour = cluster, fill = cluster),
               geom = "polygon", level = 0.95, alpha = 0.12,
               linewidth = 0.8) +
  geom_point(aes(colour = cluster, shape = country), size = 2.0, alpha = 0.8) +
  scale_colour_manual(values = pal_cluster, name = "K = 3 sNMF cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  scale_shape_manual(values = shp, name = "Country") +
  guides(colour = guide_legend(override.aes = list(size = 4, shape = 16)),
         shape  = guide_legend(override.aes = list(size = 3))) +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * varexp[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * varexp[2]),
       tag = "a") +
  theme_q1() +
  theme(plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0.015, 0.985))

# Scree inset
scree_dt <- data.table(PC = seq_along(varexp)[1:10],
                       var = varexp[1:10])
p_scree <- ggplot(scree_dt, aes(factor(PC), var * 100)) +
  geom_col(fill = "#1f77b4", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", var * 100)), vjust = -0.5,
            size = 3.2) +
  labs(x = "PC", y = "% var.") +
  theme_q1(base = 10)

# Main PCA biplot (no inset scree - the user prefers it on its own panel)
save_fig_pair(p_main, FIG, "fig_pca_biplot_K3_clusters", w = 11, h = 8)

# Standalone scree plot (separated from the biplot so it can be read at
# full size + placed wherever the manuscript wants it).
p_scree_standalone <- ggplot(scree_dt, aes(factor(PC), var * 100)) +
  geom_col(fill = "#1f77b4", width = 0.7) +
  geom_text(aes(label = sprintf("%.1f", var * 100)), vjust = -0.5,
            size = 4.0, fontface = "bold") +
  labs(x = "Principal component", y = "% variance explained") +
  theme_q1()
save_fig_pair(p_scree_standalone, FIG, "fig_pca_eigenvalue_scree",
              w = 9, h = 5.5)

# Fig 2: PC1 × PC2 + PC3 × PC4 panels
pa <- ggplot(pca_dt, aes(PC1, PC2, colour = cluster)) +
  stat_ellipse(aes(fill = cluster), geom = "polygon",
               level = 0.95, alpha = 0.12, linewidth = 0.6) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = pal_cluster, name = "Cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * varexp[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * varexp[2])) +
  theme_q1(base = 11)

pb <- ggplot(pca_dt, aes(PC3, PC4, colour = cluster)) +
  stat_ellipse(aes(fill = cluster), geom = "polygon",
               level = 0.95, alpha = 0.12, linewidth = 0.6) +
  geom_point(size = 1.8, alpha = 0.8) +
  scale_colour_manual(values = pal_cluster, name = "Cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = sprintf("PC3 (%.1f%%)", 100 * varexp[3]),
       y = sprintf("PC4 (%.1f%%)", 100 * varexp[4])) +
  theme_q1(base = 11)

p2 <- (pa + pb) + plot_layout(guides = "collect") +
  plot_annotation(title = "PCA panels — PC1×PC2 and PC3×PC4 with K = 3 cluster ellipses",
                  subtitle = "PC1–PC2 carry the main subspecies × region signal; PC3–PC4 capture residual within-cluster structure.",
                  theme = theme(plot.title    = element_text(face = "bold", size = 15),
                                plot.subtitle = element_text(size = 12, colour = "grey25")))
save_fig_pair(p2, FIG, "fig_pca_PC1_PC2_PC3_PC4", w = 13, h = 6)

cat(sprintf("Wrote 2 paired PCA biplot figures in %s\n", FIG))
