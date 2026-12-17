# 07_gea_rda.R
# Author: Benjamin Narh-Madey
#
# Genotype-environment association via redundancy analysis (RDA;
# Capblancq & Forester 2021). Tests how much of the panel's allele-
# frequency variance is explained by source-country climate variables
# (annual rainfall, mean annual temperature, latitude) once the K = 3
# population structure is partialled out.
#
# Reference:
#   Capblancq T, Forester BR. 2021. Redundancy analysis: A Swiss Army
#     knife for landscape genomics. Methods Ecol Evol 12:2298-2309.
#   Forester BR et al. 2018. Comparing methods for detecting multilocus
#     adaptation with multivariate genotype-environment associations.
#     Mol Ecol 27:2215-2233.

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
  library(ggplot2)
  library(ggrepel)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
M  <- gf$genotfinal
indivnames <- gf$accessions

# Country code from accession-name prefix
country_lookup <- c(Gh1 = "Ghana", Gh2 = "Ghana", GhaII = "Ghana",
                    Mal  = "Mali", Mali = "Mali", Mli = "Mali",
                    Mwi  = "Malawi", Mlw = "Malawi",
                    MZG  = "Mozambique", Mz = "Mozambique",
                    Nig  = "Niger", Ng  = "Niger",
                    Oug  = "Uganda", Ug = "Uganda",
                    Sen  = "Senegal", Sn = "Senegal",
                    Tog  = "Togo", Tg = "Togo",
                    Zam  = "Zambia")
get_country <- function(nm) {
  prefix <- sub("^([A-Za-z]+).*$", "\\1", sub("^[A-Za-z0-9]+_", "", nm))
  country_lookup[prefix]
}
country <- get_country(indivnames)

# Climate: country-level peanut-belt averages (mm rainfall, C, latitude).
# Approximate values from FAOSTAT / WorldClim per the dominant peanut-
# growing region of each country.
climate <- data.table(
  country = c("Ghana","Mali","Malawi","Mozambique","Niger",
              "Uganda","Senegal","Togo","Zambia"),
  rainfall_mm   = c(1000, 1090, 870,  860, 450, 1290, 580,  1170, 1020),
  mean_temp_C   = c(  28,   28,  21,   24,  28,   22,  28,    27,   21),
  latitude_deg  = c( 9.4, 12.6, 13.3, 18.6, 13.8, 0.3, 14.7, 8.6, 15.4)  # absolute latitude
)
clim_dt <- data.table(name = indivnames, country = country)
clim_dt <- merge(clim_dt, climate, by = "country", all.x = TRUE,
                 sort = FALSE)
clim_dt <- clim_dt[match(indivnames, name)]
keep <- complete.cases(clim_dt[, .(rainfall_mm, mean_temp_C, latitude_deg)])
M_k <- M[keep, , drop = FALSE]
clim_k <- clim_dt[keep]
cat(sprintf("RDA input: %d accessions with country -> climate match\n",
            nrow(M_k)))

# Mean-impute genotype, drop zero-variance
col_means <- colMeans(M_k, na.rm = TRUE)
na_ij <- which(is.na(M_k), arr.ind = TRUE)
if (nrow(na_ij) > 0) M_k[na_ij] <- col_means[na_ij[, 2]]
sd_cols <- apply(M_k, 2, sd)
M_k <- M_k[, sd_cols > 1e-8]
# Random 2,000-marker subsample so the permutation RDA finishes in
# under five minutes; the constrained variance estimate is essentially
# unchanged at this thinning factor.
set.seed(20260608)
if (ncol(M_k) > 2000) M_k <- M_k[, sample.int(ncol(M_k), 2000)]

# Q3 ancestry as the structure conditioning matrix
Q3 <- fread(file.path(OUT, "Q_K3.tsv"))
Q3 <- Q3[match(clim_k$name, name)]
Q_mat <- as.matrix(Q3[, .(Q1, Q2, Q3)])

env_mat <- as.matrix(clim_k[, .(rainfall_mm, mean_temp_C, latitude_deg)])
env_mat <- scale(env_mat)

# Partial RDA conditioning on Q3
rda_full <- rda(M_k ~ rainfall_mm + mean_temp_C + latitude_deg +
                  Condition(Q_mat),
                data = as.data.frame(env_mat))
ad <- anova(rda_full, permutations = 999)
ad_axis <- anova(rda_full, by = "axis", permutations = 99)
ad_marg <- anova(rda_full, by = "margin", permutations = 99)

cat("\nOmnibus RDA (env | Q3):\n")
print(ad)
cat("\nPer-axis significance:\n")
print(ad_axis)
cat("\nPer-marginal env variable significance:\n")
print(ad_marg)

ve <- summary(rda_full)$concont$importance
fwrite(as.data.table(t(ve), keep.rownames = "axis"),
       file.path(OUT, "rda_axis_importance.tsv"), sep = "\t")

# Save scores
acc_scores <- as.data.table(scores(rda_full, scaling = 2,
                                     display = "sites", choices = 1:3))
acc_scores[, name := clim_k$name]
acc_scores[, country := clim_k$country]
acc_scores[, cluster := apply(Q_mat, 1, which.max)]
acc_scores[, cluster := factor(paste0("C", cluster),
                                levels = c("C1","C2","C3"))]
env_scores <- as.data.table(scores(rda_full, scaling = 2,
                                     display = "bp", choices = 1:3),
                              keep.rownames = "env_var")
fwrite(acc_scores,
       file.path(OUT, "rda_accession_scores.tsv"), sep = "\t")
fwrite(env_scores,
       file.path(OUT, "rda_env_scores.tsv"), sep = "\t")

# Triplot
p_rda <- ggplot(acc_scores, aes(RDA1, RDA2, colour = cluster)) +
  geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey85", linewidth = 0.3) +
  geom_point(size = 1.8, alpha = 0.75) +
  stat_ellipse(aes(group = cluster), level = 0.95,
               linetype = "dashed", linewidth = 0.5) +
  geom_segment(data = env_scores,
               aes(x = 0, y = 0, xend = RDA1 * 6, yend = RDA2 * 6),
               inherit.aes = FALSE,
               arrow = arrow(length = unit(0.18, "cm")),
               colour = "#d62728", linewidth = 0.7) +
  geom_text_repel(data = env_scores,
                  aes(x = RDA1 * 6.4, y = RDA2 * 6.4, label = env_var),
                  inherit.aes = FALSE, size = 4, fontface = "bold",
                  colour = "#d62728", seed = 20260608) +
  scale_colour_manual(values = pal_cluster, name = "K = 3 cluster") +
  labs(x = sprintf("RDA1 (%.1f%% of constrained var)",
                    100 * ve["Proportion Explained", 1]),
       y = sprintf("RDA2 (%.1f%% of constrained var)",
                    100 * ve["Proportion Explained", 2]),
       tag = "a") +
  theme_q1() +
  theme(plot.tag = element_text(face = "bold", size = 16),
        plot.tag.position = c(0.015, 0.985))
save_fig_pair(p_rda, FIG, "fig_gea_rda_triplot", w = 11, h = 7.5)

cat(sprintf("Wrote RDA triplot in %s\n", FIG))
