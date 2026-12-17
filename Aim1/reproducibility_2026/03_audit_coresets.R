# 03_audit_coresets.R
# Author: Benjamin Narh-Madey
#
# Defend the Rami 2019 core sets (300 / 250 / 200) against the full
# 1049-accession PIL African Groundnut panel. Produces the numbers and
# figures needed to support the core-set claim in a manuscript.
#
# Diagnostics
#   A. Marker-level diversity captured
#        - markers segregating in the subset
#        - rare-allele retention (markers with full-panel MAF < 0.05)
#        - mean MAF, mean Nei's expected heterozygosity He = 2pq
#   B. Accession-level diversity
#        - observed heterozygosity per accession
#        - mean pairwise IBS distance (Manhattan / (2 * non-missing markers))
#   C. Demographic balance
#        - country composition (full vs each core)
#        - within-core composition by Subspecies / Market type / Growth habit
#   D. Genetic structure
#        - PCA on full panel, overlay core membership
#
# Outputs
#   reproducibility_2026/figures/*.png and *.pdf
#   reproducibility_2026/tables/*.tsv

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(openxlsx)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "reproducibility_2026")
FIG  <- file.path(OUT, "figures")
TAB  <- file.path(OUT, "tables")
dir.create(FIG, showWarnings = FALSE)
dir.create(TAB, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Load QC matrix
gf <- readRDS(file.path(OUT, "genotfinal.rds"))
G <- gf$genotfinal                       # 1049 x 8429, dosage {0,1,2,NA}
indivnames <- gf$accessions
markers    <- gf$markers
n_acc <- nrow(G); n_mk <- ncol(G)
cat(sprintf("genotfinal: %d accessions x %d markers\n", n_acc, n_mk))

# Load Coresets.xlsx
cs <- as.data.table(read.xlsx(file.path(PROJ, "Coresets.xlsx"),
                              sheet = "Coresets", check.names = FALSE))
setnames(cs, make.names(colnames(cs)))
set300 <- cs$name[!is.na(cs$set300) & cs$set300 == 1]
set250 <- cs$name[!is.na(cs$set250) & cs$set250 == 1]
set200 <- cs$name[!is.na(cs$set200) & cs$set200 == 1]
stopifnot(length(set300) == 300, length(set250) == 250, length(set200) == 200)

# Country metadata: prefix code -> human name
country_code <- c(Gh1 = "Ghana 1", Gh2 = "Ghana 2", Ml = "Mali",
                  Mlw = "Malawi", Mz = "Mozambique", Ng = "Nigeria",
                  Sn = "Senegal", Tg = "Togo", Ug = "Uganda",
                  Zam = "Zambia")
meta <- fread(file.path(PROJ, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name")
meta[, country := country_code[Country]]
meta <- meta[name %in% indivnames]
meta <- meta[match(indivnames, meta$name)]
cat(sprintf("metadata joined: %d / %d accessions matched\n",
            sum(!is.na(meta$country)), n_acc))

set_membership <- data.table(
  name    = indivnames,
  country = meta$country,
  in_300  = indivnames %in% set300,
  in_250  = indivnames %in% set250,
  in_200  = indivnames %in% set200
)

# --- A. Marker-level diversity ----------------------------------------------

# Allele frequency p per marker for a row subset: p = mean(dose) / 2, NAs dropped
marker_freq <- function(mat) {
  s  <- colSums(mat, na.rm = TRUE)
  n2 <- 2 * colSums(!is.na(mat))
  ifelse(n2 == 0, NA_real_, s / n2)
}

p_full <- marker_freq(G)
maf_full <- pmin(p_full, 1 - p_full)

diversity_block <- function(label, idx) {
  sub <- G[idx, , drop = FALSE]
  p_sub   <- marker_freq(sub)
  maf_sub <- pmin(p_sub, 1 - p_sub)
  seg_sub <- !is.na(maf_sub) & maf_sub > 0
  rare_full <- !is.na(maf_full) & maf_full > 0 & maf_full < 0.05
  rare_kept <- sum(rare_full & seg_sub, na.rm = TRUE)
  rare_tot  <- sum(rare_full, na.rm = TRUE)
  he_sub  <- 2 * p_sub * (1 - p_sub)
  obs_het <- rowMeans(sub == 1, na.rm = TRUE)
  data.table(
    set               = label,
    n_accessions      = nrow(sub),
    markers_segregating = sum(seg_sub, na.rm = TRUE),
    mean_maf          = mean(maf_sub, na.rm = TRUE),
    mean_He           = mean(he_sub,  na.rm = TRUE),
    rare_kept         = rare_kept,
    rare_total        = rare_tot,
    rare_kept_frac    = rare_kept / rare_tot,
    mean_obs_het      = mean(obs_het, na.rm = TRUE)
  )
}

div_summary <- rbindlist(list(
  diversity_block("full_1049", seq_len(n_acc)),
  diversity_block("set300",    indivnames %in% set300),
  diversity_block("set250",    indivnames %in% set250),
  diversity_block("set200",    indivnames %in% set200)
))
fwrite(div_summary, file.path(TAB, "diversity_summary.tsv"), sep = "\t")
print(div_summary)

# --- B. Accession-level: observed het and pairwise IBS ----------------------

obs_het_acc <- rowMeans(G == 1, na.rm = TRUE)
acc_het <- data.table(name = indivnames, obs_het = obs_het_acc,
                      set = "full_1049")
acc_het <- rbind(acc_het,
                 data.table(name = indivnames[indivnames %in% set300],
                            obs_het = obs_het_acc[indivnames %in% set300],
                            set = "set300"),
                 data.table(name = indivnames[indivnames %in% set250],
                            obs_het = obs_het_acc[indivnames %in% set250],
                            set = "set250"),
                 data.table(name = indivnames[indivnames %in% set200],
                            obs_het = obs_het_acc[indivnames %in% set200],
                            set = "set200"))
acc_het[, set := factor(set, levels = c("full_1049","set300","set250","set200"))]

# Mean pairwise IBS distance per set
# Distance(a,b) = sum_m |G[a,m] - G[b,m]| / (2 * non-missing pairs)
mean_pairwise_dist <- function(idx) {
  sub <- G[idx, , drop = FALSE]
  # Replace NA with 0 in two parallel matrices then track non-NA counts
  notNA <- !is.na(sub)
  sub0  <- sub; sub0[!notNA] <- 0
  # Sum of absolute differences via cross products is expensive; use simple loop
  # for the modest sizes (<= 300 individuals).
  n <- nrow(sub)
  if (n < 2) return(NA_real_)
  tot <- 0; npair <- 0
  for (i in seq_len(n - 1)) {
    diff <- abs(sub0[i, ] - sub0[(i+1):n, , drop = FALSE])
    pair_notna <- notNA[i, ] & notNA[(i+1):n, , drop = FALSE]
    diff[!pair_notna] <- 0
    npairs_per_row <- rowSums(pair_notna)
    row_d <- rowSums(diff) / (2 * pmax(npairs_per_row, 1))
    tot   <- tot + sum(row_d)
    npair <- npair + (n - i)
  }
  tot / npair
}

pairwise_dist_tbl <- data.table(
  set = c("full_1049","set300","set250","set200"),
  mean_pairwise_IBS_dist = c(
    mean_pairwise_dist(seq_len(n_acc)),
    mean_pairwise_dist(which(indivnames %in% set300)),
    mean_pairwise_dist(which(indivnames %in% set250)),
    mean_pairwise_dist(which(indivnames %in% set200))
  )
)
fwrite(pairwise_dist_tbl, file.path(TAB, "pairwise_distance.tsv"), sep = "\t")
print(pairwise_dist_tbl)

# --- C. Demographic balance --------------------------------------------------

country_levels <- setdiff(unique(c(country_code, meta$country)), NA)
country_tbl <- function(idx, label) {
  data.table(country = factor(meta$country[idx], levels = country_levels),
             set = label)
}
country_long <- rbindlist(list(
  country_tbl(seq_len(n_acc),                  "full_1049"),
  country_tbl(which(indivnames %in% set300),    "set300"),
  country_tbl(which(indivnames %in% set250),    "set250"),
  country_tbl(which(indivnames %in% set200),    "set200")
))
country_long[, set := factor(set, levels = c("full_1049","set300","set250","set200"))]
country_counts <- dcast(country_long, country ~ set, fun.aggregate = length,
                        drop = FALSE)
fwrite(country_counts, file.path(TAB, "country_counts.tsv"), sep = "\t")

# Within-core categorical breakdown (only present in Coresets.xlsx for the 300 set)
cs_inner <- cs[, .(name, set300, set250, set200,
                   Subspecies, Market.type, Plant.growth.habit)]
cs_long <- melt(cs_inner,
                id.vars = c("name","Subspecies","Market.type","Plant.growth.habit"),
                measure.vars = c("set300","set250","set200"),
                variable.name = "set", value.name = "in_set")
cs_long <- cs_long[in_set == 1]
cs_long[, set := factor(set, levels = c("set300","set250","set200"))]

# Counts per categorical x set, for the table dump
core_cat_counts <- rbindlist(list(
  cs_long[, .(category = "Subspecies", value = Subspecies, set)][
    , .(n = .N), keyby = .(category, value, set)],
  cs_long[, .(category = "Market.type", value = Market.type, set)][
    , .(n = .N), keyby = .(category, value, set)],
  cs_long[, .(category = "Plant.growth.habit", value = Plant.growth.habit, set)][
    , .(n = .N), keyby = .(category, value, set)]
))
fwrite(core_cat_counts, file.path(TAB, "core_category_counts.tsv"), sep = "\t")

# --- D. PCA ------------------------------------------------------------------

# Impute NA with column mean, scale, prcomp
G_imp <- G
col_means <- colMeans(G_imp, na.rm = TRUE)
na_idx <- which(is.na(G_imp), arr.ind = TRUE)
if (nrow(na_idx) > 0) {
  G_imp[na_idx] <- col_means[na_idx[, 2]]
}
# Drop zero-variance columns before scaling
col_sd <- apply(G_imp, 2, sd)
keep_cols <- col_sd > 1e-8
cat(sprintf("PCA: %d markers with non-zero variance retained\n", sum(keep_cols)))
pc <- prcomp(G_imp[, keep_cols], center = TRUE, scale. = TRUE)
varexp <- pc$sdev^2 / sum(pc$sdev^2)
pca_dt <- data.table(name = indivnames,
                     country = meta$country,
                     PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                     in_300 = indivnames %in% set300,
                     in_250 = indivnames %in% set250,
                     in_200 = indivnames %in% set200)
fwrite(pca_dt, file.path(TAB, "pca_scores.tsv"), sep = "\t")

# --- Figures -----------------------------------------------------------------

theme_clean <- theme_minimal(base_size = 11) +
  theme(panel.grid.minor = element_blank(),
        legend.position  = "right",
        strip.background = element_blank(),
        strip.text       = element_text(face = "bold"))

set_palette <- c(full_1049 = "#7f7f7f",
                 set300    = "#1b6ca8",
                 set250    = "#2ca02c",
                 set200    = "#d62728")

# Fig 1: MAF distribution overlay
maf_dt <- rbindlist(list(
  data.table(set = "full_1049", maf = maf_full),
  data.table(set = "set300",    maf = pmin(marker_freq(G[indivnames %in% set300, , drop = FALSE]),
                                           1 - marker_freq(G[indivnames %in% set300, , drop = FALSE]))),
  data.table(set = "set250",    maf = pmin(marker_freq(G[indivnames %in% set250, , drop = FALSE]),
                                           1 - marker_freq(G[indivnames %in% set250, , drop = FALSE]))),
  data.table(set = "set200",    maf = pmin(marker_freq(G[indivnames %in% set200, , drop = FALSE]),
                                           1 - marker_freq(G[indivnames %in% set200, , drop = FALSE])))
))
maf_dt[, set := factor(set, levels = c("full_1049","set300","set250","set200"))]
p1 <- ggplot(maf_dt[!is.na(maf)], aes(maf, colour = set)) +
  stat_ecdf(linewidth = 0.7) +
  scale_color_manual(values = set_palette) +
  labs(x = "Minor allele frequency", y = "Empirical CDF", colour = "Set",
       title = "MAF distribution: full panel vs nested core sets",
       subtitle = sprintf("%d markers, %d accessions", n_mk, n_acc)) +
  theme_clean
save_fig(p1, "fig1_maf_ecdf", 8, 5)

# Fig 2: PCA with core overlay
pca_dt[, core_status := factor(
  ifelse(in_200, "set200",
  ifelse(in_250, "set250",
  ifelse(in_300, "set300", "not_in_core"))),
  levels = c("not_in_core","set300","set250","set200"))]
core_palette <- c(not_in_core = "grey80",
                  set300 = "#1b6ca8", set250 = "#2ca02c", set200 = "#d62728")
core_size    <- c(not_in_core = 0.8, set300 = 1.4, set250 = 1.4, set200 = 1.8)
p2 <- ggplot(pca_dt, aes(PC1, PC2)) +
  geom_point(aes(colour = core_status, size = core_status), alpha = 0.85) +
  scale_color_manual(values = core_palette) +
  scale_size_manual(values = core_size, guide = "none") +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * varexp[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * varexp[2]),
       colour = "Core membership",
       title = "PCA of 1049 accessions, nested core sets overlaid") +
  theme_clean
save_fig(p2, "fig2_pca_core_overlay", 8, 6)

# Fig 3: Country composition (counts per set, stacked bar)
country_for_plot <- copy(country_counts)
country_for_plot <- melt(country_for_plot, id.vars = "country",
                         variable.name = "set", value.name = "n")
country_for_plot[, set := factor(set, levels = c("full_1049","set300","set250","set200"))]
p3 <- ggplot(country_for_plot[!is.na(country)],
             aes(set, n, fill = country)) +
  geom_col(position = "fill", colour = "white", linewidth = 0.2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  scale_fill_brewer(palette = "Paired") +
  labs(x = NULL, y = "Share of set", fill = "Country",
       title = "Country composition: full panel vs nested cores") +
  theme_clean
save_fig(p3, "fig3_country_composition", 8, 5)

# Fig 4: Within-core category breakdown (Subspecies, Market type, Growth habit)
cat_long <- rbindlist(list(
  cs_long[, .(category = "Subspecies",         value = Subspecies,         set)],
  cs_long[, .(category = "Market type",        value = Market.type,        set)],
  cs_long[, .(category = "Plant growth habit", value = Plant.growth.habit, set)]
))
cat_counts <- cat_long[, .(n = .N), by = .(category, value, set)]
p4 <- ggplot(cat_counts[!is.na(value)],
             aes(set, n, fill = value)) +
  geom_col(position = "fill", colour = "white", linewidth = 0.2) +
  facet_wrap(~ category, scales = "free_y") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Share of core", fill = NULL,
       title = "Within-core composition by passport category") +
  theme_clean +
  theme(legend.position = "bottom")
save_fig(p4, "fig4_core_category_composition", 9, 6)

# Fig 5: Observed het + pairwise IBS panels
p5a <- ggplot(acc_het, aes(set, obs_het, fill = set)) +
  geom_boxplot(outlier.size = 0.5, width = 0.6, alpha = 0.85) +
  scale_fill_manual(values = set_palette, guide = "none") +
  labs(x = NULL, y = "Observed heterozygosity per accession",
       title = "Observed heterozygosity") +
  theme_clean
p5b <- ggplot(pairwise_dist_tbl,
              aes(factor(set, levels = c("full_1049","set300","set250","set200")),
                  mean_pairwise_IBS_dist, fill = set)) +
  geom_col(width = 0.6) +
  scale_fill_manual(values = set_palette, guide = "none") +
  labs(x = NULL, y = "Mean pairwise IBS distance",
       title = "Mean pairwise IBS distance") +
  theme_clean
p5 <- p5a + p5b
save_fig(p5, "fig5_het_and_distance", 10, 5)

# Concise headline numbers
cat("\n--- HEADLINE NUMBERS ---\n")
print(div_summary)
print(pairwise_dist_tbl)
cat(sprintf("\nPC1 + PC2 explain %.1f%% of marker variance\n",
            100 * sum(varexp[1:2])))

cat("\nFigures written to: ", FIG, "\n")
cat("Tables  written to: ", TAB, "\n")
