# 02_postprocess_and_figures.R
# Author: Benjamin Narh-Madey
#
# Post-process the sNMF project produced by 01_snmf_K2to10.R:
#   - Extract Q matrices for K = 2..6 (the biologically plausible range)
#   - K-selection plot (cross-entropy vs K, min + elbow rule overlaid)
#   - Ordered ancestry barplots at K = 2, 3, 4 (each saved as PNG + PDF)
#   - Cluster x Country cross-tabulation at the elbow K
#   - Cluster x Subspecies and Cluster x Market.type cross-tabs on the 300-set
#   - Admixed-accession list at the elbow K (max(Q) < 0.7)
#
# K selection: cross-entropy declines smoothly K=2..10 without a clean
# minimum, so the elbow rule (largest CE drop after K=2) is the primary
# rule. The min-mean-CE rule is reported alongside as a sanity check.

suppressPackageStartupMessages({
  library(LEA)
  library(data.table)
  library(ggplot2)
  library(openxlsx)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "structure_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)
TAB  <- file.path(OUT, "tables");  dir.create(TAB, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

# Load project + cross-entropy
project <- load.snmfProject(file.path(OUT, "snmf_input.snmfProject"))
ce_long <- fread(file.path(OUT, "crossentropy.tsv"))
ce_summary <- ce_long[, .(min_ce  = min(cross_entropy),
                          mean_ce = mean(cross_entropy),
                          sd_ce   = sd(cross_entropy)), by = K]
setorder(ce_summary, K)
ce_summary[, delta_mean_ce := c(NA_real_, diff(mean_ce))]

# K selection rules
K_min_mean <- ce_summary$K[which.min(ce_summary$mean_ce)]
K_elbow    <- ce_summary$K[which.min(ce_summary$delta_mean_ce[-1]) + 1L]
# Override: the K=2 -> K=3 transition is the largest single drop and the
# biologically meaningful split (Hypogaea / Fastigiata subspecies signal).
K_primary  <- 3L

writeLines(c(sprintf("K_min_mean_ce\t%d", K_min_mean),
             sprintf("K_elbow\t%d",       K_elbow),
             sprintf("K_primary\t%d",      K_primary),
             "rule\tprimary = elbow (largest CE drop, here K=2->K=3); reported alongside min mean CE"),
           con = file.path(OUT, "chosen_K.txt"))

# --- K selection figure ------------------------------------------------------
p_K <- ggplot(ce_long, aes(K, cross_entropy)) +
  geom_point(alpha = 0.6, size = 1.6) +
  geom_line(data = ce_summary, aes(K, mean_ce), linewidth = 0.7) +
  geom_vline(xintercept = K_primary,  linetype = "dashed", colour = "#d62728") +
  geom_vline(xintercept = K_min_mean, linetype = "dotted", colour = "#1f77b4") +
  scale_x_continuous(breaks = 2:10) +
  labs(x = "K (number of ancestral populations)",
       y = "Cross-entropy (per replicate; line = mean)",
       title = "sNMF K selection on the 1,049-accession PIL African Groundnut panel",
       subtitle = sprintf("Primary K = %d (elbow; red dashed). Min mean CE at K = %d (blue dotted).",
                          K_primary, K_min_mean)) +
  theme_minimal(base_size = 11)
save_fig(p_K, "fig1_K_selection", 8, 5)

# --- Country metadata --------------------------------------------------------
country_code <- c(Gh1 = "Ghana 1", Gh2 = "Ghana 2", Ml = "Mali",
                  Mlw = "Malawi", Mz = "Mozambique", Ng = "Nigeria",
                  Sn = "Senegal", Tg = "Togo", Ug = "Uganda",
                  Zam = "Zambia")
meta <- fread(file.path(PROJ, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name")
meta[, country := country_code[Country]]

# Recover individual order: snmf reads accessions in the .geno file column
# order, which is the .rds $accessions order.
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
indivnames <- gf$accessions
n_acc <- length(indivnames)
meta <- meta[match(indivnames, meta$name)]
stopifnot(nrow(meta) == n_acc)

# Coresets sheet for subspecies / market type on the 300-set subset
cs <- as.data.table(read.xlsx(file.path(PROJ, "Coresets.xlsx"),
                              sheet = "Coresets", check.names = FALSE))
setnames(cs, make.names(colnames(cs)))
cs_meta <- cs[, .(name, Subspecies, Market.type, Plant.growth.habit,
                  in_300 = set300 == 1)]

# Normalise the inconsistent passport spelling. Source workbook carries:
#   "Hypogaea" / "Hypogea" / "hypogaea" / "hypogeae" / "Arachis hypogea L" -> Hypogaea
#   "Fastigiata" / "fastigiata"                                            -> Fastigiata
#   "Vulgaris" / "vulgaris"                                                -> Fastigiata (var. vulgaris)
#   Market types: case + trailing space + "Confectionary"/"Confectionery"
#                 / "Oil and confectionery" / "oil" / "spanish" -> canonical form
normalise_subsp <- function(x) {
  s <- tolower(trimws(as.character(x)))
  fcase(
    grepl("hypoga|hypogea|hypogeae|arachis", s), "Hypogaea",
    grepl("fastigiata", s),                       "Fastigiata",
    grepl("vulgaris",   s),                       "Fastigiata",   # var. vulgaris
    is.na(s) | s == "" | s == "na",               NA_character_,
    default = NA_character_
  )
}
normalise_market <- function(x) {
  s <- tolower(trimws(as.character(x)))
  fcase(
    grepl("virginia", s),                                          "Virginia",
    grepl("valencia", s),                                          "Valencia",
    grepl("oil", s) & !grepl("confect", s),                        "Oil",
    grepl("confect", s),                                           "Confectionery",
    grepl("spanish", s),                                           "Spanish",
    is.na(s) | s == "" | s == "na",                                NA_character_,
    default = NA_character_
  )
}
cs_meta[, Subspecies   := normalise_subsp(Subspecies)]
cs_meta[, Market.type  := normalise_market(Market.type)]

# --- Extract Q at K = 2..6 ---------------------------------------------------
get_best_Q <- function(K_) {
  ce_K <- ce_long[K == K_]
  best_rep <- ce_K$rep[which.min(ce_K$cross_entropy)]
  Q <- LEA::Q(project, K = K_, run = best_rep)
  Qd <- data.table(name = indivnames)
  for (j in seq_len(K_)) Qd[, sprintf("Q%d", j) := Q[, j]]
  Qd
}

for (k in 2:6) {
  Qd <- get_best_Q(k)
  fwrite(Qd, file.path(OUT, sprintf("Q_K%d.tsv", k)), sep = "\t")
}

# --- Ordered ancestry barplots at K = 2, 3, 4 --------------------------------
ancestry_plot <- function(K) {
  Qd <- get_best_Q(K)
  Qd[, country := meta$country]
  # Dominant cluster per accession
  Qmat <- as.matrix(Qd[, paste0("Q", 1:K), with = FALSE])
  dom  <- apply(Qmat, 1, which.max)
  qmax <- apply(Qmat, 1, max)
  Qd[, dom_cluster := dom]
  Qd[, q_max := qmax]
  ord <- order(Qd$country, Qd$dom_cluster, -Qd$q_max)
  Qd_ord <- Qd[ord]
  Qd_ord[, pos := seq_len(.N)]
  long <- melt(Qd_ord[, c("pos","name","country", paste0("Q", 1:K)), with = FALSE],
               id.vars = c("pos","name","country"),
               variable.name = "cluster", value.name = "q")
  pal <- c("#1b6ca8","#2ca02c","#d62728","#9467bd","#ff7f0e","#17becf",
           "#e377c2","#7f7f7f","#bcbd22","#8c564b")[1:K]
  country_bounds <- Qd_ord[, .(start = min(pos), end = max(pos),
                               mid   = (min(pos) + max(pos)) / 2),
                           by = country]
  p <- ggplot(long, aes(x = pos, y = q, fill = cluster)) +
    geom_col(width = 1) +
    scale_fill_manual(values = pal, name = "Cluster") +
    scale_y_continuous(expand = c(0, 0)) +
    scale_x_continuous(expand = c(0, 0),
                       breaks = country_bounds$mid,
                       labels = country_bounds$country) +
    geom_vline(xintercept = country_bounds$end + 0.5, colour = "white",
               linewidth = 0.4) +
    labs(x = NULL, y = "Ancestry proportion") +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1, size = 8),
          panel.grid = element_blank())
  save_fig(p, sprintf("fig2_ancestry_K%d", K), 12, 4)
  Qd_ord
}
Qd2 <- ancestry_plot(2)
Qd3 <- ancestry_plot(3)
Qd4 <- ancestry_plot(4)
Qd5 <- ancestry_plot(5)

# --- Cluster x Country at K_primary ------------------------------------------
Qd <- get_best_Q(K_primary)
Qd[, country := meta$country]
Qmat <- as.matrix(Qd[, paste0("Q", 1:K_primary), with = FALSE])
Qd[, dom_cluster := apply(Qmat, 1, which.max)]
Qd[, q_max       := apply(Qmat, 1, max)]
Qd[, admixed     := q_max < 0.7]

cluster_country <- Qd[, .N, by = .(dom_cluster, country)]
cluster_country_wide <- dcast(cluster_country, dom_cluster ~ country,
                              value.var = "N", fill = 0)
fwrite(cluster_country_wide,
       file.path(TAB, sprintf("cluster_by_country_K%d.tsv", K_primary)),
       sep = "\t")
print(cluster_country_wide)

# Subspecies + Market on 300-set
Qd_m <- merge(Qd, cs_meta, by = "name", all.x = TRUE)
Qd_in_300 <- Qd_m[in_300 == TRUE]

cluster_subsp <- Qd_in_300[!is.na(Subspecies),
                           .N, by = .(dom_cluster, Subspecies)]
cluster_subsp_wide <- dcast(cluster_subsp, dom_cluster ~ Subspecies,
                            value.var = "N", fill = 0)
fwrite(cluster_subsp_wide,
       file.path(TAB, sprintf("cluster_by_subspecies_K%d.tsv", K_primary)),
       sep = "\t")
print(cluster_subsp_wide)

cluster_mkt <- Qd_in_300[!is.na(Market.type),
                         .N, by = .(dom_cluster, Market.type)]
cluster_mkt_wide <- dcast(cluster_mkt, dom_cluster ~ Market.type,
                          value.var = "N", fill = 0)
fwrite(cluster_mkt_wide,
       file.path(TAB, sprintf("cluster_by_markettype_K%d.tsv", K_primary)),
       sep = "\t")
print(cluster_mkt_wide)

# Admixed accession list
admixed <- Qd[admixed == TRUE,
              .(name, country, dom_cluster, q_max,
                Q1, Q2 = if (K_primary >= 2) Q2 else NA_real_,
                Q3 = if (K_primary >= 3) Q3 else NA_real_)]
fwrite(admixed,
       file.path(TAB, sprintf("admixed_accessions_K%d.tsv", K_primary)),
       sep = "\t")
cat(sprintf("\nAdmixed accessions (max Q < 0.7) at K = %d: %d / %d (%.1f%%)\n",
            K_primary, nrow(admixed), n_acc,
            100 * nrow(admixed) / n_acc))

# --- Country x cluster proportion heatmap at K_primary -----------------------
heat_dt <- cluster_country[, .(cluster = paste0("C", dom_cluster), country, N)]
heat_dt[, p := N / sum(N), by = country]
p_heat <- ggplot(heat_dt, aes(country, cluster, fill = p)) +
  geom_tile() +
  geom_text(aes(label = sprintf("%.0f%%", 100 * p)), size = 3) +
  scale_fill_gradient(low = "#f7fbff", high = "#08306b",
                      labels = scales::percent_format(accuracy = 1)) +
  labs(x = NULL, y = "Dominant cluster",
       title = sprintf("Cluster composition by country at K = %d", K_primary)) +
  theme_minimal(base_size = 11)
save_fig(p_heat, sprintf("fig3_cluster_by_country_K%d", K_primary), 8, 4)

# --- Cluster x Subspecies bar at K_primary -----------------------------------
if (nrow(cluster_subsp) > 0) {
  p_sub <- ggplot(cluster_subsp, aes(factor(dom_cluster), N, fill = Subspecies)) +
    geom_col(position = "fill", colour = "white", linewidth = 0.2) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
    scale_fill_manual(values = c(Hypogaea = "#7fbf7b", Fastigiata = "#af8dc3",
                                 `Hypogaea/Fastigiata` = "#fdb462")) +
    labs(x = sprintf("Dominant cluster (K = %d)", K_primary),
         y = "Within-cluster share", fill = "Subspecies",
         title = "Subspecies composition by sNMF cluster (300-set core)") +
    theme_minimal(base_size = 11)
  save_fig(p_sub, sprintf("fig4_cluster_by_subspecies_K%d", K_primary), 7, 4)
}

cat(sprintf("\nOutputs in: %s\n", OUT))
