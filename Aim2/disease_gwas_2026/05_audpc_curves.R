# 05_audpc_curves.R
# Author: Benjamin Narh-Madey
#
# Disease progression / AUDPC curves for the disease GWAS panel. Replaces
# the heritability heatmap with curve-based summaries that show the actual
# disease progression the AUDPC was integrated over (Shaner-Finney 1977,
# Madden 2007).
#
# Outputs:
#   fig_audpc_curves_per_disease     Six panels (3 diseases x SV / INC),
#                                    cluster mean +/- SE progression across
#                                    F / S / E timepoints. Separates SV
#                                    (severity 1-5) from INC (incidence %)
#                                    onto their own y-axes.
#   fig_audpc_spaghetti              Per-accession spaghetti progression
#                                    curves with cluster-mean overlay; one
#                                    panel per disease x cycle. Communicates
#                                    the spread that drives the AUDPC
#                                    distribution and the heritability point
#                                    estimate.
#   fig_audpc_distribution           AUDPC distribution per cluster x cycle
#                                    drawn as smoothed density curves
#                                    (replaces the AUDPC histogram /
#                                    heritability heatmap as the AUDPC
#                                    "headline" panel).

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "disease_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

# Plot-level disease scores
dat <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "long_disease.tsv"))
dat[, value := suppressWarnings(as.numeric(value))]
dat <- dat[!is.na(value) & !is.na(treatment) & treatment != ""]
dat[, env := paste(season, cycle, sep = "_")]
dat[, disease := ifelse(grepl("^ELS", trait), "ELS",
                 ifelse(grepl("^LLS", trait), "LLS", "RS"))]
dat[, metric := ifelse(grepl("_SV$", trait), "SV", "INC")]
dat[, timept := fcase(grepl("F_", trait), "F",
                      grepl("S_", trait), "S",
                      grepl("E_", trait), "E")]
dat[, timept := factor(timept, levels = c("F","S","E"),
                       labels = c("First flowering","Mid-season","Harvest"))]

bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust_map <- Q3[, .(geno_name = name, dom_cluster)]
dat <- merge(dat, bridge[, .(cycle, treatment = T_code, geno_name)],
             by = c("cycle","treatment"))
dat <- merge(dat, clust_map, by = "geno_name", all.x = TRUE)
dat[, cluster_lbl := factor(paste0("C", dom_cluster),
                            levels = c("C1","C2","C3"))]
dat[, env := factor(env, levels = c("S1_SC","S1_LC","S2_SC","S2_LC"))]

# ----- Fig 1: cluster mean curves, SV and INC laid out as separate columns
prog <- dat[!is.na(cluster_lbl),
            .(mean_score = mean(value, na.rm = TRUE),
              se_score   = sd(value, na.rm = TRUE) / sqrt(.N),
              n_plots    = .N),
            by = .(env, disease, metric, timept, cluster_lbl)]
prog[, disease := factor(disease, levels = c("ELS","LLS","RS"),
                          labels = c("Early leaf spot",
                                     "Late leaf spot",
                                     "Rust"))]
prog[, metric_lab := factor(metric,
                             levels = c("SV","INC"),
                             labels = c("Severity (1-5 scale)",
                                        "Incidence (%)"))]

p1 <- ggplot(prog, aes(timept, mean_score,
                       colour = cluster_lbl, group = cluster_lbl)) +
  geom_ribbon(aes(ymin = mean_score - se_score,
                  ymax = mean_score + se_score,
                  fill = cluster_lbl, colour = NULL),
              alpha = 0.18) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.6) +
  facet_grid(disease ~ metric_lab + env, scales = "free_y") +
  scale_colour_manual(values = pal_cluster, name = "sNMF cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = "Scoring time", y = "Disease score",
       title = "Disease progression curves per K = 3 sNMF cluster",
       subtitle = "Area under each curve is the AUDPC that feeds the disease-trait BLUEs.\nLeft block (SV) = severity 1-5; right block (INC) = incidence %.",
       caption = "Plot-level means +/- 1 SE. ELS = early leaf spot; LLS = late leaf spot; RS = rust.") +
  theme_q1() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0,
                                    face = "bold", size = 12),
        axis.text.x  = element_text(angle = 30, hjust = 1, size = 9))
save_fig_pair(p1, FIG, "fig_audpc_curves_per_disease", w = 16, h = 10)

# ----- Fig 2: spaghetti curves per accession + cluster mean overlay
# Focus on LLS_SV which has the cleanest signal.
ind <- dat[disease == "LLS" & metric == "SV" & !is.na(cluster_lbl),
           .(mean_score = mean(value, na.rm = TRUE)),
           by = .(env, geno_name, cluster_lbl, timept)]
ind <- ind[!is.na(mean_score)]
ind_summary <- ind[, .(mean_score = mean(mean_score, na.rm = TRUE),
                       se_score   = sd(mean_score, na.rm = TRUE) /
                                    sqrt(.N)),
                   by = .(env, cluster_lbl, timept)]
p2 <- ggplot() +
  geom_line(data = ind,
            aes(timept, mean_score,
                group = paste(geno_name, env),
                colour = cluster_lbl),
            alpha = 0.22, linewidth = 0.3) +
  geom_line(data = ind_summary,
            aes(timept, mean_score, group = cluster_lbl,
                colour = cluster_lbl),
            linewidth = 1.6) +
  geom_point(data = ind_summary,
             aes(timept, mean_score, colour = cluster_lbl),
             size = 3) +
  facet_wrap(~ env, ncol = 4, scales = "free_y") +
  scale_colour_manual(values = pal_cluster, name = "sNMF cluster") +
  labs(x = "Scoring time", y = "LLS severity (1-5)",
       title = "Per-accession LLS severity progression with cluster-mean overlay",
       subtitle = "Faint lines = each accession's mean trajectory; thick lines = cluster mean. Spread between accessions drives the AUDPC distribution and the Cullis H^2 estimate.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_audpc_spaghetti_LLS_SV", w = 16, h = 6)

# ----- Fig 3: AUDPC distribution as smoothed density curves
# AUDPC per (accession x env x disease x metric) using trapezoidal rule
audpc_dt <- dat[!is.na(cluster_lbl),
                .(timept_n = c(0, 1, 2),
                  score    = c(mean(value[timept == "First flowering"], na.rm = TRUE),
                               mean(value[timept == "Mid-season"],      na.rm = TRUE),
                               mean(value[timept == "Harvest"],         na.rm = TRUE))),
                by = .(env, disease, metric, geno_name, cluster_lbl)]
audpc_summary <- audpc_dt[, .(audpc = sum(diff(timept_n) *
                                          (head(score, -1) + tail(score, -1)) / 2,
                                          na.rm = TRUE)),
                          by = .(env, disease, metric, geno_name, cluster_lbl)]
audpc_summary[, disease := factor(disease, levels = c("ELS","LLS","RS"),
                                   labels = c("Early leaf spot",
                                              "Late leaf spot",
                                              "Rust"))]
audpc_summary[, metric_lab := factor(metric,
                                      levels = c("SV","INC"),
                                      labels = c("Severity AUDPC",
                                                 "Incidence AUDPC"))]
audpc_summary <- audpc_summary[is.finite(audpc)]

p3 <- ggplot(audpc_summary,
             aes(audpc, colour = cluster_lbl, fill = cluster_lbl)) +
  geom_density(alpha = 0.22, linewidth = 0.9) +
  facet_grid(disease ~ metric_lab + env, scales = "free") +
  scale_colour_manual(values = pal_cluster, name = "sNMF cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = "AUDPC (trapezoidal rule across F/S/E)",
       y = "Density",
       title = "AUDPC distribution per disease, metric, environment, and cluster",
       subtitle = "Curves replace AUDPC histograms; offset between cluster densities is the cluster-mean effect that survives the alpha-lattice model.") +
  theme_q1() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0,
                                    face = "bold", size = 12),
        axis.text.x  = element_text(size = 9))
save_fig_pair(p3, FIG, "fig_audpc_distribution_curves", w = 16, h = 10)

# Remove the old heritability heatmap so the curve story is the headline.
old_heatmap <- file.path(FIG, c("fig_disease_heritability_heatmap.png",
                                "fig_disease_heritability_heatmap.pdf"))
removed <- file.remove(old_heatmap[file.exists(old_heatmap)])
cat(sprintf("Removed %d old heritability-heatmap file(s) so the curve replaces it.\n",
            sum(removed, na.rm = TRUE)))

# Replace it with a curve-based H^2 figure: one curve per (disease x metric)
# across the four envs, error bars from Cullis SE.
her <- fread(file.path(OUT, "disease_heritability.tsv"))
her[, cycle := substr(env, 4, 5)]
her[, season := substr(env, 1, 2)]
her[, env_lab := factor(env, levels = c("S1_SC","S1_LC","S2_SC","S2_LC"))]
her[, disease_metric := paste(disease, metric, sep = "_")]
p_h <- ggplot(her, aes(env_lab, H2_cullis,
                       group = disease_metric, colour = disease_metric)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.8) +
  geom_text(aes(label = sprintf("%.2f", H2_cullis)),
            vjust = -0.7, size = 3.0) +
  scale_y_continuous(limits = c(0, 1)) +
  scale_colour_brewer(palette = "Dark2", name = "Disease x metric") +
  labs(x = "Environment (season_cycle)", y = "Cullis H^2",
       title = "Disease-trait heritability across environments",
       subtitle = "One curve per disease x metric; replaces the H^2 heatmap. ELS = early leaf spot, LLS = late leaf spot, RS = rust.") +
  theme_q1()
save_fig_pair(p_h, FIG, "fig_disease_heritability_curves", w = 11, h = 6)

cat(sprintf("Wrote 4 paired AUDPC / heritability curve figures in %s\n", FIG))
