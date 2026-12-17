# 04_progression_curves.R
# Author: Benjamin Narh-Madey
#
# Disease progression curves over F (first flowering), S (mid), E (end)
# timepoints — the canonical AUDPC visualisation (Shaner-Finney 1977 /
# Madden 2007).
#
# Replaces the AUDPC-summary histograms with the progression curves
# that produced them.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "disease_gwas_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

# Plot-level disease scores from phenotype_met_2026
dat <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "long_disease.tsv"))
dat[, value := suppressWarnings(as.numeric(value))]
dat <- dat[!is.na(value) & !is.na(treatment) & treatment != ""]
dat[, env := paste(season, cycle, sep = "_")]
dat[, disease := ifelse(grepl("^ELS", trait), "ELS",
                 ifelse(grepl("^LLS", trait), "LLS", "RS"))]
dat[, metric := ifelse(grepl("_SV$", trait), "SV", "INC")]
dat[, timept := substr(trait, regexpr("[FSE](?=_)", trait, perl = TRUE),
                       regexpr("[FSE](?=_)", trait, perl = TRUE))]
# Simpler: pull the timepoint letter from the trait code
dat[, timept := fcase(grepl("F_", trait), "F",
                      grepl("S_", trait), "S",
                      grepl("E_", trait), "E")]
dat[, timept := factor(timept, levels = c("F","S","E"),
                       labels = c("First flowering","Mid-season","Harvest"))]

# Bring in K=3 cluster via geno_name bridge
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

# Fig 1: mean disease progression per cluster (one panel per disease × metric)
prog <- dat[!is.na(cluster_lbl),
            .(mean_score = mean(value, na.rm = TRUE),
              se_score   = sd(value, na.rm = TRUE) / sqrt(.N),
              n_plots    = .N),
            by = .(env, disease, metric, timept, cluster_lbl)]
prog[, env := factor(env, levels = c("S1_SC","S1_LC","S2_SC","S2_LC"))]
prog[, disease_metric := paste(disease, metric, sep = " — ")]

p1 <- ggplot(prog, aes(timept, mean_score, colour = cluster_lbl, group = cluster_lbl)) +
  geom_ribbon(aes(ymin = mean_score - se_score,
                  ymax = mean_score + se_score,
                  fill = cluster_lbl, colour = NULL),
              alpha = 0.18) +
  geom_line(linewidth = 1.0) +
  geom_point(size = 2.6) +
  facet_grid(disease_metric ~ env, scales = "free_y") +
  scale_colour_manual(values = pal_cluster, name = "sNMF cluster") +
  scale_fill_manual(values = pal_cluster, guide = "none") +
  labs(x = "Scoring time", y = "Mean score (severity 1–5; incidence %)",
       title = "Disease progression curves per K = 3 sNMF cluster",
       subtitle = "Area under each curve = AUDPC. Shaded ribbon = ± 1 SE around the mean across plots.",
       caption = "ELS = early leaf spot; LLS = late leaf spot; RS = rust; SV = severity score (1–5), INC = incidence %.") +
  theme_q1() +
  theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig_pair(p1, FIG, "fig_disease_progression_by_cluster", w = 14, h = 12)

# Fig 2: top tolerant vs top susceptible per (cycle, disease) for LLS_SV
focus <- dat[disease == "LLS" & metric == "SV"]
top_tol <- focus[, .(mean_end = mean(value[timept == "Harvest"], na.rm = TRUE)),
                 by = .(cycle, treatment, geno_name)]
ranked <- top_tol[!is.na(mean_end)][order(mean_end), head(.SD, 3), by = cycle]
ranked2 <- top_tol[!is.na(mean_end)][order(-mean_end), head(.SD, 3), by = cycle]
ranked[, role := "Most tolerant (low end-score)"]
ranked2[, role := "Most susceptible (high end-score)"]
sel <- rbind(ranked, ranked2)
sel_focus <- focus[paste(cycle, treatment) %in%
                     paste(sel$cycle, sel$treatment)]
sel_focus <- merge(sel_focus,
                   sel[, .(cycle, treatment, role, geno_name)],
                   by = c("cycle","treatment","geno_name"))
sel_prog <- sel_focus[, .(mean_score = mean(value, na.rm = TRUE)),
                      by = .(cycle, geno_name, role, env, timept)]

p2 <- ggplot(sel_prog,
             aes(timept, mean_score, colour = role,
                 group = paste(cycle, geno_name, env))) +
  geom_line(linewidth = 0.7, alpha = 0.85) +
  geom_point(size = 2) +
  facet_grid(cycle ~ env, scales = "free_y") +
  scale_colour_manual(values = c("Most tolerant (low end-score)" = "#1b6ca8",
                                  "Most susceptible (high end-score)" = "#d62728"),
                       name = NULL) +
  labs(x = "Scoring time", y = "LLS severity (1–5)",
       title = "Late-leaf-spot disease progression: most tolerant vs most susceptible",
       subtitle = "Three top tolerant + three top susceptible accessions per cycle, by end-of-season severity.\nLower trajectory = better field tolerance.") +
  theme_q1()
save_fig_pair(p2, FIG, "fig_disease_progression_tolerant_vs_susceptible", w = 12, h = 8)

cat(sprintf("Wrote 2 paired progression curves in %s\n", FIG))
