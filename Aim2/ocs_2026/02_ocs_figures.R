# 02_ocs_figures.R
# Author: Benjamin Narh-Madey
#
# Canonical optimal-contribution-selection figures, matched to the
# visual conventions of Meuwissen 1997 (J Anim Sci), Akdemir-Sanchez
# 2016 (Front Genet), Woolliams 2015 (J Anim Breed Genet) and Cole
# 2015 (J Dairy Sci).
#
# Figures produced:
#   fig_ocs_pareto_frontier      Gain-vs-inbreeding Pareto curve, dense
#                                lambda sweep, with labelled operating
#                                points at recommended Delta_F targets.
#   fig_ocs_contribution_rank    One bar per contributing parent, sorted
#                                by contribution, coloured by sNMF
#                                cluster (C1 / C2), one panel per
#                                Delta_F target. The standard "what
#                                does OCS actually recommend" plot.
#   fig_ocs_cluster_shares       Stacked bars: % contribution from each
#                                cluster across the Delta_F sweep.
#                                Shows how relaxing the inbreeding cap
#                                concentrates contributions.
#   fig_ocs_top_crosses          Heatmap of c_i x c_j (recommended
#                                mating frequency) at the working
#                                Delta_F = 0.10 target, restricted to
#                                contributing parents, ordered by
#                                cluster then contribution.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim2", "ocs_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

sweep_obj <- readRDS(file.path(OUT, "ocs_sweep.rds"))
sweep_dt  <- sweep_obj$sweep_dt
contrib_mat <- sweep_obj$contrib_mat
candidates  <- sweep_obj$candidates
clusters    <- sweep_obj$clusters
gebv        <- sweep_obj$GEBV

# Recover the contribution tables at the labelled operating points
DF_targets <- c(0.45, 0.30, 0.20, 0.10, 0.05)
contrib_dt <- rbindlist(lapply(DF_targets, function(DF) {
  fp <- file.path(OUT, sprintf("ocs_contributions_DeltaF_%.3f.tsv", DF))
  if (!file.exists(fp)) return(NULL)
  d <- fread(fp)
  d[, DF_label := sprintf("Delta_F = %.2f  (n = %d parents)",
                          DF, nrow(d))]
  d
}))
contrib_dt[, cluster_lab := paste0("C", cluster)]

# ----- Fig 1: Pareto frontier (gain vs realised ΔF) -----
# Restrict to monotonic-front part for cleaner visual (Pareto-efficient)
sw <- sweep_dt[order(inbreeding)]
sw[, dom := FALSE]
running_max <- -Inf
for (i in seq_len(nrow(sw))) {
  if (sw$gain[i] > running_max) {
    sw$dom[i] <- TRUE
    running_max <- sw$gain[i]
  }
}
front <- sw[dom == TRUE]

# Locate operating points used for the contribution tables
op_pts <- rbindlist(lapply(DF_targets, function(DF) {
  i <- which.min(abs(sweep_dt$inbreeding - DF))
  sweep_dt[i, ][, target_DeltaF := DF]
}))
op_pts[, label := sprintf("Delta_F = %.2f\ngain = %.2f\nn = %d",
                          target_DeltaF, gain, n_contributing)]

p_front <- ggplot(sweep_dt, aes(inbreeding, gain)) +
  geom_point(colour = "grey75", size = 1.4, alpha = 0.8) +
  geom_line(data = front, colour = "#1b6ca8", linewidth = 1.0) +
  geom_point(data = op_pts, aes(inbreeding, gain),
             colour = "#d62728", size = 4.2) +
  geom_text_repel(data = op_pts, aes(inbreeding, gain, label = label),
                  size = 3.4, nudge_x = 0.015, nudge_y = -0.15,
                  segment.size = 0.3, seed = 20260608,
                  force = 6, box.padding = 0.6) +
  scale_x_continuous(breaks = pretty_breaks(6)) +
  labs(x = expression("Realised inbreeding rate  " * Delta * F == frac(1, 2) * c * minute * G * c),
       y = "Expected genetic gain  c'g  (standardised GEBV index)",
       title = "OCS Pareto frontier - genetic gain vs inbreeding rate",
       subtitle = sprintf("Lagrangian lambda-sweep, %d operating points. Grey = all (gain, Delta_F) points; blue = efficient frontier; red = labelled operating points.",
                          nrow(sweep_dt)),
       caption = "Candidate pool: 272 C1+C2 phenotyped accessions. Inbreeding cap (1/2) c'Gc <= Delta_F after Meuwissen 1997 (J Anim Sci).") +
  theme_q1()
save_fig_pair(p_front, FIG, "fig_ocs_pareto_frontier", w = 11, h = 7)

# ----- Fig 2: Contribution rank chart, faceted by ΔF -----
contrib_dt[, geno_short := sub("^[A-Za-z0-9]+_", "", geno_name)]
contrib_dt[, geno_short := substr(geno_short, 1, 22)]
contrib_dt[, DF_label := factor(DF_label,
                                 levels = sort(unique(DF_label)))]
# Order genotypes within each ΔF panel by descending contribution
contrib_dt[, geno_rank := rank(-contribution, ties.method = "first"),
           by = DF_label]
contrib_dt[, geno_plot := factor(geno_short,
                                  levels = unique(geno_short[order(geno_rank, DF_label)]))]

p_rank <- ggplot(contrib_dt, aes(reorder(geno_short, contribution),
                                  contribution, fill = cluster_lab)) +
  geom_col(width = 0.78, colour = "grey20", linewidth = 0.2) +
  geom_text(aes(label = sprintf("%.0f%%", 100 * contribution)),
            hjust = -0.18, size = 3.3, colour = "grey20") +
  coord_flip() +
  facet_wrap(~ DF_label, scales = "free", ncol = 2) +
  scale_fill_manual(values = pal_cluster, name = "sNMF cluster") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Recommended parental contribution (c_i)",
       title = "OCS - recommended parental contributions across inbreeding caps",
       subtitle = "One bar per contributing parent, ordered by contribution. Numbers label c_i as a percentage of the next-generation gene pool.\nAs Delta_F tightens, contributions spread across more parents and the top-1 share shrinks (Meuwissen 1997 / Woolliams 2015).",
       caption = "Cluster C1 = East-African Hypogaea; C2 = West/South African Fastigiata. Working OCS recommendation is Delta_F = 0.10.") +
  theme_q1() +
  theme(axis.text.y    = element_text(size = 9),
        strip.text     = element_text(face = "bold", size = 12),
        panel.spacing  = unit(1.0, "lines"),
        legend.position = "bottom")
save_fig_pair(p_rank, FIG, "fig_ocs_contribution_rank", w = 13, h = 11)

# ----- Fig 3: Cluster share across the ΔF sweep -----
# For each lambda in the sweep, get the cluster share = sum of contributions
# from cluster k.
share_dt <- rbindlist(lapply(seq_along(sweep_obj$sweep_dt$lambda), function(i) {
  c_vec <- contrib_mat[, i]
  s1 <- sum(c_vec[clusters == 1])
  s2 <- sum(c_vec[clusters == 2])
  data.table(inbreeding = sweep_dt$inbreeding[i],
             gain       = sweep_dt$gain[i],
             C1 = s1, C2 = s2)
}))
share_long <- melt(share_dt, id.vars = c("inbreeding","gain"),
                   variable.name = "cluster", value.name = "share")

p_share <- ggplot(share_long, aes(inbreeding, share, fill = cluster)) +
  geom_area(alpha = 0.85, colour = "white", linewidth = 0.2) +
  geom_vline(xintercept = op_pts$inbreeding, linetype = "dashed",
             colour = "grey30", linewidth = 0.35) +
  geom_text(data = op_pts,
            aes(x = inbreeding, y = 1.04,
                label = sprintf("Delta_F=%.2f", target_DeltaF)),
            inherit.aes = FALSE, size = 3.0, colour = "grey25", angle = 0,
            vjust = 0) +
  scale_fill_manual(values = pal_cluster, name = "sNMF cluster") +
  scale_y_continuous(labels = percent_format(accuracy = 1),
                     limits = c(0, 1.08), expand = c(0, 0)) +
  labs(x = expression("Realised inbreeding rate  " * Delta * F),
       y = "Share of total contribution",
       title = "OCS - cluster contribution share across the inbreeding sweep",
       subtitle = "Tighter inbreeding caps draw more parents in from C2 (the larger pool); the highest-GEBV cluster (C1) dominates only when Delta_F is permissive.\nVertical dashed lines = labelled operating points used in the contribution-rank chart.") +
  theme_q1()
save_fig_pair(p_share, FIG, "fig_ocs_cluster_shares", w = 11, h = 6)

# ----- Fig 4: Top cross matrix at ΔF = 0.10 (working operating point) -----
DF_work <- 0.10
idx_work <- which.min(abs(sweep_dt$inbreeding - DF_work))
c_work <- contrib_mat[, idx_work]
keep <- which(c_work > 1e-4)
c_keep <- c_work[keep]
geno_keep <- candidates[keep]
clust_keep <- clusters[keep]
gebv_keep  <- gebv[keep]

# Recommended cross frequency f_ij = 2 c_i c_j  (i != j), or c_i^2 (i = j; selfing)
f_mat <- outer(c_keep, c_keep) * 2
diag(f_mat) <- (c_keep) ^ 2
rownames(f_mat) <- substr(sub("^[A-Za-z0-9]+_", "", geno_keep), 1, 22)
colnames(f_mat) <- rownames(f_mat)

# Order rows/cols by cluster then by contribution
ord <- order(clust_keep, -c_keep)
f_mat <- f_mat[ord, ord]
clust_ord <- clust_keep[ord]
geno_ord  <- rownames(f_mat)

# Suppress within-cluster (heterotic-test result favoured C1 x C2 crosses)
# but keep them visible in grey; cross-cluster cells highlighted.
mat_dt <- as.data.table(as.table(f_mat))
setnames(mat_dt, c("parent_i","parent_j","f_ij"))
mat_dt[, parent_i := factor(parent_i, levels = geno_ord)]
mat_dt[, parent_j := factor(parent_j, levels = geno_ord)]
mat_dt[, ci := clust_ord[match(parent_i, geno_ord)]]
mat_dt[, cj := clust_ord[match(parent_j, geno_ord)]]
mat_dt[, type := fifelse(ci == cj, "Within-cluster", "Cross-cluster (heterotic)")]

p_cross <- ggplot(mat_dt[f_ij > 1e-6],
                  aes(parent_i, parent_j, fill = f_ij)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = sprintf("%.1f", 100 * f_ij)),
            size = 2.6, colour = "grey15") +
  scale_fill_gradientn(colours = c("#fff5eb","#fdae6b","#d94801","#7f2704"),
                       labels = percent_format(accuracy = 0.1),
                       name = "Cross frequency  f_ij = 2 c_i c_j") +
  facet_wrap(~ type, ncol = 2, scales = "free") +
  labs(x = NULL, y = NULL,
       title = sprintf("OCS recommended cross matrix at Delta_F = %.2f", DF_work),
       subtitle = "Cell values are the share of next-generation matings between each parent pair under random mating from the OCS-optimal contributions.\nCross-cluster cells are the heterotic recommendations (C1 x C2 won the heterotic-test); within-cluster cells are kept for completeness.") +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        axis.text.y = element_text(size = 9),
        strip.text  = element_text(face = "bold", size = 12),
        panel.grid  = element_blank())
save_fig_pair(p_cross, FIG, "fig_ocs_top_crosses", w = 14, h = 8)

cat(sprintf("Wrote 4 paired OCS figures in %s\n", FIG))
