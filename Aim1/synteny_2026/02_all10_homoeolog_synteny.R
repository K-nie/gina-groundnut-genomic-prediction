# 02_all10_homoeolog_synteny.R
# Author: Benjamin Narh-Madey
#
# Subgenome-paired Fst comparison for all 10 homoeologous pairs of the
# allotetraploid groundnut genome (Arachis hypogaea):
#   Aradu.A01 - Araip.B01  ...  Aradu.A10 - Araip.B10
#
# The original 01_a05_b05_synteny.R only covered the A05 / B05 pair. This
# script extends the same idea (sliding-window Fst at matched relative
# positions across each homoeolog pair) to the full subgenome.
#
# Outputs:
#   fig_subgenome_fst_strip       10 paired strip plots, one per
#                                 homoeolog pair. Sliding-window 3-pop
#                                 Fst on the A arm and the B arm
#                                 overlaid by relative position.
#   fig_subgenome_fst_scatter     A vs B sliding-Fst at matched relative
#                                 bins, one panel per homoeolog pair,
#                                 with Pearson r reported on each.
#                                 Identifies which pairs show
#                                 coordinated subgenome selection.
#   fig_subgenome_hot_region_bar  Top-5% Fst window count per arm with
#                                 joint vs single-subgenome overlap.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
source(file.path(PROJ, "_common", "00_plot_theme.R"))
OUT  <- file.path(PROJ, "Aim1", "synteny_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

fst <- fread(file.path(PROJ, "Aim1", "selection_scans_2026", "fst_per_marker.tsv"))
A_chrs <- paste0("Aradu.A0", c(1:9,"10"))
B_chrs <- paste0("Araip.B0", c(1:9,"10"))
pair_levels <- sprintf("Pair %02d", 1:10)

WIN <- 1e6L; STEP <- 2e5L
sliding_fst <- function(chr_) {
  d <- fst[chr == chr_ & !is.na(Fst_3pop)]
  if (nrow(d) < 20) return(NULL)
  positions <- seq(0, max(d$pos), by = STEP)
  out <- data.table(window_start = positions,
                    window_end   = positions + WIN,
                    chr = chr_)
  out[, mid := (window_start + window_end) / 2]
  out[, n_markers := sapply(window_start, function(s)
        sum(d$pos >= s & d$pos < s + WIN))]
  out[, fst_3pop := sapply(window_start, function(s) {
        sub <- d[pos >= s & pos < s + WIN]
        if (nrow(sub) < 5) return(NA_real_)
        mean(sub$Fst_3pop, na.rm = TRUE)
      })]
  out[, fst_C1C2 := sapply(window_start, function(s) {
        sub <- d[pos >= s & pos < s + WIN]
        if (nrow(sub) < 5) return(NA_real_)
        mean(sub$Fst_C1C2, na.rm = TRUE)
      })]
  out[, arm_max := max(mid, na.rm = TRUE)]
  out[, rel_pos := mid / arm_max]
  out
}
sw_all <- rbindlist(lapply(c(A_chrs, B_chrs), sliding_fst), use.names = TRUE)
sw_all[, subgenome := ifelse(grepl("^Aradu", chr), "A subgenome", "B subgenome")]
chr_num <- function(s) sub("^.*\\.([AB])(.+)$", "\\2", s)
sw_all[, chrom_num := chr_num(chr)]
sw_all[, pair_id := pair_levels[match(chrom_num,
                                       chr_num(A_chrs))]]
sw_all[, pair_id := factor(pair_id, levels = pair_levels)]
fwrite(sw_all, file.path(OUT, "sliding_window_fst_all10_pairs.tsv"), sep = "\t")

# Genome-wide 95th-percentile threshold to define "hot" windows
hot_thr <- quantile(sw_all$fst_3pop, 0.95, na.rm = TRUE)
sw_all[, is_hot := fst_3pop >= hot_thr]
cat(sprintf("Genome-wide 95th-percentile Fst (3-pop) hot threshold: %.3f\n", hot_thr))

# ----- Fig 1: 10 paired strip plots (Fst vs Mb), A and B overlaid by relative position
strip_dt <- sw_all[!is.na(fst_3pop)]
strip_dt[, pair_id := factor(as.character(pair_id), levels = pair_levels)]
chr_thr_label <- data.table(pair_id = unique(strip_dt$pair_id),
                            hot_thr = hot_thr)
p_strip <- ggplot(strip_dt,
                  aes(rel_pos, fst_3pop, colour = subgenome)) +
  geom_line(linewidth = 0.55) +
  geom_hline(data = chr_thr_label, aes(yintercept = hot_thr),
             linetype = "dashed", colour = "grey45", linewidth = 0.35) +
  facet_wrap(~ pair_id, ncol = 5, scales = "free_y") +
  scale_colour_manual(values = c("A subgenome" = "#1f77b4",
                                  "B subgenome" = "#d62728"),
                      name = NULL) +
  scale_x_continuous(labels = scales::percent_format(accuracy = 1),
                     breaks = c(0, 0.5, 1.0)) +
  labs(x = "Relative position along arm (0 = telomere, 1 = end)",
       y = expression(F[ST] * " (3-pop, 1 Mb sliding window)"),
       title = "Sub-genome paired sliding Fst - all 10 homoeolog pairs",
       subtitle = sprintf("Dashed grey line = genome-wide 95th-percentile Fst hot threshold (Fst = %.3f). Coordinated A + B spikes flag candidate joint-selection regions.",
                          hot_thr)) +
  theme_q1() +
  theme(strip.text = element_text(face = "bold", size = 11),
        panel.spacing = unit(0.6, "lines"))
save_fig_pair(p_strip, FIG, "fig_subgenome_fst_strip", w = 16, h = 9)

# ----- Fig 2: A vs B sliding-Fst scatter per pair, with Pearson r
sw_all[, rel_bin := round(rel_pos, 2)]
sub_a <- sw_all[subgenome == "A subgenome",
                 .(pair_id, rel_bin, fst_A = fst_3pop)]
sub_b <- sw_all[subgenome == "B subgenome",
                 .(pair_id, rel_bin, fst_B = fst_3pop)]
sub_a <- sub_a[, .(fst_A = mean(fst_A, na.rm = TRUE)), by = .(pair_id, rel_bin)]
sub_b <- sub_b[, .(fst_B = mean(fst_B, na.rm = TRUE)), by = .(pair_id, rel_bin)]
sc <- merge(sub_a, sub_b, by = c("pair_id","rel_bin"))
sc <- sc[is.finite(fst_A) & is.finite(fst_B)]
safe_cor <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 3) return(NA_real_)
  cor(x[ok], y[ok])
}
cor_tbl <- sc[, .(r = safe_cor(fst_A, fst_B),
                  n_bin = .N),
              by = pair_id]
cor_tbl <- cor_tbl[!is.na(r)]
sc <- sc[pair_id %in% cor_tbl$pair_id]
sc <- merge(sc, cor_tbl, by = "pair_id")
sc[, panel_lab := sprintf("%s   r = %.2f  (n bins = %d)",
                          pair_id, r, n_bin)]
label_map <- unique(sc[, .(pair_id, panel_lab)])
panel_order <- cor_tbl[order(-r), pair_id]
sc[, panel_lab := factor(panel_lab,
                          levels = label_map[match(panel_order, pair_id),
                                              panel_lab])]
fwrite(cor_tbl[order(-r)],
       file.path(OUT, "subgenome_pairwise_fst_correlation.tsv"), sep = "\t")

p_sc <- ggplot(sc, aes(fst_A, fst_B)) +
  geom_point(size = 1.3, alpha = 0.7, colour = "#1b6ca8") +
  geom_smooth(method = "lm", se = FALSE,
              colour = "#d62728", linewidth = 0.5) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55",
              linetype = "dashed", linewidth = 0.35) +
  facet_wrap(~ panel_lab, ncol = 5, scales = "free") +
  labs(x = expression(F[ST] * " on A arm"),
       y = expression(F[ST] * " on B arm"),
       title = "Sub-genome Fst correlation at matched relative positions",
       subtitle = "Each panel = one homoeolog pair. Positive r = coordinated selection on both subgenomes; r near 0 = sub-genome-specific selection.\nLm fit (red) vs y = x (dashed grey) shows directional bias when A or B carries the stronger signal.") +
  theme_q1() +
  theme(strip.text = element_text(face = "bold", size = 10),
        panel.spacing = unit(0.6, "lines"))
save_fig_pair(p_sc, FIG, "fig_subgenome_fst_scatter_all10", w = 16, h = 9)

# ----- Fig 3: Hot-region overlap bar - per pair, what fraction of hot windows
#               appear on A only, B only, or both.
hot_by_pair <- sw_all[is_hot == TRUE,
                       .(arm = subgenome, rel_bin = round(rel_pos, 2),
                         pair_id)]
hot_overlap <- merge(hot_by_pair[arm == "A subgenome",
                                  .(A_hot = TRUE), by = .(pair_id, rel_bin)],
                     hot_by_pair[arm == "B subgenome",
                                  .(B_hot = TRUE), by = .(pair_id, rel_bin)],
                     by = c("pair_id","rel_bin"), all = TRUE)
hot_overlap[is.na(A_hot), A_hot := FALSE]
hot_overlap[is.na(B_hot), B_hot := FALSE]
hot_overlap[, status := fcase(
              A_hot &  B_hot, "Joint A + B hot",
              A_hot & !B_hot, "A only",
             !A_hot &  B_hot, "B only",
              default = "neither")]
hot_status <- hot_overlap[status != "neither",
                          .(n_bins = .N), by = .(pair_id, status)]
hot_status[, pair_id := factor(as.character(pair_id), levels = pair_levels)]
hot_status[, status := factor(status,
                              levels = c("A only","Joint A + B hot","B only"))]

p_hot <- ggplot(hot_status,
                aes(pair_id, n_bins, fill = status)) +
  geom_col(position = "stack", width = 0.75,
           colour = "grey20", linewidth = 0.15) +
  scale_fill_manual(values = c("A only"          = "#1f77b4",
                                "Joint A + B hot" = "#7f7f7f",
                                "B only"          = "#d62728"),
                    name = NULL) +
  labs(x = NULL, y = "Number of top-5% Fst sliding windows",
       title = "Hot-region overlap per homoeolog pair",
       subtitle = sprintf("Top-5%% windows defined by genome-wide Fst = %.3f. Pairs with a tall grey segment = candidate joint subgenome selection. Pairs dominated by A or B alone = subgenome-specific selection.",
                          hot_thr)) +
  theme_q1() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_fig_pair(p_hot, FIG, "fig_subgenome_hot_region_overlap", w = 12, h = 6)

cat(sprintf("Wrote 3 paired homoeolog-synteny figures in %s\n", FIG))
