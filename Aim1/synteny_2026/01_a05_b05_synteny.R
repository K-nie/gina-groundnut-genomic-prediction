# 01_a05_b05_synteny.R
# Author: Benjamin Narh-Madey
#
# Joint-vs-independent selection on the homeologous A05 / B05 arms:
#
# - Fst hot region on Aradu.A05 90-110 Mb (selection_scans_2026) sits in
#   the Pa_SS_A05 + qLLS_A05_mid + Pa_BR_A05 QTL cluster.
# - The B05 homeolog spans Araip.B05 broadly. If the selection pressure
#   acts on both subgenomes jointly, the syntenic B05 region should also
#   show top-percentile Fst. If selection is sub-genome-specific, only
#   one of A05 / B05 will be enriched.
#
# Without a sub-genome synteny map, we use a coarser proxy: compare
# Fst sliding-window means across the full A05 vs full B05 arms, and
# specifically the literature-defined seed-weight intervals on each.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "synteny_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

save_fig <- function(p, name, w, h) {
  ggsave(file.path(FIG, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(FIG, paste0(name, ".pdf")), p, width = w, height = h)
}

fst <- fread(file.path(PROJ, "Aim1", "selection_scans_2026", "fst_per_marker.tsv"))
A05 <- fst[chr == "Aradu.A05" & !is.na(Fst_3pop)]
B05 <- fst[chr == "Araip.B05" & !is.na(Fst_3pop)]
cat(sprintf("A05 markers: %d (max pos %.1f Mb)\n",
            nrow(A05), max(A05$pos) / 1e6))
cat(sprintf("B05 markers: %d (max pos %.1f Mb)\n",
            nrow(B05), max(B05$pos) / 1e6))

# Sliding window Fst (1 Mb window, 200 kb step)
WIN <- 1e6L; STEP <- 2e5L
sliding_fst <- function(d, label) {
  positions <- seq(0, max(d$pos), by = STEP)
  out <- data.table(window_start = positions,
                    window_end = positions + WIN,
                    chr = label)
  out[, mid := (window_start + window_end) / 2]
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
  out[, n_markers := sapply(window_start, function(s) {
    sum(d$pos >= s & d$pos < s + WIN)
  })]
  out
}
sw_A05 <- sliding_fst(A05, "Aradu.A05")
sw_B05 <- sliding_fst(B05, "Araip.B05")
sw_combined <- rbind(sw_A05, sw_B05)
fwrite(sw_combined, file.path(OUT, "sliding_window_fst_A05_B05.tsv"), sep = "\t")

# Correlation between A05 sliding window means and B05 sliding window means
# Compare at proportional position (since A05 and B05 differ in length)
A05_max <- max(A05$pos); B05_max <- max(B05$pos)
sw_A05[, rel_pos := mid / A05_max]
sw_B05[, rel_pos := mid / B05_max]
# Match by 5% relative-position bins
match_dt <- merge(sw_A05[, .(rel_bin = round(rel_pos, 2), fst_A05 = fst_3pop)],
                  sw_B05[, .(rel_bin = round(rel_pos, 2), fst_B05 = fst_3pop)],
                  by = "rel_bin", allow.cartesian = TRUE)
match_dt <- match_dt[, .(fst_A05 = mean(fst_A05, na.rm = TRUE),
                          fst_B05 = mean(fst_B05, na.rm = TRUE)),
                     by = rel_bin]
match_dt <- match_dt[!is.na(fst_A05) & !is.na(fst_B05)]

cor_AB <- cor(match_dt$fst_A05, match_dt$fst_B05)
cat(sprintf("\nA05 vs B05 sliding-window Fst correlation: r = %.3f (over %d bins)\n",
            cor_AB, nrow(match_dt)))
fwrite(match_dt, file.path(OUT, "A05_vs_B05_rel_position_match.tsv"), sep = "\t")

# Quantile-threshold count: how many of the top 5% windows on each arm overlap?
A05_thr <- quantile(sw_A05$fst_3pop, 0.95, na.rm = TRUE)
B05_thr <- quantile(sw_B05$fst_3pop, 0.95, na.rm = TRUE)
A05_hot <- sw_A05[fst_3pop >= A05_thr]
B05_hot <- sw_B05[fst_3pop >= B05_thr]
cat(sprintf("\nA05 top-5%% Fst windows: %d, B05 top-5%%: %d\n",
            nrow(A05_hot), nrow(B05_hot)))

# Specifically the seed-weight QTL intervals
A05_pa_ss <- sw_A05[mid >= 92e6 & mid <= 112e6, mean(fst_3pop, na.rm = TRUE)]
B05_pa_ss <- sw_B05[mid >= 115e6 & mid <= 140e6, mean(fst_3pop, na.rm = TRUE)]
cat(sprintf("\nMean Fst in Pa_SS_A05 interval (92-112 Mb): %.3f\n", A05_pa_ss))
cat(sprintf("Mean Fst in Pa_SS_B05 interval (115-140 Mb): %.3f\n", B05_pa_ss))
cat(sprintf("Genome-wide mean Fst (anchored): %.3f\n",
            fst[grepl("^(Aradu|Araip)", chr), mean(Fst_3pop, na.rm = TRUE)]))

# Bootstrap test: is the joint Pa_SS region elevation a coincidence?
set.seed(20260604)
B <- 1000
bg <- fst[grepl("^(Aradu|Araip)", chr) & !is.na(Fst_3pop), Fst_3pop]
n_A05 <- sum(sw_A05$mid >= 92e6 & sw_A05$mid <= 112e6 & !is.na(sw_A05$fst_3pop))
n_B05 <- sum(sw_B05$mid >= 115e6 & sw_B05$mid <= 140e6 & !is.na(sw_B05$fst_3pop))
boot_A05 <- replicate(B, mean(sample(bg, n_A05)))
boot_B05 <- replicate(B, mean(sample(bg, n_B05)))
p_A05 <- mean(boot_A05 >= A05_pa_ss)
p_B05 <- mean(boot_B05 >= B05_pa_ss)
cat(sprintf("\nEmpirical p for A05 elevation = %.4f\n", p_A05))
cat(sprintf("Empirical p for B05 elevation = %.4f\n", p_B05))

joint_summary <- data.table(
  region = c("Pa_SS_A05 (92-112 Mb)", "Pa_SS_B05 (115-140 Mb)", "genome-wide"),
  mean_Fst = c(A05_pa_ss, B05_pa_ss,
               fst[grepl("^(Aradu|Araip)", chr), mean(Fst_3pop, na.rm = TRUE)]),
  bootstrap_p = c(p_A05, p_B05, NA)
)
fwrite(joint_summary, file.path(OUT, "joint_selection_summary.tsv"), sep = "\t")
print(joint_summary)

# Figure: A05 vs B05 sliding Fst on relative position
p1 <- ggplot(sw_combined[!is.na(fst_3pop)],
             aes(mid / 1e6, fst_3pop, colour = chr)) +
  geom_line(linewidth = 0.6) +
  scale_colour_manual(values = c(Aradu.A05 = "#1b6ca8", Araip.B05 = "#d62728")) +
  geom_hline(yintercept = quantile(sw_combined$fst_3pop, 0.95, na.rm = TRUE),
             linetype = "dashed", colour = "grey50") +
  labs(x = "Position (Mb)", y = expression(F[ST]~"(3-pop, 1 Mb sliding window)"),
       colour = NULL,
       title = "Aradu.A05 vs Araip.B05 sliding-window F_ST",
       subtitle = sprintf("Pa_SS_A05 (92-112 Mb) mean F_ST = %.3f; Pa_SS_B05 (115-140 Mb) mean F_ST = %.3f",
                          A05_pa_ss, B05_pa_ss)) +
  theme_minimal(base_size = 11)
save_fig(p1, "fig_A05_vs_B05_sliding_Fst", 10, 5)

# Correlation scatter
p2 <- ggplot(match_dt, aes(fst_A05, fst_B05)) +
  geom_point(size = 2, alpha = 0.7, colour = "#1b6ca8") +
  geom_smooth(method = "lm", se = FALSE, colour = "#d62728") +
  labs(x = expression(F[ST]~"on Aradu.A05 (1 Mb window)"),
       y = expression(F[ST]~"on Araip.B05 (1 Mb window)"),
       title = sprintf("A05 / B05 sliding-window F_ST at matched relative positions (r = %.2f)",
                       cor_AB)) +
  theme_minimal(base_size = 11)
save_fig(p2, "fig_A05_B05_scatter", 7, 5)

cat(sprintf("\nOutputs in: %s\n", OUT))
