# 01_two_env_gxe.R
# Author: Benjamin Narh-Madey
#
# Reviewer-appropriate G x E summary for a 2-environment design (seasons S1, S2).
# Replaces AMMI and GGE biplots, which are degenerate with only 2 environments
# (the interaction matrix is rank 1; IPC2 is undefined).
#
# SC and LC use disjoint genotype sets, so the valid genotype x season contrast
# is WITHIN a cycle: LC genotypes across S1_LC vs S2_LC, SC across S1_SC vs S2_SC.
# For each (cycle, trait) present in BOTH seasons we report:
#   - n genotypes shared across the two seasons
#   - between-season genetic correlation of genotype BLUEs (Pearson r_g proxy)
#     -> the core 2-environment G x E statistic (r_g ~ 1 = no GxE)
#   - Spearman rank correlation (crossover of rankings)
#   - season main-effect shift (mean S2 - mean S1)
# Traits measured in only one season (seed/pod weight, in S2 only) have NO
# across-season replication -> GxE is not estimable; these are listed explicitly.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "phenotype_met_2026", "gxe_two_env_2026")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

b <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
b[, season := sub("_.*$", "", env)]
b[, cycle  := sub("^S[12]_", "", env)]

res <- list(); not_estimable <- list()
for (cyc in c("SC","LC")) {
  for (tr in sort(unique(b[cycle==cyc]$trait))) {
    d <- b[cycle==cyc & trait==tr]
    seasons <- sort(unique(d$season))
    if (length(seasons) < 2) {
      not_estimable[[length(not_estimable)+1L]] <-
        data.table(cycle=cyc, trait=tr, seasons_present=paste(seasons,collapse=","))
      next
    }
    w <- dcast(d, accession_canonical ~ season, value.var = "BLUE",
               fun.aggregate = mean)
    w <- w[!is.na(S1) & !is.na(S2)]
    if (nrow(w) < 10) next
    rg <- cor(w$S1, w$S2, method="pearson")
    rho <- cor(w$S1, w$S2, method="spearman")
    res[[length(res)+1L]] <- data.table(
      cycle=cyc, trait=tr, n_shared=nrow(w),
      r_g=round(rg,3), spearman=round(rho,3),
      mean_S1=round(mean(w$S1),3), mean_S2=round(mean(w$S2),3),
      season_shift=round(mean(w$S2)-mean(w$S1),3),
      gxe_flag=ifelse(rg<0.5,"substantial GxE",
               ifelse(rg<0.8,"moderate GxE","minor GxE")))
    p <- ggplot(w, aes(S1,S2)) + geom_point(alpha=.6, size=1.6) +
      geom_abline(slope=1, intercept=0, linetype="dashed", colour="grey50") +
      geom_smooth(method="lm", se=FALSE, colour="#1f77b4", linewidth=.6) +
      labs(title=sprintf("%s %s: S1 vs S2 genotype BLUEs (r_g = %.2f, n = %d)",
                         cyc, tr, rg, nrow(w)),
           x="S1 BLUE", y="S2 BLUE") + theme_minimal(base_size=11)
    ggsave(file.path(OUT, sprintf("scatter_%s_%s.png", cyc, tr)), p,
           width=5, height=4.5, dpi=150)
  }
}
res_dt <- rbindlist(res)[order(cycle, trait)]
fwrite(res_dt, file.path(OUT, "two_env_genetic_correlation.tsv"), sep="\t")
ne_dt <- rbindlist(not_estimable)
fwrite(ne_dt, file.path(OUT, "gxe_not_estimable_single_season.tsv"), sep="\t")
cat("=== between-season genetic correlations (GxE summary) ===\n"); print(res_dt)
cat("\n=== traits with only one season (GxE NOT estimable) ===\n"); print(ne_dt)
cat("\nDONE two-env GxE\n")
