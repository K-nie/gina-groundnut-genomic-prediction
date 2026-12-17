# 01_ocs_optimization.R
# Author: Benjamin Narh-Madey
#
# Optimal contribution selection (Meuwissen 1997) with inbreeding-rate cap.
# Selects parent contributions for the next generation to maximise expected
# genetic gain subject to a constraint on inbreeding rate.
#
# Formulation (Meuwissen 1997, Woolliams 2015):
#   Maximise   c' g
#   Subject to (1/2) c' G c <= Delta_F            (inbreeding cap)
#              sum(c) = 1
#              c_i >= 0
#
# Solved via Lagrangian relaxation with a dense lambda sweep:
#   max_c  c' g - lambda * (1/2) c' G c
#   s.t.   sum(c) = 1, c >= 0
# Each lambda value traces one point on the gain-vs-inbreeding Pareto
# frontier, so a wide log-spaced lambda sweep yields the full frontier
# (Akdemir-Sanchez 2016 Front Genet figure style).
#
# References:
#   Meuwissen THE. 1997. J Anim Sci 75:934-940.
#   Woolliams JA et al. 2015. J Anim Breed Genet 132:89-99.
#   Akdemir D, Sanchez-Moreno JI. 2016. Front Genet 7:210.

suppressPackageStartupMessages({
  library(data.table)
  library(quadprog)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "ocs_2026")
FIG  <- file.path(OUT, "figures"); dir.create(FIG, showWarnings = FALSE)

# Load G + GEBVs
G_obj <- readRDS(file.path(PROJ, "Aim2", "gs_feasibility_2026", "G_matrix.rds"))
G_mat <- G_obj$G
matched_geno <- G_obj$accessions

blues  <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
bridge <- fread(file.path(PROJ, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
bridge <- bridge[!is.na(geno_name) & geno_name != ""]
blues_S2 <- blues[grepl("^S2_", env)]
blues_S2[, cycle := substr(env, 4, 5)]
gebv_df <- merge(blues_S2[trait %in% c("Hundred_SeedWgt_g","Hundred_PodWgt_g"),
                          .(cycle, T_code = treatment, trait, BLUE)],
                 bridge[, .(cycle, T_code, geno_name)],
                 by = c("cycle","T_code"))
gebv_wide <- dcast(gebv_df, geno_name + cycle ~ trait, value.var = "BLUE",
                   fun.aggregate = mean)
gebv_wide[, gebv_index := scale(Hundred_SeedWgt_g)[, 1] +
                          scale(Hundred_PodWgt_g)[, 1]]
gebv_wide <- gebv_wide[!is.na(gebv_index) & geno_name %in% matched_geno]

# Restrict candidates to C1 + C2 phenotyped (heterotic-test best combo)
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3[, dom_cluster := apply(.SD, 1, which.max), .SDcols = c("Q1","Q2","Q3")]
clust_map <- Q3[, .(geno_name = name, dom_cluster)]
gebv_wide <- merge(gebv_wide, clust_map, by = "geno_name")
gebv_wide <- gebv_wide[dom_cluster %in% c(1, 2)]
gebv_wide <- gebv_wide[, .SD[which.max(gebv_index)], by = geno_name]

cat(sprintf("OCS candidate pool: %d (C1 = %d, C2 = %d)\n",
            nrow(gebv_wide),
            sum(gebv_wide$dom_cluster == 1),
            sum(gebv_wide$dom_cluster == 2)))

candidates <- gebv_wide$geno_name
g_vec <- gebv_wide$gebv_index
G_sub <- G_mat[candidates, candidates]
N <- length(candidates)

# Symmetrise + add ridge to make G_sub PD for quadprog
G_sub <- (G_sub + t(G_sub)) / 2
ridge <- 1e-4 * mean(diag(G_sub))
G_sub_pd <- G_sub + diag(ridge, N)

# QP per lambda
# Lagrangian: max c'g - 0.5*lambda*c'Gc  s.t. 1'c=1, c>=0
# Quadprog solves:  min -d'b + 0.5 b'D b  s.t. A'b >= b0 (first meq are =)
# So Dmat = lambda * G_sub_pd; dvec = g_vec
# Equality: 1'c = 1.  Inequalities: c_i >= 0.
Amat_eq  <- matrix(1, nrow = N, ncol = 1)
Amat_ineq <- diag(N)
Amat <- cbind(Amat_eq, Amat_ineq)
bvec <- c(1, rep(0, N))

solve_ocs <- function(lambda) {
  Dmat <- lambda * G_sub_pd
  out <- tryCatch(
    solve.QP(Dmat = Dmat, dvec = g_vec, Amat = Amat, bvec = bvec, meq = 1),
    error = function(e) NULL
  )
  if (is.null(out)) return(NULL)
  c_vec <- pmax(out$solution, 0)
  c_vec <- c_vec / sum(c_vec)
  inb   <- as.numeric(t(c_vec) %*% G_sub %*% c_vec) / 2
  gain  <- sum(c_vec * g_vec)
  list(c = c_vec, inbreeding = inb, gain = gain,
       n_contributing = sum(c_vec > 1e-4),
       lambda = lambda)
}

# Dense lambda sweep: small lambda -> high gain, low inbreeding penalty
# (gain dominated, fewer parents). Large lambda -> low gain, low inbreeding
# (variance dominated, many parents — approaches the minimum-coancestry point).
lambda_grid <- 10 ^ seq(-2, 4, length.out = 80)
sweep_list <- lapply(lambda_grid, solve_ocs)
sweep_list <- Filter(Negate(is.null), sweep_list)

sweep_dt <- rbindlist(lapply(sweep_list, function(s) {
  data.table(lambda = s$lambda, inbreeding = s$inbreeding,
             gain = s$gain, n_contributing = s$n_contributing)
}))
sweep_dt[, delta_F_realised := inbreeding]  # ΔF == realised c'Gc/2
fwrite(sweep_dt, file.path(OUT, "ocs_frontier.tsv"), sep = "\t")
cat(sprintf("Pareto frontier: %d operating points (lambda 1e-2 to 1e4)\n",
            nrow(sweep_dt)))

# Pick representative operating points at fixed ΔF targets for the
# contribution-rank chart and downstream cross design. For each target
# pick the lambda whose realised inbreeding is closest.
DF_targets <- c(0.45, 0.30, 0.20, 0.10, 0.05)
contrib_tables <- list()
for (DF in DF_targets) {
  idx <- which.min(abs(sweep_dt$inbreeding - DF))
  s   <- sweep_list[[idx]]
  if (abs(s$inbreeding - DF) > 0.5 * DF) next
  contributions <- data.table(geno_name = candidates,
                              cluster = gebv_wide$dom_cluster,
                              GEBV = g_vec,
                              contribution = s$c)
  contributions <- contributions[contribution > 1e-4][order(-contribution)]
  contributions[, target_DeltaF := DF]
  contributions[, realised_DeltaF := s$inbreeding]
  contributions[, realised_gain   := s$gain]
  contributions[, lambda          := s$lambda]
  fwrite(contributions,
         file.path(OUT, sprintf("ocs_contributions_DeltaF_%.3f.tsv", DF)),
         sep = "\t")
  contrib_tables[[as.character(DF)]] <- contributions
}

# Save the full lambda-sweep contribution matrix (N x n_lambda) for the
# heatmap and animation-style figures.
contrib_mat <- do.call(cbind, lapply(sweep_list, function(s) s$c))
colnames(contrib_mat) <- sprintf("lambda=%.3g_DF=%.3f",
                                  sapply(sweep_list, function(s) s$lambda),
                                  sapply(sweep_list, function(s) s$inbreeding))
rownames(contrib_mat) <- candidates
saveRDS(list(contrib_mat = contrib_mat,
             candidates  = candidates,
             clusters    = gebv_wide$dom_cluster,
             GEBV        = g_vec,
             sweep_dt    = sweep_dt),
        file.path(OUT, "ocs_sweep.rds"))

cat(sprintf("Operating points saved at DF = %s\n",
            paste(names(contrib_tables), collapse = ", ")))
cat(sprintf("\nOutputs in: %s\n", OUT))
