# 01_snmf_no_interspecific.R
# Author: Benjamin Narh-Madey
#
# Reviewer-requested re-analysis: re-run population structure after removing the
# 111 interspecific biparental Senegalese lines (the K=3 cluster C3). C3 at K=3 in
# the full-panel sNMF is exactly 111 accessions, all Senegalese, no other country
# contributing a member (cluster_by_country_K3.tsv). This matches Conde et al. 2023:
# Senegal nominations = 60 hypogaea/fastigiata varieties + 111 interspecific lines.
#
# Question: once these biparental interspecific lines are removed, does the
# remaining Senegalese germplasm fold into the broader West/East African diversity
# rather than forming a distinct pool?
#
# Inputs:
#   reproducibility_2026/genotfinal.rds  ($genotfinal, $accessions, $markers)
#   structure_2026/Q_K3.tsv              (to define C3 membership)
#   indiv_information.txt                (country prefix -> country)
#
# Outputs (structure_2026_no_interspecific/):
#   dropped_C3_111.tsv, kept_938.tsv
#   snmf_input.geno, snmf project, crossentropy.tsv, bestrun_per_K.tsv
#   Q_K2.tsv ... Q_K7.tsv, chosen_K.txt
#   cluster_by_country_K{2..7}.tsv

suppressPackageStartupMessages({ library(LEA); library(data.table) })

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
FULL <- file.path(PROJ, "Aim1", "structure_2026")
OUT  <- file.path(PROJ, "Aim1", "structure_2026_no_interspecific")
stopifnot(dir.exists(OUT)); setwd(OUT)
SEED <- 20260604L; KMAX <- 10L; REPS <- 5L

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; indivnames <- gf$accessions; markers <- gf$markers
cat(sprintf("full panel: %d accessions x %d markers\n", nrow(G), ncol(G)))

# --- Identify C3 (the 111 interspecific lines) from the full-panel K=3 Q-matrix
Q3 <- fread(file.path(FULL, "Q_K3.tsv"))
dom <- apply(as.matrix(Q3[, .(Q1, Q2, Q3)]), 1, which.max)
Q3[, dom_cluster := dom]
c3_names <- Q3$name[Q3$dom_cluster == 3L]

# country lookup (prefix after removing "PREFIX_" head; matches full-panel script)
country_code <- c(Gh1="Ghana 1", Gh2="Ghana 2", Ml="Mali", Mlw="Malawi",
                  Mz="Mozambique", Ng="Niger", Sn="Senegal", Tg="Togo",
                  Ug="Uganda", Zam="Zambia")   # NB: Ng -> Niger (reviewer: Nigeria did not nominate)
meta <- fread(file.path(PROJ, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name")
meta[, country := country_code[Country]]
meta <- meta[match(indivnames, meta$name)]

c3_country <- meta$country[match(c3_names, meta$name)]
cat(sprintf("C3 size = %d; countries: %s\n", length(c3_names),
            paste(sort(unique(c3_country)), collapse=", ")))
stopifnot(all(c3_country == "Senegal"))

fwrite(data.table(name = c3_names, country = c3_country),
       file.path(OUT, "dropped_C3_111.tsv"), sep = "\t")

keep <- !(indivnames %in% c3_names)
cat(sprintf("keeping %d of %d accessions\n", sum(keep), length(indivnames)))
Gk <- G[keep, , drop = FALSE]
keep_names <- indivnames[keep]
fwrite(data.table(name = keep_names,
                  country = meta$country[match(keep_names, meta$name)]),
       file.path(OUT, "kept_938.tsv"), sep = "\t")

# --- Drop markers that are now monomorphic / all-missing in the reduced panel
mono <- apply(Gk, 2, function(col){ u <- unique(col[!is.na(col)]); length(u) < 2 })
if (any(mono)) { cat(sprintf("dropping %d now-monomorphic markers\n", sum(mono)))
  Gk <- Gk[, !mono, drop = FALSE] }
cat(sprintf("reduced panel: %d x %d\n", nrow(Gk), ncol(Gk)))

# --- Write LEA .geno (loci x individuals; 9 = missing)
write_geno <- function(mat, path){ m <- t(mat); m[is.na(m)] <- 9
  writeLines(apply(m, 1, function(r) paste0(as.integer(r), collapse="")), path) }
geno_path <- file.path(OUT, "snmf_input.geno"); write_geno(Gk, geno_path)

for (p in list.files(OUT, pattern="^snmf_input\\.snmf", include.dirs=TRUE, full.names=TRUE))
  unlink(p, recursive = TRUE)

set.seed(SEED)
project <- snmf(geno_path, K = 2:KMAX, entropy = TRUE, repetitions = REPS,
                project = "new", CPU = max(1L, parallel::detectCores()-1L),
                seed = SEED, alpha = 10)

ce_long <- rbindlist(lapply(2:KMAX, function(k){
  ce <- LEA::cross.entropy(project, K = k)
  data.table(K = k, rep = seq_along(ce), cross_entropy = as.numeric(ce)) }))
fwrite(ce_long, file.path(OUT, "crossentropy.tsv"), sep = "\t")
best <- ce_long[, .(min_ce=min(cross_entropy), best_rep=rep[which.min(cross_entropy)],
                    mean_ce=mean(cross_entropy), sd_ce=sd(cross_entropy)), by=K][order(K)]
fwrite(best, file.path(OUT, "bestrun_per_K.tsv"), sep = "\t"); print(best)

delta <- c(NA, diff(best$mean_ce))
K_elbow <- best$K[which.min(delta[-1]) + 1L]
K_min <- best$K[which.min(best$mean_ce)]
cat(sprintf("K by min mean CE: %d ; K by elbow: %d\n", K_min, K_elbow))
writeLines(c(sprintf("K_min_mean_ce\t%d", K_min), sprintf("K_elbow\t%d", K_elbow),
             sprintf("seed\t%d", SEED),
             "note\tafter removing the 111 interspecific Senegalese (C3) lines"),
           file.path(OUT, "chosen_K.txt"))

# --- Q matrices + cluster-by-country cross-tab for K = 2..7
meta_k <- meta[match(keep_names, meta$name)]
for (k in 2:7) {
  br <- best$best_rep[best$K == k]
  Qk <- LEA::Q(project, K = k, run = br)
  Qd <- data.table(name = keep_names)
  for (j in 1:k) Qd[, paste0("Q", j) := Qk[, j]]
  fwrite(Qd, file.path(OUT, sprintf("Q_K%d.tsv", k)), sep = "\t")
  domk <- apply(Qk, 1, which.max)
  tab <- data.table(dom_cluster = domk, country = meta_k$country)[
    , .N, by = .(dom_cluster, country)]
  wide <- dcast(tab, dom_cluster ~ country, value.var = "N", fill = 0)
  fwrite(wide, file.path(OUT, sprintf("cluster_by_country_K%d.tsv", k)), sep = "\t")
}
cat("DONE\n")
