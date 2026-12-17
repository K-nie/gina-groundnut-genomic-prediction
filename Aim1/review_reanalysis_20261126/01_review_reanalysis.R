# 01_review_reanalysis.R
# Author: Benjamin Narh-Madey
#
# Re-analyses triggered by the November 2026 manuscript audit.
#  (1) PCA variance explained and which cluster each PC separates.
#  (2) Market-type composition of the K = 3 clusters re-estimated without
#      the 111 Precol interspecific lines (300-set passport only).
#  (3) Partial RDA (climate | K = 3 ancestry) on ALL 1,049 accessions,
#      with country taken from indiv_information.txt (the earlier run
#      dropped all Ghanaian and Malian accessions through a name-prefix
#      parsing bug). Climate is a country-level constant, so the test
#      permutes the 9 country climate rows among countries (country is
#      the unit of replication), alongside the naive accession-level test.
#  (4) Corrected Cullis H2. The earlier code used mean PEV of single
#      BLUPs in place of the mean variance of a BLUP difference
#      (v_delta ~ 2 * PEV), so H2_old = 1 - PEV/(2 s2g) and
#      H2_corrected = 1 - PEV/s2g = 2 * H2_old - 1.
#  (5) 95% CIs (Fisher z) for the LOCO accuracies.
suppressPackageStartupMessages({ library(data.table); library(vegan); library(openxlsx) })
set.seed(20261126)
P   <- "."
OUT <- file.path(P, "Aim1", "review_reanalysis_20261126")

gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; acc <- gf$accessions
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(acc, name)]
clu <- apply(as.matrix(q3[, .(Q1, Q2, Q3)]), 1, which.max)
meta <- fread(file.path(P, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name"); meta <- meta[match(acc, name)]
cc <- c(Gh1 = "Ghana", Gh2 = "Ghana", Ml = "Mali", Mlw = "Malawi", Mz = "Mozambique",
        Ng = "Niger", Sn = "Senegal", Tg = "Togo", Ug = "Uganda", Zam = "Zambia")
acc_country <- unname(cc[meta$Country])
cat("country NA:", sum(is.na(acc_country)), "\n")

# mean-impute
Gi <- G; cm <- colMeans(Gi, na.rm = TRUE); na <- which(is.na(Gi), arr.ind = TRUE)
if (nrow(na)) Gi[na] <- cm[na[, 2]]
Gi <- Gi[, apply(Gi, 2, sd) > 1e-8]

## (1) PCA ------------------------------------------------------------------
pc <- prcomp(Gi, center = TRUE, scale. = TRUE, rank. = 10)
ve <- pc$sdev^2 / sum(pc$sdev^2)
pcs <- data.table(PC = 1:10, pct_var = round(100 * ve[1:10], 2))
mean_by <- data.table(cluster = paste0("C", clu), pc$x[, 1:3])[, lapply(.SD, mean), by = cluster]
fwrite(pcs, file.path(OUT, "pca_variance_explained.tsv"), sep = "\t")
fwrite(mean_by, file.path(OUT, "pca_cluster_means.tsv"), sep = "\t")
print(pcs[1:4]); print(mean_by)

## (2) no-interspecific K = 3 vs market type ---------------------------------
qn <- fread(file.path(P, "Aim1", "structure_2026_no_interspecific", "Q_K3.tsv"))
qn[, k := apply(as.matrix(.SD), 1, which.max), .SDcols = c("Q1", "Q2", "Q3")]
cs <- as.data.table(read.xlsx(file.path(P, "Coresets.xlsx"), sheet = "Coresets", check.names = FALSE))
mkcol <- grep("Market", names(cs), value = TRUE)[1]; idcol <- names(cs)[1]
cat("Coresets cols:", paste(names(cs), collapse = " | "), "\n")
cs_dt <- data.table(id = as.character(cs[[idcol]]), market = cs[[mkcol]])
m <- merge(qn[, .(name, k)], cs_dt, by.x = "name", by.y = "id")
m[, market := tolower(trimws(market))]
tab_mk <- m[, .N, by = .(k, market)][order(k, -N)]
fwrite(tab_mk, file.path(OUT, "noC3_K3_by_markettype_300set.tsv"), sep = "\t")
print(dcast(tab_mk, market ~ k, value.var = "N", fill = 0))

## (3) Partial RDA on all accessions ----------------------------------------
clim <- data.table(country = c("Ghana","Mali","Malawi","Mozambique","Niger","Uganda","Senegal","Togo","Zambia"),
                   rainfall_mm = c(1000,1090,870,860,450,1290,580,1170,1020),
                   mean_temp_C = c(28,28,21,24,28,22,28,27,21),
                   latitude_deg = c(9.4,12.6,13.3,18.6,13.8,0.3,14.7,8.6,15.4))
Y <- Gi[, sample.int(ncol(Gi), 2000)]
Qm <- as.matrix(q3[, .(Q1, Q2, Q3)])
env_of <- function(cl) { e <- cl[match(acc_country, cl$country)]; scale(as.matrix(e[, .(rainfall_mm, mean_temp_C, latitude_deg)])) }
fit <- function(E) { r <- rda(Y ~ E + Condition(Qm)); r$CCA$tot.chi }
E0 <- env_of(clim); r0 <- rda(Y ~ E0 + Condition(Qm))
obs <- r0$CCA$tot.chi; pct <- 100 * obs / r0$tot.chi
naive <- anova(r0, permutations = 999)
marg  <- anova(r0, by = "margin", permutations = 999)
nperm <- 999; null <- numeric(nperm)
for (b in seq_len(nperm)) { cl <- copy(clim); idx <- sample.int(9); cl[, `:=`(rainfall_mm = rainfall_mm[idx], mean_temp_C = mean_temp_C[idx], latitude_deg = latitude_deg[idx])]; null[b] <- fit(env_of(cl)) }
p_country <- (1 + sum(null >= obs - 1e-12)) / (nperm + 1)
rda_res <- data.table(n_accessions = nrow(Y), n_countries = 9, pct_constrained = pct,
                      p_accession_perm = naive$`Pr(>F)`[1], F = naive$F[1],
                      p_country_perm = p_country, n_perm = nperm)
fwrite(rda_res, file.path(OUT, "rda_all1049_country_permutation.tsv"), sep = "\t")
fwrite(as.data.table(marg, keep.rownames = "term"), file.path(OUT, "rda_all1049_marginal.tsv"), sep = "\t")
print(rda_res); print(marg)

## (4) Corrected Cullis H2 ---------------------------------------------------
h <- fread(file.path(P, "Aim2", "phenotype_met_2026", "heritability_cullis.tsv"))
h[, H2_cullis_corrected := pmax(0, 2 * H2_cullis - 1)]
h[, cycle := sub(".*_", "", env)]
fwrite(h, file.path(OUT, "heritability_cullis_corrected.tsv"), sep = "\t")
ag <- c("DFF","DM","PHM_cm","PL_mm","PW_mm","SL_mm","SW_mm","SHpct","PlantPodWgt","PlantSeedWgt",
        "PlotPodWgt_g","PlotSeedWgt_g","Hundred_PodWgt_g","Hundred_SeedWgt_g","D50pcF","DFPF","Plant_Std_E","Dried_Haulm_Wgt")
print(h[trait %in% ag, .(n = .N, median_old = median(H2_cullis, na.rm = TRUE),
                          median_corrected = median(H2_cullis_corrected, na.rm = TRUE),
                          min_corr = min(H2_cullis_corrected, na.rm = TRUE),
                          max_corr = max(H2_cullis_corrected, na.rm = TRUE)), by = cycle])

## (5) LOCO CIs ---------------------------------------------------------------
l <- fread(file.path(P, "Aim2", "gs_feasibility_2026", "loco_cv_results.tsv"))
l[, `:=`(z = atanh(acc), se = 1 / sqrt(n_test - 3))]
l[, `:=`(ci_lo = tanh(z - 1.96 * se), ci_hi = tanh(z + 1.96 * se))]
fwrite(l[, .(cycle, trait, cluster_held, n_train, n_test, acc, ci_lo, ci_hi)],
       file.path(OUT, "loco_accuracy_ci.tsv"), sep = "\t")
print(l[trait %in% c("Hundred_SeedWgt_g", "Hundred_PodWgt_g"), .(cycle, trait, cluster_held, n_train, n_test, acc = round(acc, 3), ci_lo = round(ci_lo, 2), ci_hi = round(ci_hi, 2))])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
