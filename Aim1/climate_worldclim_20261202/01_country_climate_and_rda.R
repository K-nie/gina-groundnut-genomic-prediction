# 01_country_climate_and_rda.R
# Author: Benjamin Narh-Madey
#
# Replaces the hand-typed country climate values in
# Aim1/review_reanalysis_20261126/01_review_reanalysis.R (section 3) with values
# computed from WorldClim v2.1 (Fick and Hijmans 2017), then re-runs the same
# partial RDA (2,000 random SNPs ~ climate | K = 3 ancestry, all 1,049
# accessions) with the same seed and the same country-level permutation test.
#
# Climate per country:
#   - WorldClim v2.1 bioclim, 10 arc-minute, 1970-2000 normals
#     (data/wc2.1_10m_bio.zip from geodata.ucdavis.edu; bio1 = annual mean
#     temperature, bio12 = annual precipitation).
#   - Country borders: Natural Earth 1:50m (rnaturalearth / rnaturalearthdata).
#   - Rain-fed groundnut zone = grid cells inside the country with annual
#     rainfall >= 400 mm (below this, rain-fed groundnut is not grown; this
#     removes the Saharan north of Mali and Niger). Values are cell-area-
#     weighted means over that zone; latitude is the area-weighted mean
#     absolute latitude of the zone.
#   - Sensitivity: the same RDA with whole-country means (no rainfall mask).
suppressPackageStartupMessages({ library(data.table); library(vegan); library(terra); library(sf); library(rnaturalearth) })
P   <- "."
OUT <- file.path(P, "Aim1", "climate_worldclim_20261202")
RAIN_MIN <- 400
bio1  <- rast(file.path(OUT, "data", "wc2.1_10m_bio_1.tif"))
bio12 <- rast(file.path(OUT, "data", "wc2.1_10m_bio_12.tif"))
ctry <- c("Ghana", "Mali", "Malawi", "Mozambique", "Niger", "Uganda", "Senegal", "Togo", "Zambia")
ne <- ne_countries(scale = 50, returnclass = "sf"); ne <- ne[ne$admin %in% ctry, ]
stopifnot(nrow(ne) == 9)
summ <- function(v, mask) {
  r <- crop(c(bio1, bio12), v); r <- mask(r, v)
  a <- cellSize(r[[1]], unit = "km"); xy <- crds(r, na.rm = FALSE)
  d <- data.table(t = values(r[[1]])[, 1], p = values(r[[2]])[, 1], a = values(a)[, 1], lat = abs(xy[, 2]))[is.finite(t) & is.finite(p)]
  if (mask) d <- d[p >= RAIN_MIN]
  d[, .(rainfall_mm = weighted.mean(p, a), mean_temp_C = weighted.mean(t, a), latitude_deg = weighted.mean(lat, a), n_cells = .N)]
}
clim <- rbindlist(lapply(seq_len(nrow(ne)), function(i) { v <- vect(ne[i, ])
  cbind(country = ne$admin[i], zone = "rainfed_ge400mm", summ(v, TRUE)) }))
clim_all <- rbindlist(lapply(seq_len(nrow(ne)), function(i) { v <- vect(ne[i, ])
  cbind(country = ne$admin[i], zone = "whole_country", summ(v, FALSE)) }))
cl_out <- rbind(clim, clim_all); fwrite(cl_out, file.path(OUT, "country_climate_worldclim.tsv"), sep = "\t")
print(cl_out[, lapply(.SD, function(z) if (is.numeric(z)) round(z, 1) else z)])

## partial RDA, identical to section 3 of 01_review_reanalysis.R except for the climate values
set.seed(20261126)
gf <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; acc <- gf$accessions
q3 <- fread(file.path(P, "Aim1", "structure_2026", "Q_K3.tsv"))[match(acc, name)]
meta <- fread(file.path(P, "indiv_information.txt"), na.strings = "-")
setnames(meta, "Genot_header", "name"); meta <- meta[match(acc, name)]
cc <- c(Gh1 = "Ghana", Gh2 = "Ghana", Ml = "Mali", Mlw = "Malawi", Mz = "Mozambique",
        Ng = "Niger", Sn = "Senegal", Tg = "Togo", Ug = "Uganda", Zam = "Zambia")
acc_country <- unname(cc[meta$Country]); stopifnot(!anyNA(acc_country))
Gi <- G; cm <- colMeans(Gi, na.rm = TRUE); na <- which(is.na(Gi), arr.ind = TRUE)
if (nrow(na)) Gi[na] <- cm[na[, 2]]
Gi <- Gi[, apply(Gi, 2, sd) > 1e-8]
Y <- Gi[, sample.int(ncol(Gi), 2000)]
Qm <- as.matrix(q3[, .(Q1, Q2, Q3)])
run_rda <- function(cl, label) {
  env_of <- function(cl) { e <- cl[match(acc_country, cl$country)]; scale(as.matrix(e[, .(rainfall_mm, mean_temp_C, latitude_deg)])) }
  fit <- function(E) rda(Y ~ E + Condition(Qm))$CCA$tot.chi
  E0 <- env_of(cl); r0 <- rda(Y ~ E0 + Condition(Qm)); obs <- r0$CCA$tot.chi
  naive <- anova(r0, permutations = 999)
  null <- numeric(999)
  for (b in seq_len(999)) { x <- copy(cl); idx <- sample.int(9)
    x[, `:=`(rainfall_mm = rainfall_mm[idx], mean_temp_C = mean_temp_C[idx], latitude_deg = latitude_deg[idx])]; null[b] <- fit(env_of(x)) }
  data.table(climate = label, n_accessions = nrow(Y), n_countries = 9, pct_constrained = 100 * obs / r0$tot.chi,
             F = naive$F[1], p_accession_perm = naive$`Pr(>F)`[1], p_country_perm = (1 + sum(null >= obs - 1e-12)) / 1000, n_perm = 999)
}
res <- rbind(run_rda(clim, "WorldClim v2.1, rain-fed zone (>= 400 mm)"), run_rda(clim_all, "WorldClim v2.1, whole country"))
fwrite(res, file.path(OUT, "rda_all1049_worldclim.tsv"), sep = "\t")
print(res)
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
