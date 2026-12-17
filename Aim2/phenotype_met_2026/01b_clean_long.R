# 01b_clean_long.R
# Author: Benjamin Narh-Madey
#
# Plot-level cleaning of the long-format field data (round-4 internal review,
# 26 Nov 2026). Runs after 01_extract_long_format.py and before every
# downstream analysis, which all read long_agronomic.tsv / long_disease.tsv.
# On first run the extracted files are kept as *_raw.tsv; the cleaned files
# replace long_agronomic.tsv / long_disease.tsv. Every change is logged in
# cleaning_log.tsv.
#
# Rules (values that cannot be real measurements become missing):
#   A1 agronomic: value 0 -> NA for every trait except plant-stand counts
#      (PlantStdE, PlantStdM), because days, heights, dimensions, weights and
#      shelling percentage cannot be zero on a scored plot. Plots on which every
#      trait was 0 were already excluded downstream; this also catches zeros on
#      otherwise-scored plots (e.g. 44 S1 plots with zero pod/seed dimensions).
#   A2 shelling percentage > 100 -> NA.
#   A3 pod width > pod length on the same plot -> the two values are swapped
#      (pods are always longer than wide; 12 S2 LC plots).
#   D1 disease severity (*_SV): 0 or > 9 -> NA. The scale is the 1-9 groundnut
#      leaf-spot/rust scale, minimum 1 (S2 scores reach 8); 0 marks an unscored
#      plot, and 30 / 70 are entry errors.
#   D2 disease incidence (*_INC): > 100 -> NA (0 % incidence is valid).
suppressPackageStartupMessages(library(data.table))
P   <- "."
D   <- file.path(P, "Aim2", "phenotype_met_2026")
for (f in c("long_agronomic", "long_disease")) {
  raw <- file.path(D, paste0(f, "_raw.tsv")); cur <- file.path(D, paste0(f, ".tsv"))
  if (!file.exists(raw)) file.copy(cur, raw)
}
a <- fread(file.path(D, "long_agronomic_raw.tsv")); dz <- fread(file.path(D, "long_disease_raw.tsv"))
a[, v := suppressWarnings(as.numeric(value))]; dz[, v := suppressWarnings(as.numeric(value))]
log <- list()
note <- function(x, rule) if (nrow(x)) log[[length(log) + 1]] <<- x[, .(file = deparse(substitute(x)), season, cycle, plot, treatment, trait, old = value, rule)]
# A1
i <- a[, which(is.finite(v) & v == 0 & !trait %in% c("PlantStdE", "PlantStdM"))]
log[[length(log) + 1]] <- a[i, .(file = "agronomic", season, cycle, plot, treatment, trait, old = value, new = NA_character_, rule = "A1 zero not a measurement")]
a[i, v := NA_real_]
# A2
i <- a[, which(trait == "SHpct" & is.finite(v) & v > 100)]
log[[length(log) + 1]] <- a[i, .(file = "agronomic", season, cycle, plot, treatment, trait, old = value, new = NA_character_, rule = "A2 shelling > 100")]
a[i, v := NA_real_]
# A3
w <- dcast(a[trait %in% c("PL_mm", "PW_mm")], season + cycle + plot ~ trait, value.var = "v")
sw <- w[is.finite(PL_mm) & is.finite(PW_mm) & PW_mm > PL_mm]
if (nrow(sw)) {
  a <- merge(a, sw[, .(season, cycle, plot, PLn = PW_mm, PWn = PL_mm)], by = c("season", "cycle", "plot"), all.x = TRUE, sort = FALSE)
  j <- a[, which(!is.na(PLn) & trait %in% c("PL_mm", "PW_mm"))]
  log[[length(log) + 1]] <- a[j, .(file = "agronomic", season, cycle, plot, treatment, trait, old = value,
    new = as.character(fifelse(trait == "PL_mm", PLn, PWn)), rule = "A3 pod length/width swapped")]
  a[j, v := fifelse(trait == "PL_mm", PLn, PWn)]; a[, c("PLn", "PWn") := NULL]
}
# D1, D2
i <- dz[, which(grepl("_SV$", trait) & is.finite(v) & (v == 0 | v > 9))]
log[[length(log) + 1]] <- dz[i, .(file = "disease", season, cycle, plot, treatment, trait, old = value, new = NA_character_,
  rule = fifelse(as.numeric(value) == 0, "D1 severity 0 (scale minimum 1)", "D1 severity > 9"))]
dz[i, v := NA_real_]
i <- dz[, which(grepl("_INC$", trait) & is.finite(v) & v > 100)]
log[[length(log) + 1]] <- dz[i, .(file = "disease", season, cycle, plot, treatment, trait, old = value, new = NA_character_, rule = "D2 incidence > 100")]
dz[i, v := NA_real_]
# write: keep original column order, value as cleaned numeric (non-numeric originals stay NA as before)
a[, value := v][, v := NULL]; dz[, value := v][, v := NULL]
setcolorder(a, names(fread(file.path(D, "long_agronomic_raw.tsv"), nrows = 1)))
setcolorder(dz, names(fread(file.path(D, "long_disease_raw.tsv"), nrows = 1)))
setorder(a, season, cycle, plot, trait); setorder(dz, season, cycle, plot, trait)
fwrite(a, file.path(D, "long_agronomic.tsv"), sep = "\t"); fwrite(dz, file.path(D, "long_disease.tsv"), sep = "\t")
L <- rbindlist(log, fill = TRUE); fwrite(L, file.path(D, "cleaning_log.tsv"), sep = "\t")
print(L[, .N, by = .(file, rule, season, cycle)][order(file, rule, season, cycle)])
cat("agronomic rows", nrow(a), " disease rows", nrow(dz), " changes", nrow(L), "\n")
writeLines(capture.output(sessionInfo()), file.path(D, "sessionInfo_01b.txt"))
