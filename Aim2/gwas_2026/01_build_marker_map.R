# 01_build_marker_map.R
# Author: Benjamin Narh-Madey
#
# Build the marker positional map. Reads the raw Africa Germplasm matrix
# header (probeset_id, Chr_id, Start) and joins to the 8429 markers that
# survived the audit-step QC.
#
# Output:
#   marker_map.tsv : marker, chr, pos, anchored (TRUE on A0X / B0X, FALSE on scaffolds)

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")
stopifnot(dir.exists(OUT))

raw <- fread(file.path(PROJ, "AfricaGermplasmAllTogetherNumerical2.txt"),
             select = c("probeset_id", "Chr_id", "Start"))
setnames(raw, c("marker", "chr", "pos"))
raw[, anchored := grepl("^(Aradu|Araip)\\.[AB][0-9]+$", chr)]
cat(sprintf("raw markers: %d (anchored: %d, scaffolds: %d)\n",
            nrow(raw), sum(raw$anchored), sum(!raw$anchored)))

# Limit to the QC-retained markers
gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
qc_mk <- gf$markers
map <- raw[marker %in% qc_mk]
cat(sprintf("post-QC markers in map: %d / %d\n", nrow(map), length(qc_mk)))

fwrite(map, file.path(OUT, "marker_map.tsv"), sep = "\t")

# Summary per chromosome
chr_summary <- map[anchored == TRUE, .(n_markers = .N,
                                       min_pos = min(pos),
                                       max_pos = max(pos)),
                   by = chr][order(chr)]
print(chr_summary)
fwrite(chr_summary, file.path(OUT, "chromosome_summary.tsv"), sep = "\t")

cat(sprintf("Anchored markers on chr A05 + A06 + B05 + B06: %d\n",
            sum(map$chr %in% c("Aradu.A05","Aradu.A06","Araip.B05","Araip.B06"))))
