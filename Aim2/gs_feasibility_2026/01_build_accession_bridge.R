# 01_build_accession_bridge.R
# Author: Benjamin Narh-Madey
#
# Build a bridge between the phenotype side (T-code + accession_canonical
# from APGCORSET BLUEs) and the genotype side (rownames of genotfinal,
# which are Rami 2019's PREFIX-NUM_ALT-NAME format).
#
# Naming patterns observed:
#   genotype matrix:  "Gh1-19_Gha-GAF 1665", "Mz-67_MZG-BLM 14002"
#   BLUEs canonical:  "GHA-GAF 1665",         "MZG-BLM 14002"
#
# Matching strategy:
#   1. Normalise both sides: extract the "<NAME>" segment after the last
#      country prefix and lower-case + collapse whitespace + drop punctuation.
#   2. Join on the normalised name. Genotype-side accessions are unique;
#      BLUE-side may have multiple T-codes pointing to the same genotype
#      across cycles (SC vs LC); handled.
#   3. Report any T-codes that fail to match for a follow-up manual review.
#
# Output:
#   accession_bridge.tsv: cycle, T_code, accession_canonical, geno_name,
#                        match_method, name_key
#   match_summary.tsv:    per cycle: n_T_codes, n_matched, n_unmatched, %

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gs_feasibility_2026")
stopifnot(dir.exists(OUT))

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
geno_names <- gf$accessions

blues <- fread(file.path(PROJ, "Aim2", "phenotype_met_2026", "blues_long.tsv"))
blues_unique <- unique(blues[, .(cycle = substr(env, 4, 5),
                                  T_code = treatment,
                                  accession_canonical)])
blues_unique <- blues_unique[, head(.SD, 1), by = .(cycle, T_code)]
cat(sprintf("BLUEs: %d unique (cycle, T_code) entries\n", nrow(blues_unique)))
cat(sprintf("Geno names: %d\n", length(geno_names)))

# Normalisation helpers
clean_name <- function(x) {
  s <- toupper(trimws(as.character(x)))
  s <- gsub("\\s+", " ", s)        # collapse internal whitespace
  s <- gsub("[-_.]", "", s)        # drop hyphen / underscore / dot
  s
}

# Genotype-side parsing: split on first underscore, take the right half;
# then the right half is "ALT-NAME"; take the NAME after the first dash.
parse_geno <- function(name) {
  parts <- strsplit(name, "_", fixed = TRUE)[[1]]
  if (length(parts) < 2) return(NA_character_)
  right <- parts[2]
  sub_parts <- strsplit(right, "-", fixed = TRUE)[[1]]
  if (length(sub_parts) < 2) {
    return(clean_name(right))
  }
  paste(sub_parts[-1], collapse = "-") |> clean_name()
}
geno_key <- vapply(geno_names, parse_geno, character(1))

# BLUE-side parsing: drop the leading country prefix before the first dash.
parse_blue <- function(name) {
  if (is.na(name) || name == "") return(NA_character_)
  parts <- strsplit(name, "-", fixed = TRUE)[[1]]
  if (length(parts) < 2) return(clean_name(name))
  paste(parts[-1], collapse = "-") |> clean_name()
}
blues_unique[, name_key := vapply(accession_canonical, parse_blue, character(1))]

geno_tab <- data.table(geno_name = geno_names, name_key = geno_key)
# Some keys collide between two accessions (rare). Keep the first.
geno_tab_unique <- geno_tab[, head(.SD, 1), by = name_key]

bridge <- merge(blues_unique, geno_tab_unique, by = "name_key", all.x = TRUE)
bridge[, match_method := ifelse(is.na(geno_name), "unmatched", "key_normalised")]

# Salvage round 1: fuzzy substring on normalised key
unmatched <- bridge[is.na(geno_name)]
for (i in seq_len(nrow(unmatched))) {
  key <- unmatched$name_key[i]
  if (is.na(key) || nchar(key) < 3) next
  hit <- grep(key, clean_name(geno_names), value = FALSE, fixed = TRUE)
  if (length(hit) >= 1) {
    bridge[T_code == unmatched$T_code[i] & cycle == unmatched$cycle[i],
           `:=`(geno_name = geno_names[hit[1]],
                match_method = "fuzzy_substring")]
  }
}

# Salvage round 2: drop ALL whitespace from both sides ("ICGV 07593" -> "ICGV07593")
strip_all_ws <- function(s) gsub("\\s+", "", s)
unmatched <- bridge[is.na(geno_name)]
geno_key_nows <- strip_all_ws(geno_key)
for (i in seq_len(nrow(unmatched))) {
  key <- strip_all_ws(unmatched$name_key[i])
  if (is.na(key) || nchar(key) < 3) next
  hit <- which(geno_key_nows == key)
  if (length(hit) >= 1) {
    bridge[T_code == unmatched$T_code[i] & cycle == unmatched$cycle[i],
           `:=`(geno_name = geno_names[hit[1]],
                match_method = "no_whitespace_exact")]
    next
  }
  # Last resort: substring of geno_key without whitespace
  hit2 <- grep(key, geno_key_nows, fixed = TRUE)
  if (length(hit2) >= 1) {
    bridge[T_code == unmatched$T_code[i] & cycle == unmatched$cycle[i],
           `:=`(geno_name = geno_names[hit2[1]],
                match_method = "no_whitespace_substring")]
  }
}

setcolorder(bridge, c("cycle", "T_code", "accession_canonical", "name_key",
                      "geno_name", "match_method"))
fwrite(bridge, file.path(OUT, "accession_bridge.tsv"), sep = "\t")

# Summary
summary_tab <- bridge[, .(
  n_T_codes  = .N,
  n_matched  = sum(!is.na(geno_name)),
  n_unmatched= sum(is.na(geno_name))
), by = cycle]
summary_tab[, pct_matched := round(100 * n_matched / n_T_codes, 1)]
fwrite(summary_tab, file.path(OUT, "match_summary.tsv"), sep = "\t")
print(summary_tab)

# Inspect a few representative unmatched cases for follow-up
unmatched_left <- bridge[is.na(geno_name)]
cat(sprintf("\nUnmatched T-codes: %d\n", nrow(unmatched_left)))
if (nrow(unmatched_left) > 0) {
  cat("Sample (up to 20):\n")
  print(head(unmatched_left[, .(cycle, T_code, accession_canonical, name_key)], 20))
}

cat(sprintf("\nBridge written: %s\n", file.path(OUT, "accession_bridge.tsv")))
