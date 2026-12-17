# 01_correct_bridge.R
# Author: Benjamin Narh-Madey
#
# Corrects the trial-entry -> genotype bridge (Aim2/gs_feasibility_2026/
# accession_bridge.tsv). The original bridge matched on a normalised name key
# and a fuzzy substring rule. Two faults:
#  (1) Shared varieties exist in programme-specific versions in the genotyped
#      panel (e.g. 55-437 from Mali, Niger, Senegal, Ghana I and II; Condé et
#      al. 2023 report that these versions differ genetically). The key match
#      collapsed several trial entries onto one version.
#  (2) Two fuzzy matches were wrong (LC T30 "69-101" -> Mz-101 NPP 13006;
#      SC T10 "GHA-L27" -> Sen-PrecoL27).
# Rule applied here: a match is kept only if the programme prefix of the trial
# entry (MAL, NIG, SEN, GHA, GHALL, OUG, MWI, MZG, ZAM, TOG) agrees with the
# programme of the genotyped accession. If the trial name carries a programme
# prefix and the panel has the same variety from that programme, re-point to
# it; if the panel has no version from that programme, the entry is unmatched.
suppressPackageStartupMessages(library(data.table))
P   <- "."
OUT <- file.path(P, "Aim2", "accession_bridge_corrected_20261126")
b  <- fread(file.path(P, "Aim2", "gs_feasibility_2026", "accession_bridge.tsv"))
nm <- readRDS(file.path(P, "Aim1", "reproducibility_2026", "genotfinal.rds"))$accessions

trial_prog <- function(x) {
  p <- toupper(sub("^([A-Za-z]+).*$", "\\1", x))
  map <- c(MAL = "Ml", NIG = "Ng", SEN = "Sn", GHA = "Gh1", GHALL = "Gh2", GHAII = "Gh2", OUG = "Ug",
           MWI = "Mlw", MZG = "Mz", ZAM = "Zam", TOG = "Tg")
  unname(map[p])
}
geno_prog <- function(g) sub("^([A-Za-z]+[0-9]?)-.*$", "\\1", g)
key <- function(x) toupper(gsub("[^A-Za-z0-9]", "", sub("^[A-Za-z]+-", "", x)))
gkey <- function(g) toupper(gsub("[^A-Za-z0-9]", "", sub("^[A-Za-z0-9]+-[0-9]+_ ?[A-Za-z]+-", "", g)))
gk <- data.table(geno = nm, prog = geno_prog(nm), k = gkey(nm))

b[, tprog := trial_prog(accession_canonical)]
b[, gprog := ifelse(is.na(geno_name) | geno_name == "", NA_character_, geno_prog(geno_name))]
b[, geno_name_corrected := geno_name]; b[, correction := ""]
for (i in seq_len(nrow(b))) {
  if (is.na(b$tprog[i]) || is.na(b$gprog[i])) next
  if (b$tprog[i] == b$gprog[i]) next
  cand <- gk[prog == b$tprog[i] & k == key(b$accession_canonical[i])]
  if (nrow(cand) == 1) { b$geno_name_corrected[i] <- cand$geno; b$correction[i] <- "re-pointed to same-programme version" }
  else { b$geno_name_corrected[i] <- ""; b$correction[i] <- "no same-programme version genotyped: unmatched" }
}
# manual fixes for the two wrong fuzzy matches
b[cycle == "LC" & T_code == "T30", `:=`(geno_name_corrected = "", correction = "fuzzy match wrong; unprefixed 69-101, programme unknown (SEN-69-101 is a separate entry, T22): unmatched")]
b[cycle == "SC" & T_code == "T10", `:=`(geno_name_corrected = "", correction = "fuzzy match wrong (GHA-L27 is not PrecoL27); no Ghanaian L27 genotyped: unmatched")]
# LC T12 (2 Dec 2026): absent from the original bridge because its season-1
# label carries a zero for the letter O ("0UG-ICGV SM 10034"; season 2
# "OUG-ICGV SM 10034"). Same programme (Uganda) and one genotyped version.
if (!nrow(b[cycle == "LC" & T_code == "T12"])) b <- rbind(b, data.table(cycle = "LC", T_code = "T12", accession_canonical = "OUG-ICGV SM 10034"), fill = TRUE)
b[cycle == "LC" & T_code == "T12", `:=`(tprog = "Ug", gprog = "Ug", geno_name_corrected = "Ug-129_Oug-ICGV SM 10034",
  correction = "season-1 label typo (0UG for OUG); matched to the Ugandan ICGV SM 10034")]
stopifnot(all(b[geno_name_corrected != ""]$geno_name_corrected %in% nm))
fwrite(b, file.path(OUT, "accession_bridge_corrected.tsv"), sep = "\t")
ch <- b[correction != "", .(cycle, T_code, accession_canonical, geno_name_old = geno_name, geno_name_corrected, correction)]
fwrite(ch, file.path(OUT, "bridge_changes.tsv"), sep = "\t")
options(width = 200); print(ch)
cat("matched per cycle (old vs corrected):\n")
print(b[, .(old = sum(!is.na(geno_name) & geno_name != ""), corrected = sum(geno_name_corrected != "")), by = cycle])
cat("duplicate genotype mappings left:", b[geno_name_corrected != "", .N, by = .(cycle, geno_name_corrected)][N > 1, .N], "\n")
cat("distinct genotyped lines with phenotypes:", uniqueN(b[geno_name_corrected != ""]$geno_name_corrected), "\n")
