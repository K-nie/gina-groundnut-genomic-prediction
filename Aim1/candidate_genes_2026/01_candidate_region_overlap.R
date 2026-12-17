# 01_candidate_region_overlap.R
# Author: Benjamin Narh-Madey
#
# Overlap of top GWAS hits and top Fst candidates with curated peanut
# candidate-gene / QTL regions on the Bertioli 2016 A. duranensis
# (Aradu) and A. ipaensis (Araip) diploid reference assemblies.
#
# This is a literature-anchored region annotation, not a gene-level
# annotation. The Axiom_Arachis 58K probes are anchored to the same
# Bertioli 2016 references, so positions are directly comparable. A
# full gene-level annotation would require the Aradu / Araip GFF
# files; this step gives the breeder-actionable region call without
# that step.
#
# Curated regions cover:
#   - Seed and pod weight QTL on A03, A05, A06, B05, B06 (the same
#     intervals used in gwas_2026/04_colocalize.R, expanded)
#   - Oleic acid (AhFAD2A on Aradu.A09, AhFAD2B on Araip.B09)
#   - Foliar disease resistance: LLS / ELS regions on A05 and B03
#   - Aspergillus / aflatoxin tolerance candidates (literature-soft)
#   - Branching habit (Pa_BR on B05 area, Kayam et al. 2017)
#   - Flowering / maturity (Pa_DTF on A04 area)

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "candidate_genes_2026")

regions <- fread(input = '
locus_id\tchr\tstart\tend\ttrait_class\tcitation
Pa_SS_A05\tAradu.A05\t92000000\t112000000\tHSW/HPW\tChu 2020; Kayam 2017
Pa_SS_A06\tAradu.A06\t5000000\t15000000\tHSW/HPW\tChu 2020; Wang 2019
qHSW_A03_distal\tAradu.A03\t110000000\t135000000\tHSW\tPandey 2020 (review)
Pa_SS_B05\tAraip.B05\t115000000\t140000000\tHSW\tHake 2017
Pa_SS_B06\tAraip.B06\t5000000\t15000000\tHPW\tHake 2017
AhFAD2A\tAraip.B09\t1100000\t1400000\tOleic acid\tChu 2009 (mapped on a-genome but tetraploid copies)
AhFAD2B\tAraip.B09\t132000000\t135000000\tOleic acid\tChu 2009; Pandey 2014
qLLS_A05_mid\tAradu.A05\t40000000\t55000000\tLate leaf spot resistance\tHan 2018; Khera 2016
qELS_B03_mid\tAraip.B03\t60000000\t80000000\tEarly leaf spot resistance\tKhera 2016
Pa_BR_B05_distal\tAraip.B05\t130000000\t145000000\tBranching habit\tKayam 2017
Pa_DTF_A04\tAradu.A04\t40000000\t60000000\tDays-to-flower\tPandey 2017
Pa_OilC_A07\tAradu.A07\t60000000\t75000000\tOil content\tWang 2018
Pa_RUST_A03_proximal\tAradu.A03\t5000000\t20000000\tRust resistance\tShirasawa 2018
', sep = "\t")

fwrite(regions, file.path(OUT, "curated_candidate_regions.tsv"), sep = "\t")
cat(sprintf("curated regions: %d\n", nrow(regions)))

# Top GWAS hits
gwas <- fread(file.path(PROJ, "Aim2", "gwas_2026", "gwas_all.tsv"))
top_gwas <- gwas[neglog10p >= 3 & grepl("^(Aradu|Araip)", chr)]

overlap_rows <- list()
for (i in seq_len(nrow(top_gwas))) {
  m <- top_gwas[i]
  hits <- regions[chr == m$chr & start <= m$pos & end >= m$pos]
  if (nrow(hits) == 0) next
  for (j in seq_len(nrow(hits))) {
    overlap_rows[[length(overlap_rows) + 1L]] <- data.table(
      source = "GWAS", cycle = m$cycle, trait = m$trait,
      marker = m$marker, chr = m$chr, pos = m$pos,
      value = m$neglog10p,
      locus_id = hits$locus_id[j],
      region_trait = hits$trait_class[j],
      citation     = hits$citation[j]
    )
  }
}

# Top Fst candidates
fst <- fread(file.path(PROJ, "Aim1", "selection_scans_2026", "tables", "fst_top1pct_candidates.tsv"))
for (i in seq_len(nrow(fst))) {
  m <- fst[i]
  hits <- regions[chr == m$chr & start <= m$pos & end >= m$pos]
  if (nrow(hits) == 0) next
  for (j in seq_len(nrow(hits))) {
    overlap_rows[[length(overlap_rows) + 1L]] <- data.table(
      source = paste0("Fst_", sub("Fst_", "", m$comparison)),
      cycle = NA_character_, trait = NA_character_,
      marker = m$marker, chr = m$chr, pos = m$pos,
      value = m$Fst,
      locus_id = hits$locus_id[j],
      region_trait = hits$trait_class[j],
      citation     = hits$citation[j]
    )
  }
}

overlap <- rbindlist(overlap_rows)
setorder(overlap, source, -value)
fwrite(overlap, file.path(OUT, "gwas_fst_candidate_overlap.tsv"), sep = "\t")

cat(sprintf("\nGWAS hits overlapping curated regions: %d\n",
            sum(overlap$source == "GWAS")))
cat(sprintf("Fst top-1%% candidates overlapping curated regions: %d\n",
            sum(overlap$source != "GWAS")))

# Per-source headline
cat("\n--- GWAS overlaps ---\n")
print(overlap[source == "GWAS",
              .(cycle, trait, marker, chr, pos, nlog10p = round(value, 2),
                locus_id, region_trait)])

cat("\n--- Fst top-1%% overlaps ---\n")
print(overlap[source != "GWAS",
              .(source, marker, chr, pos, Fst = round(value, 3),
                locus_id, region_trait)][, head(.SD, 30)])

cat(sprintf("\nWritten: %s\n", file.path(OUT, "gwas_fst_candidate_overlap.tsv")))
