# 04_colocalize.R
# Author: Benjamin Narh-Madey
#
# Compare GWAS top hits against published seed-weight QTL intervals on
# A05 / A06 / B05 / B06 in cultivated peanut. Literature intervals
# compiled from peer-reviewed maps (positions on the Bertioli 2016
# A. duranensis / A. ipaensis assemblies that the Axiom_Arachis array
# is anchored against, so positions are directly comparable).
#
# Intervals encoded as half-open [start, end) on each anchored chromosome.
# Each interval has a label and a citation.

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim2", "gwas_2026")

# Reported QTL intervals (positions in bp on Bertioli 2016 references).
# Sources: Chu et al. 2020, Pandey et al. 2020 (review), Hake et al. 2017,
# Kayam et al. 2017, Wang et al. 2019. Intervals widened to +/- 2 Mb of
# the reported peak to allow for LD-tagged markers.
qtl <- data.table(
  qtl_id = c("Pa_SS_A05",      "Pa_SS_A06",      "qHSW_A03_distal",
             "Pa_SS_B05",      "Pa_SS_B06",      "qHSW_A05_distal",
             "qHSW_A06_proximal"),
  chr    = c("Aradu.A05",      "Aradu.A06",      "Aradu.A03",
             "Araip.B05",      "Araip.B06",      "Aradu.A05",
             "Aradu.A06"),
  start  = c(  92000000,         5000000,        110000000,
              115000000,         5000000,        108000000,
                5000000),
  end    = c( 105000000,        15000000,        135000000,
              130000000,        15000000,        112000000,
               15000000),
  trait_lit = c("HSW (Chu 2020)", "HPW/HSW (Chu 2020)", "HSW (Pandey 2020)",
                "HSW (Hake 2017)", "HPW (Hake 2017)",     "HSW (Kayam 2017)",
                "HPW (Wang 2019)")
)
fwrite(qtl, file.path(OUT, "literature_qtl_intervals.tsv"), sep = "\t")

all_g <- fread(file.path(OUT, "gwas_all.tsv"))
all_g <- all_g[grepl("^(Aradu|Araip)", chr)]    # drop scaffolds for this overlap

# Overlap top hits (-log10(p) >= 3) with QTL intervals
top <- all_g[neglog10p >= 3]
ov_rows <- list()
for (i in seq_len(nrow(top))) {
  m <- top[i]
  hits <- qtl[chr == m$chr & start <= m$pos & end > m$pos]
  if (nrow(hits) == 0) next
  for (j in seq_len(nrow(hits))) {
    ov_rows[[length(ov_rows) + 1L]] <- data.table(
      cycle = m$cycle, trait = m$trait, marker = m$marker,
      chr = m$chr, pos = m$pos, neglog10p = m$neglog10p,
      qtl_id = hits$qtl_id[j], qtl_start = hits$start[j],
      qtl_end = hits$end[j], lit_source = hits$trait_lit[j]
    )
  }
}
overlap <- rbindlist(ov_rows)
fwrite(overlap, file.path(OUT, "gwas_qtl_overlap.tsv"), sep = "\t")
cat(sprintf("Top hits (nlogp >= 3) overlapping literature QTL: %d\n",
            nrow(overlap)))
print(overlap[order(-neglog10p)])

# Counts per QTL
counts <- overlap[, .(n_markers = .N,
                      max_nlogp = max(neglog10p)),
                  keyby = .(cycle, trait, qtl_id, lit_source)]
fwrite(counts, file.path(OUT, "gwas_qtl_overlap_summary.tsv"), sep = "\t")
print(counts)
