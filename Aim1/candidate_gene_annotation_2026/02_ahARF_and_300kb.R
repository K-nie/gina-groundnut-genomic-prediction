# 02_ahARF_and_300kb.R
# Author: Benjamin Narh-Madey
#
# Two refinements adopted from the recent peanut literature:
#
# 1. AhARF gene family check around our GWAS peaks. Lu et al. 2025
#    (Nat Genet, peanut pangenome) identified AhARF2-2 as the seed-size
#    master gene (275-bp deletion abolishes AhIAA13 + TOPLESS binding,
#    releases AhGRF5 inhibition, drives seed expansion). We check
#    whether AhARF family members lie inside our A03 distal or A01
#    ~7 Mb GWAS windows.
#
# 2. Narrow candidate-gene windows to +/- 300 kb (Oteng-Frimpong 2023
#    Front Plant Sci standard for African groundnut GWAS).

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "candidate_gene_annotation_2026")
GFF  <- file.path(OUT, "aradu_gene.gff3")

gff_lines <- readLines(GFF)
gene_lines <- grep("\tgene\t", gff_lines, value = TRUE)
parse_gene <- function(line) {
  p <- strsplit(line, "\t", fixed = TRUE)[[1]]
  chr <- sub("aradu\\.V14167\\.gnm1\\.", "", p[1])
  start <- as.integer(p[4]); end <- as.integer(p[5])
  attrs <- p[9]
  id_m <- regmatches(attrs, regexpr("ID=[^;]+", attrs))
  gene_id <- sub("ID=", "", id_m)
  note_m <- regmatches(attrs, regexpr("Note=[^;]*", attrs))
  note <- if (length(note_m) > 0) sub("Note=", "", note_m) else ""
  data.table(gene_id = gene_id, chr = chr, start = start, end = end, note = note)
}
genes <- rbindlist(lapply(gene_lines, parse_gene))
genes[, note := gsub("%2C", ",", note)]
genes[, note := gsub("%3B", ";", note)]
genes[, note := gsub("%3A", ":", note)]
genes[, note := gsub("%20", " ", note)]

# --- 1. AhARF / Auxin Response Factor genome-wide ----------------------------
arf_pat <- "auxin response factor|ARF|Auxin Response Factor"
arf_genes <- genes[grepl(arf_pat, note, ignore.case = TRUE)]
cat(sprintf("Aradu genome ARF-family genes detected: %d\n", nrow(arf_genes)))

# AhARF on A01 and A03
arf_A01 <- arf_genes[chr == "Aradu.A01"][order(start)]
arf_A03 <- arf_genes[chr == "Aradu.A03"][order(start)]
cat(sprintf("Aradu.A01 ARF genes: %d\n", nrow(arf_A01)))
cat(sprintf("Aradu.A03 ARF genes: %d\n", nrow(arf_A03)))

# Distance to our GWAS peaks
peak_A01 <- 7062568L; peak_A03 <- 123007478L

distance_to <- function(g, peak) {
  ifelse(g$start <= peak & g$end >= peak, 0L,
         pmin(abs(g$start - peak), abs(g$end - peak)))
}
arf_A01[, dist_to_A01_peak := distance_to(arf_A01, peak_A01)]
arf_A03[, dist_to_A03_peak := distance_to(arf_A03, peak_A03)]
arf_check <- rbind(arf_A01[, .(chr, gene_id, start, end, dist_to_peak = dist_to_A01_peak,
                                peak_label = "A01_PodWgt", note)],
                   arf_A03[, .(chr, gene_id, start, end, dist_to_peak = dist_to_A03_peak,
                                peak_label = "A03_SeedWgt", note)])
fwrite(arf_check[order(dist_to_peak)], file.path(OUT, "AhARF_distance_to_peaks.tsv"), sep = "\t")
cat("\n--- closest ARF genes to A01 + A03 peaks ---\n")
print(arf_check[order(dist_to_peak)][1:10,
                                       .(chr, gene_id,
                                          start_Mb = round(start / 1e6, 2),
                                          dist_Mb = round(dist_to_peak / 1e6, 2),
                                          peak_label,
                                          note = substr(note, 1, 60))])

# Any ARF within 1 Mb?
in_1Mb <- arf_check[dist_to_peak < 1e6]
cat(sprintf("\nARF genes within 1 Mb of either peak: %d\n", nrow(in_1Mb)))
if (nrow(in_1Mb) > 0) print(in_1Mb[, .(chr, gene_id, dist_kb = round(dist_to_peak / 1e3, 1),
                                        peak_label, note = substr(note, 1, 70))])

# --- 2. +/- 300 kb candidate windows -----------------------------------------
seed_kw <- c("auxin", "AUX", "IAA", "ARF", "indole",
             "sucrose", "sugar", "starch", "trehalose",
             "cell cycle", "cyclin", "kinesin", "CDK",
             "cotyledon", "seed", "embryo", "endosperm",
             "GA20", "gibberellin", "GASA",
             "trihelix", "transcription factor",
             "expansin", "EXP", "wall",
             "MADS", "AGAMOUS",
             "fatty acid", "FAD", "oleosin",
             "globulin", "albumin", "vicilin", "legumin",
             "TLP", "PEBP", "FT",
             "growth-regulating", "GRF",
             "histone", "chromatin")
pat <- paste(seed_kw, collapse = "|")

annotate_window <- function(chr_, peak, half_window, label) {
  ws <- peak - half_window; we <- peak + half_window
  hits <- genes[chr == chr_ & start <= we & end >= ws]
  hits[, candidate := grepl(pat, note, ignore.case = TRUE)]
  hits[, dist_to_peak_kb := round(pmin(abs(start - peak), abs(end - peak)) / 1e3, 1)]
  hits[start <= peak & end >= peak, dist_to_peak_kb := 0]
  hits[, window := label]
  setcolorder(hits, c("window","gene_id","chr","start","end","dist_to_peak_kb","candidate","note"))
  hits[order(dist_to_peak_kb)]
}
ann_A01 <- annotate_window("Aradu.A01", peak_A01, 300000L,
                            "A01_PodWgt_+/-300kb")
ann_A03 <- annotate_window("Aradu.A03", peak_A03, 300000L,
                            "A03_SeedWgt_+/-300kb")
all_300 <- rbind(ann_A01, ann_A03)
fwrite(all_300, file.path(OUT, "candidate_genes_300kb.tsv"), sep = "\t")
fwrite(all_300[candidate == TRUE],
       file.path(OUT, "candidate_genes_300kb_flagged.tsv"), sep = "\t")

cat(sprintf("\nGenes in A01 +/- 300 kb: %d (candidate seed-trait: %d)\n",
            nrow(ann_A01), sum(ann_A01$candidate)))
cat(sprintf("Genes in A03 +/- 300 kb: %d (candidate seed-trait: %d)\n",
            nrow(ann_A03), sum(ann_A03$candidate)))

cat("\n--- A01 +/- 300 kb candidate seed-trait genes ---\n")
print(ann_A01[candidate == TRUE,
              .(gene_id, dist_kb = dist_to_peak_kb, note = substr(note, 1, 70))])
cat("\n--- A03 +/- 300 kb candidate seed-trait genes ---\n")
print(ann_A03[candidate == TRUE,
              .(gene_id, dist_kb = dist_to_peak_kb, note = substr(note, 1, 70))])

cat(sprintf("\nOutputs in: %s\n", OUT))
