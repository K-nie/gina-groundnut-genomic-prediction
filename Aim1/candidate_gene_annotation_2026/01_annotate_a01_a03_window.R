# 01_annotate_a01_a03_window.R
# Author: Benjamin Narh-Madey
#
# Enumerate protein-coding genes within the LD half-decay window around
# the two top GWAS hits after K + 5 PC correction:
#   - SC SeedWgt: AX-147217820, Aradu.A03 at 123,007,478 bp
#   - LC PodWgt:  AX-176823812, Aradu.A01 at 7,062,568   bp
#
# Window: peak +/- 1 Mb. The Aradu.A01 LD half-decay does not drop
# below half within 5 Mb (see ld_decay_2026/), so the candidate-gene
# window for A01 is conservatively widened to 3 Mb in script
# inspection. A03 has 351 kb global half-decay, much tighter.
#
# Gene-level enrichment screened against curated seed-trait gene
# ontologies (AUX / IAA, sugar metabolism, cell-cycle,
# cotyledon-development, embryogenesis).

suppressPackageStartupMessages({
  library(data.table)
})

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "candidate_gene_annotation_2026")
GFF  <- file.path(OUT, "aradu_gene.gff3")
stopifnot(file.exists(GFF))

# Read gene rows only
gff_lines <- readLines(GFF)
gene_lines <- grep("\tgene\t", gff_lines, value = TRUE)
cat(sprintf("gene lines in GFF: %d\n", length(gene_lines)))

parse_gene <- function(line) {
  parts <- strsplit(line, "\t", fixed = TRUE)[[1]]
  chr   <- sub("aradu\\.V14167\\.gnm1\\.", "", parts[1])
  start <- as.integer(parts[4]); end <- as.integer(parts[5])
  strand <- parts[7]; attrs <- parts[9]
  id_match <- regmatches(attrs, regexpr("ID=[^;]+", attrs))
  gene_id <- sub("ID=", "", id_match)
  note_match <- regmatches(attrs, regexpr("Note=[^;]*", attrs))
  note <- if (length(note_match) > 0) sub("Note=", "", note_match) else ""
  data.table(gene_id = gene_id, chr = chr,
             start = start, end = end, strand = strand, note = note)
}

genes_dt <- rbindlist(lapply(gene_lines, parse_gene))
cat(sprintf("parsed %d gene records across %d chromosomes\n",
            nrow(genes_dt), uniqueN(genes_dt$chr)))

# Decode URL-encoded special characters in note for keyword search
genes_dt[, note := gsub("%2C", ",", note)]
genes_dt[, note := gsub("%3B", ";", note)]
genes_dt[, note := gsub("%3A", ":", note)]
genes_dt[, note := gsub("%2F", "/", note)]
genes_dt[, note := gsub("%20", " ", note)]

# Candidate windows
windows <- list(
  list(label = "A01_peak_PodWgt_LC", chr = "Aradu.A01",
       peak = 7062568L, half_window = 1500000L),
  list(label = "A03_peak_SeedWgt_SC", chr = "Aradu.A03",
       peak = 123007478L, half_window = 1000000L),
  list(label = "A01_peak_wider_LD", chr = "Aradu.A01",
       peak = 7062568L, half_window = 3000000L)
)

# Seed-trait candidate keywords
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

annotate_window <- function(w) {
  ws <- w$peak - w$half_window
  we <- w$peak + w$half_window
  hits <- genes_dt[chr == w$chr & start <= we & end >= ws]
  if (nrow(hits) == 0) return(NULL)
  pattern <- paste(seed_kw, collapse = "|")
  hits[, candidate := grepl(pattern, note, ignore.case = TRUE)]
  hits[, window := w$label]
  hits[, dist_to_peak_bp := pmin(abs(start - w$peak), abs(end - w$peak))]
  hits[start <= w$peak & end >= w$peak, dist_to_peak_bp := 0L]
  setcolorder(hits, c("window","gene_id","chr","start","end","strand",
                       "dist_to_peak_bp","candidate","note"))
  hits[order(dist_to_peak_bp)]
}

ann_list <- list()
for (w in windows) {
  cat(sprintf("\n--- %s (%s peak %d, +/- %d bp) ---\n",
              w$label, w$chr, w$peak, w$half_window))
  a <- annotate_window(w)
  if (is.null(a)) { cat("  no gene found\n"); next }
  cat(sprintf("  genes in window: %d, candidate seed-trait: %d\n",
              nrow(a), sum(a$candidate)))
  print(a[candidate == TRUE,
          .(gene_id, dist_kb = round(dist_to_peak_bp / 1e3, 1),
            note = substr(note, 1, 80))])
  ann_list[[w$label]] <- a
}
all_ann <- rbindlist(ann_list)
fwrite(all_ann, file.path(OUT, "candidate_genes_in_windows.tsv"), sep = "\t")
fwrite(all_ann[candidate == TRUE],
       file.path(OUT, "candidate_genes_flagged_seed_trait.tsv"), sep = "\t")

cat(sprintf("\nOutputs in: %s\n", OUT))
