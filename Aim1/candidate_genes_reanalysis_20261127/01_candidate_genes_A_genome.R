# 01_candidate_genes_A_genome.R
# Author: Benjamin Narh-Madey
#
# Analysis 8 (part A): gene models near the A-subgenome candidate loci from the
# pooled GWAS (Aim2/gwas_pooled_20261126). B-subgenome loci (B07, B01, B08)
# need the A. ipaensis K30076 annotation, which is not on disk.
# Loci: AX-177639781 Aradu.A08 48,339,418 (seed + pod weight);
#       AX-147217820 Aradu.A03 123,007,478 (seed weight, BLINK);
#       AX-176819342 Aradu.A01 106,352,235 (rust severity).
# Window: +/- 500 kb, about the within-subspecies LD half-decay
# (441-731 kb in C2 and C1; Aim1/ld_decay_2026). All gene models in the
# window are listed with their PeanutBase functional note; a keyword flag marks
# families with a published role in seed size (cell expansion / cell number
# regulators) or disease resistance (NB-ARC / LRR / receptor kinases). Flags
# are hypotheses, not evidence.
suppressPackageStartupMessages(library(data.table))
P   <- "."
OUT <- file.path(P, "Aim1", "candidate_genes_reanalysis_20261127")
gff <- fread(cmd = paste("grep -v '^#'", shQuote(file.path(P, "Aim1", "candidate_gene_annotation_2026", "aradu_gene.gff3"))), header = FALSE, sep = "\t", quote = "")
gff <- gff[V3 == "gene"]
gff[, chr := sub("^aradu\\.V14167\\.gnm1\\.", "", V1)]
cat("chromosome names in GFF:", paste(head(unique(gff$chr), 12), collapse = ", "), "\n")
gff[, `:=`(gene = sub(".*Name=([^;]+).*", "\\1", V9), note = URLdecode(sub(".*Note=([^;]*).*", "\\1", V9)))]
gff[!grepl("Note=", V9), note := ""]
loci <- data.table(locus = c("A08_seed_pod", "A03_seed", "A01_rust"), marker = c("AX-177639781", "AX-147217820", "AX-176819342"),
                   chr = c("Aradu.A08", "Aradu.A03", "Aradu.A01"), pos = c(48339418, 123007478, 106352235))
W <- 5e5
seed_kw <- "expansin|cytochrome P450 78A|KLUH|auxin response factor|growth-regulating factor|DA1|BIG BROTHER|MINI3|HAIKU|TTG2|APETALA|AP2/ERF|cell wall invertase|SWEET|sucrose transporter|cyclin|MADS-box"
dis_kw  <- "NB-ARC|LRR|leucine-rich repeat|disease resistance|TIR|receptor.like kinase|chitinase|pathogenesis|WRKY|thaumatin|EDS1|PR-"
out <- rbindlist(lapply(seq_len(nrow(loci)), function(i) {
  g <- gff[chr == loci$chr[i] & V5 >= loci$pos[i] - W & V4 <= loci$pos[i] + W]
  if (!nrow(g)) return(NULL)
  g[, .(locus = loci$locus[i], marker = loci$marker[i], chr, gene, start = V4, end = V5,
        dist_to_marker_kb = round(ifelse(V4 > loci$pos[i], V4 - loci$pos[i], ifelse(V5 < loci$pos[i], loci$pos[i] - V5, 0)) / 1e3, 1),
        flag = fifelse(grepl(seed_kw, note, ignore.case = TRUE), "seed-size family", fifelse(grepl(dis_kw, note, ignore.case = TRUE), "resistance family", "")),
        note = substr(note, 1, 160))]
}))
setorder(out, locus, dist_to_marker_kb)
fwrite(out, file.path(OUT, "candidate_genes_A_genome_500kb.tsv"), sep = "\t")
print(out[, .(n_genes = .N, n_seed_flag = sum(flag == "seed-size family"), n_res_flag = sum(flag == "resistance family")), by = locus])
options(width = 220); print(out[flag != "" | dist_to_marker_kb < 30, .(locus, gene, dist_to_marker_kb, flag, note = substr(note, 1, 90))])
