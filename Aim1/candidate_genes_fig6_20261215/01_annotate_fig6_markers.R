# 01_annotate_fig6_markers.R
# Author: Benjamin Narh-Madey
#
# Gene context for the markers that cross the Bonferroni threshold in the
# multi-locus scans (Figure 6). Method follows
# Aim1/candidate_genes_reanalysis_20261127, which this extends from 7 loci to
# the full set of threshold-crossing markers.
#
# The marker set is derived here from the GAPIT output rather than typed in, so
# it cannot drift from the figure. Positions are on the gnm1 diploid assemblies,
# A subgenome on A. duranensis V14167 and B subgenome on A. ipaensis K30076,
# which is the assembly the GINA call set was built against.
#
# A gene listed here is a position neighbour, not a demonstrated cause. No
# orthology, BLAST, expression or fine-mapping step was run.
suppressPackageStartupMessages(library(data.table))

P    <- "."
HERE <- file.path(P, "Aim1", "candidate_genes_fig6_20261215")
ADUR <- file.path(P, "Aim1", "candidate_gene_annotation_2026", "aradu_gene.gff3")
AIPA <- file.path(P, "Aim1", "candidate_genes_reanalysis_20261127",
                  "araip_annotation_download",
                  "araip.K30076.gnm1.ann1.J37m.gene_models_main.gff3.gz")
W <- 5e5   # +/- 500 kb, about the within-subspecies LD half-decay (441-731 kb)

# ---- the threshold-crossing markers, rebuilt from the scan output ----
ml <- fread(file.path(P, "Aim2", "gwas_pooled_20261126", "gapit_blink_farmcpu_all.tsv"))
ml[, chrom := ifelse(chr_num <= 10, sprintf("A%02d", chr_num), sprintf("B%02d", chr_num - 10))]
BONF <- -log10(0.05 / uniqueN(ml$marker))
top  <- ml[order(-nlogp), head(.SD, 3), by = .(trait, model)]
sig  <- top[nlogp > BONF]
stopifnot(nrow(top) == 30, nrow(sig) == 23)
cat(sprintf("markers %d | Bonferroni -log10 p %.3f | crossing %d of %d\n",
            uniqueN(ml$marker), BONF, nrow(sig), nrow(top)))

# ---- gene models ----
read_gff <- function(path, gz, strip) {
  cmd <- if (gz) paste("gunzip -c", shQuote(path), "| grep -v '^#'") else paste("grep -v '^#'", shQuote(path))
  g <- fread(cmd = cmd, header = FALSE, sep = "\t", quote = "")[V3 == "gene"]
  g[, chr := sub(strip, "", V1)]
  g[, gene := sub(".*Name=([^;]+).*", "\\1", V9)]
  g[, note := ""]
  g[grepl("Note=", V9), note := URLdecode(sub(".*Note=([^;]*).*", "\\1", V9))]
  g[, .(chr, gene, start = V4, end = V5, note)]
}
ga <- read_gff(ADUR, FALSE, "^aradu\\.V14167\\.gnm1\\.")
gb <- read_gff(AIPA, TRUE,  "^araip\\.K30076\\.gnm1\\.")
gff <- rbind(ga, gb)
cat(sprintf("gene models: A %d, B %d\n", nrow(ga), nrow(gb)))

# Families with a published link to seed size or to disease resistance. The flag
# marks a hypothesis worth following, never a conclusion.
seed_kw <- paste("expansin", "cytochrome P450 78A", "KLUH", "auxin response factor",
                 "growth-regulating factor", "DA1", "BIG BROTHER", "MINI3", "HAIKU",
                 "TTG2", "APETALA", "AP2/ERF", "cell wall invertase", "SWEET",
                 "sucrose transporter", "cyclin", "MADS-box", sep = "|")
dis_kw <- paste("NB-ARC", "LRR", "leucine-rich repeat", "disease resistance", "TIR",
                "receptor.like kinase", "chitinase", "pathogenesis", "WRKY",
                "thaumatin", "EDS1", "PR-", sep = "|")
is_seed <- function(x) grepl(seed_kw, x, ignore.case = TRUE)
is_dis  <- function(x) grepl(dis_kw,  x, ignore.case = TRUE)

trait_lab <- c(Hundred_SeedWgt_g = "Hundred-seed weight", Hundred_PodWgt_g = "Hundred-pod weight",
               ELS_SV = "ELS", LLS_SV = "LLS", RS_SV = "Rust")
short <- function(n) {
  n <- sub(";.*", "", n)                       # drop the IPR / GO tail
  n <- sub("\\s*%3B.*", "", n)
  n <- trimws(sub("^(Protein |Putative )", "", n))
  ifelse(n == "", "no functional note", n)
}

ann <- rbindlist(lapply(seq_len(nrow(sig)), function(i) {
  m <- sig[i]
  win <- gff[chr == paste0(ifelse(substr(m$chrom, 1, 1) == "A", "Aradu.", "Araip."), m$chrom) &
               end >= m$pos - W & start <= m$pos + W]
  if (!nrow(win)) return(data.table(marker = m$marker, trait = trait_lab[m$trait], model = m$model,
                                    chrom = m$chrom, pos = m$pos, nlogp = m$nlogp,
                                    n_genes = 0L, gene = NA_character_, dist_kb = NA_real_,
                                    within_gene = NA, fn = NA_character_, flagged = ""))
  win[, dist := fifelse(start > m$pos, start - m$pos, fifelse(end < m$pos, m$pos - end, 0))]
  setorder(win, dist)
  near <- win[1]
  fl <- win[is_seed(note) | is_dis(note)]
  setorder(fl, dist)
  flagged <- if (nrow(fl)) paste(sprintf("%s (%s, %.0f kb)", fl$gene, short(fl$note), fl$dist / 1e3)[seq_len(min(3, nrow(fl)))], collapse = "; ") else ""
  data.table(marker = m$marker, trait = trait_lab[m$trait], model = m$model, chrom = m$chrom,
             pos = m$pos, nlogp = round(m$nlogp, 2), n_genes = nrow(win), gene = near$gene,
             dist_kb = round(near$dist / 1e3, 1), within_gene = near$dist == 0,
             fn = short(near$note), flagged = flagged)
}))
setorder(ann, trait, -nlogp)
fwrite(ann, file.path(HERE, "fig6_marker_annotation.tsv"), sep = "\t")

cat("\nmarkers inside a gene:", sum(ann$within_gene, na.rm = TRUE), "of", nrow(ann), "\n")
cat("markers with a flagged family within 500 kb:", sum(ann$flagged != ""), "\n")
cat("genes per window: median", median(ann$n_genes), "range", paste(range(ann$n_genes), collapse = "-"), "\n\n")
options(width = 250)
print(ann[, .(trait, marker, chrom, nlogp, gene, dist_kb, within_gene, fn = substr(fn, 1, 60))])
writeLines(capture.output(sessionInfo()), file.path(HERE, "sessionInfo.txt"))
