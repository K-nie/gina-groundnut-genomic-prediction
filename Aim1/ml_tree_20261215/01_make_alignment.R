# Build the alignments that the maximum-likelihood tree is inferred from.
# Author: Benjamin Narh-Madey
#
# The 8,429 array markers carry no recorded reference and alternate base, only a
# 0/1/2 dosage. Two states are therefore encoded as two arbitrary bases (A and C)
# with the heterozygote as the IUPAC ambiguity M, which is what the substitution
# model sees. Nothing downstream depends on which two bases were picked.

suppressPackageStartupMessages({ library(data.table) })

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "ml_tree_20261215")

g   <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
geno <- g$genotfinal
stopifnot(dim(geno) == c(1049, 8429))

# Marker positions come from the raw matrix, whose first three columns are the
# probeset id, the chromosome and the start.
map <- fread(file.path(PROJ, "AfricaGermplasmAllTogetherNumerical2.txt"),
             select = 1:3, na.strings = "-1")
setnames(map, c("probeset_id", "chr", "start"))
map <- map[match(colnames(geno), probeset_id)]
stopifnot(!anyNA(map$probeset_id), identical(map$probeset_id, colnames(geno)))

# +ASC conditions the likelihood on the site being variable, so any marker that is
# monomorphic in this panel has to go or IQ-TREE refuses the alignment.
# A site is kept only if both homozygous classes are called somewhere in the panel.
# Coding the heterozygote as the ambiguity M means a site holding only 0 and 1 is
# compatible with every accession being A, so IQ-TREE counts it invariant and +ASC
# refuses the alignment. Requiring 0 and 2 makes variability unambiguous.
has0 <- apply(geno, 2, function(x) any(x == 0, na.rm = TRUE))
has2 <- apply(geno, 2, function(x) any(x == 2, na.rm = TRUE))
keep <- has0 & has2
cat(sprintf("markers: %d total, %d with both homozygotes kept, %d dropped\n",
            ncol(geno), sum(keep), sum(!keep)))
geno <- geno[, keep, drop = FALSE]
map  <- map[keep]

code <- c("0" = "A", "1" = "M", "2" = "C")
write_fasta <- function(mat, path) {
  ch <- matrix(code[as.character(mat)], nrow = nrow(mat))
  ch[is.na(ch)] <- "N"
  seqs <- apply(ch, 1, paste, collapse = "")
  # IQ-TREE splits names on whitespace, so the accession name is sanitised here and
  # mapped back from the key file at render time.
  writeLines(as.vector(rbind(paste0(">", sprintf("s%04d", seq_len(nrow(mat)))), seqs)), path)
}

key <- data.table(id = sprintf("s%04d", seq_len(nrow(geno))), accession = rownames(geno))
fwrite(key, file.path(OUT, "tip_key.tsv"), sep = "\t")

write_fasta(geno, file.path(OUT, "all_markers.fasta"))
a <- grepl("^Aradu\\.A", map$chr); b <- grepl("^Araip\\.B", map$chr)
cat(sprintf("A subgenome %d markers, B subgenome %d, unplaced scaffolds %d\n",
            sum(a), sum(b), sum(!a & !b)))
write_fasta(geno[, a, drop = FALSE], file.path(OUT, "A_subgenome.fasta"))
write_fasta(geno[, b, drop = FALSE], file.path(OUT, "B_subgenome.fasta"))

fwrite(map[, .(probeset_id, chr, start)], file.path(OUT, "marker_map_used.tsv"), sep = "\t")
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo_01.txt"))
cat("done\n")
