# 01_drought_allele_shift.R
# Author: Benjamin Narh-Madey
#
# Reviewer-requested (documented) test of the claim that drought-response alleles
# shift in frequency in the Senegalese material. The claim, as originally written,
# had no documented method. Here we define the analysis explicitly and, crucially,
# test whether any Senegal frequency shift is driven by the 111 interspecific
# biparental C3 lines rather than by drought adaptation of the cultivated pool.
#
# Drought-gene anchors (A. duranensis 'Aradu' reference, aradu_gene.gff3):
#   DREB2 (DRE-binding protein 2D2)   Aradu.A03  127,794,437-127,796,355
#   NCED4 (9-cis-epoxycarotenoid dioxygenase 4, ABA biosynthesis) Aradu.A05 3,031,086-3,033,136
#   DREB  (dehydration-responsive element-binding protein) Aradu.A08 45,241,418-45,242,594
#   DREB3-like                         Aradu.A09  3,071,354-3,072,031
# NB: ERF7 could NOT be uniquely resolved (89 ethylene-responsive genes in the
#     annotation carry no ERF7 ortholog label); it is therefore excluded.
#
# Drought markers = Axiom array markers within +/- WINDOW bp of a gene midpoint.
# For each drought marker we compute the ALT-allele frequency in:
#   C1, C2, C3 (K=3 dominant cluster), Senegal_full (n=171),
#   Senegal_noC3 (n=60), and Rest (all non-Senegal).
# Contrasts (per SNP allele-count Fisher test + delta freq):
#   (i)  Senegal_full  vs Rest   -- the apparent shift
#   (ii) Senegal_noC3  vs Rest   -- shift after removing interspecific lines
#   (iii)C3            vs (C1+C2) -- the interspecific effect
# Genome-wide baseline: same delta-freq contrasts across ALL 8,429 markers, so
# drought markers can be placed as a percentile of the genome-wide distribution.

suppressPackageStartupMessages({ library(data.table) })

PROJ <- Sys.getenv("GINA_ROOT", unset = ".")
OUT  <- file.path(PROJ, "Aim1", "drought_alleles_2026")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
WINDOW <- 250000L

gf <- readRDS(file.path(PROJ, "Aim1", "reproducibility_2026", "genotfinal.rds"))
G <- gf$genotfinal; acc <- gf$accessions
map <- fread(file.path(PROJ, "Aim2", "gwas_2026", "marker_map.tsv"))
map <- map[match(colnames(G), marker)]

# groups
Q3 <- fread(file.path(PROJ, "Aim1", "structure_2026", "Q_K3.tsv"))
Q3 <- Q3[match(acc, name)]
domK3 <- apply(as.matrix(Q3[, .(Q1,Q2,Q3)]), 1, which.max)
country_code <- c(Gh1="Ghana 1",Gh2="Ghana 2",Ml="Mali",Mlw="Malawi",Mz="Mozambique",
                  Ng="Niger",Sn="Senegal",Tg="Togo",Ug="Uganda",Zam="Zambia")
meta <- fread(file.path(PROJ, "indiv_information.txt"), na.strings="-")
setnames(meta,"Genot_header","name"); meta[, country := country_code[Country]]
meta <- meta[match(acc, name)]
is_sen <- meta$country == "Senegal"
is_c3  <- domK3 == 3L

cat(sprintf("n=%d | Senegal=%d | C3=%d | Senegal&C3=%d | Senegal_noC3=%d\n",
            length(acc), sum(is_sen), sum(is_c3), sum(is_sen&is_c3), sum(is_sen&!is_c3)))

# allele frequency helper (ALT-dosage freq)
altfreq <- function(mat_rows) {
  d <- G[mat_rows, , drop=FALSE]; colMeans(d, na.rm=TRUE)/2
}
# allele counts for Fisher: (alt, ref) per group at one marker
fisher_shift <- function(v_a, v_b) {
  # v_a, v_b: integer dosage vectors (0/1/2, NA) for a single marker
  na <- 2*sum(!is.na(v_a)); ra <- sum(v_a, na.rm=TRUE)          # alt count grp a
  nb <- 2*sum(!is.na(v_b)); rb <- sum(v_b, na.rm=TRUE)
  m <- matrix(c(ra, na-ra, rb, nb-rb), nrow=2)
  p <- tryCatch(fisher.test(m)$p.value, error=function(e) NA_real_)
  c(fa = ra/na, fb = rb/nb, p = p)
}

# --- define drought markers -------------------------------------------------
genes <- data.table(
  gene = c("DREB2","NCED4","DREB","DREB3-like"),
  chr  = c("Aradu.A03","Aradu.A05","Aradu.A08","Aradu.A09"),
  mid  = c((127794437+127796355)/2,(3031086+3033136)/2,
           (45241418+45242594)/2,(3071354+3072031)/2))
dm <- rbindlist(lapply(seq_len(nrow(genes)), function(i){
  g <- genes[i]; w <- map[chr==g$chr & abs(pos-g$mid)<=WINDOW]
  if (nrow(w)==0) return(NULL)
  w[, `:=`(gene=g$gene, dist_to_gene=as.integer(pos-g$mid))]; w }))
cat(sprintf("drought markers within +/-%d bp: %d across %d genes\n",
            WINDOW, nrow(dm), length(unique(dm$gene)))); print(dm[, .N, by=gene])
fwrite(dm, file.path(OUT,"drought_markers.tsv"), sep="\t")

# --- per-marker contrasts on drought markers --------------------------------
mi <- match(dm$marker, colnames(G))
rows_sen <- which(is_sen); rows_senNo <- which(is_sen & !is_c3)
rows_rest <- which(!is_sen); rows_c3 <- which(is_c3); rows_c12 <- which(!is_c3)
per <- rbindlist(lapply(seq_along(mi), function(j){
  col <- G[, mi[j]]
  s1 <- fisher_shift(col[rows_sen],   col[rows_rest])
  s2 <- fisher_shift(col[rows_senNo], col[rows_rest])
  s3 <- fisher_shift(col[rows_c3],    col[rows_c12])
  data.table(marker=dm$marker[j], gene=dm$gene[j], chr=dm$chr[j], pos=dm$pos[j],
             f_SenFull=round(s1["fa"],3), f_Rest=round(s1["fb"],3),
             dFreq_SenFull_vs_Rest=round(s1["fa"]-s1["fb"],3), p_SenFull=s1["p"],
             f_SenNoC3=round(s2["fa"],3),
             dFreq_SenNoC3_vs_Rest=round(s2["fa"]-s2["fb"],3), p_SenNoC3=s2["p"],
             f_C3=round(s3["fa"],3), f_C12=round(s3["fb"],3),
             dFreq_C3_vs_C12=round(s3["fa"]-s3["fb"],3), p_C3=s3["p"]) }))
fwrite(per, file.path(OUT,"drought_marker_shift_tests.tsv"), sep="\t")

# --- genome-wide baseline for the same three contrasts ----------------------
f_sen  <- altfreq(rows_sen);   f_senNo <- altfreq(rows_senNo)
f_rest <- altfreq(rows_rest);  f_c3 <- altfreq(rows_c3); f_c12 <- altfreq(rows_c12)
gw <- data.table(marker=colnames(G),
                 d_SenFull = abs(f_sen  - f_rest),
                 d_SenNoC3 = abs(f_senNo- f_rest),
                 d_C3      = abs(f_c3   - f_c12))
pct <- function(x, ref) round(100*mean(ref <= x, na.rm=TRUE),1)
dm_gw <- gw[marker %in% dm$marker]
summ <- data.table(
  contrast = c("Senegal_full_vs_Rest","Senegal_noC3_vs_Rest","C3_vs_C12"),
  mean_absDelta_drought = c(mean(dm_gw$d_SenFull), mean(dm_gw$d_SenNoC3), mean(dm_gw$d_C3)),
  mean_absDelta_genomewide = c(mean(gw$d_SenFull), mean(gw$d_SenNoC3), mean(gw$d_C3)),
  drought_percentile_vs_GW = c(
    mean(sapply(dm_gw$d_SenFull, pct, gw$d_SenFull)),
    mean(sapply(dm_gw$d_SenNoC3, pct, gw$d_SenNoC3)),
    mean(sapply(dm_gw$d_C3,      pct, gw$d_C3))))
summ[, `:=`(mean_absDelta_drought=round(mean_absDelta_drought,3),
            mean_absDelta_genomewide=round(mean_absDelta_genomewide,3),
            drought_percentile_vs_GW=round(drought_percentile_vs_GW,1))]
fwrite(summ, file.path(OUT,"drought_shift_summary.tsv"), sep="\t")
cat("\n=== per-drought-marker shift (key columns) ===\n")
print(per[, .(marker,gene,dFreq_SenFull_vs_Rest,dFreq_SenNoC3_vs_Rest,dFreq_C3_vs_C12)])
cat("\n=== summary: drought vs genome-wide differentiation ===\n"); print(summ)
cat("\nInterpretation guide: if the Senegal shift is a C3 artifact, then\n",
    "Senegal_full delta is large but Senegal_noC3 delta collapses toward the\n",
    "genome-wide mean, while C3_vs_C12 is large. drought_percentile ~50 means\n",
    "drought markers are NOT unusually differentiated vs the genome background.\n")
cat("DONE drought analysis\n")
