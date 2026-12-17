# Gene context for the threshold-crossing multi-locus markers (Figure 6)

Author: Benjamin Narh-Madey · Run: 15 Dec 2026

Extends `Aim1/candidate_genes_reanalysis_20261127` from 7 hand-picked loci to every
marker that crosses the Bonferroni threshold in the BLINK and FarmCPU scans. Nothing
in the earlier analysis is superseded; the window, the annotation sources and the
keyword lists are the same, so the two are directly comparable.

## Question

Which genes lie at or near the markers that the multi-locus models rank first, and
what are those genes annotated to do? The answer is a hypothesis list for follow-up.
A gene here is a position neighbour, not a demonstrated cause.

## Inputs

- **Scan output:** `Aim2/gwas_pooled_20261126/gapit_blink_farmcpu_all.tsv`, 76,780 rows,
  5 traits × 2 methods × 7,678 markers.
- **A subgenome annotation:** *A. duranensis* V14167 gnm1 gene models,
  `Aim1/candidate_gene_annotation_2026/aradu_gene.gff3`. 36,734 gene models.
- **B subgenome annotation:** *A. ipaensis* K30076 gnm1 ann1 J37m,
  `Aim1/candidate_genes_reanalysis_20261127/araip_annotation_download/araip.K30076.gnm1.ann1.J37m.gene_models_main.gff3.gz`.
  41,840 gene models. Downloaded 27 Nov 2026 from the Legume Information System /
  PeanutBase data store, md5 `6de299bcafa58fa1081bd78ab8465c74`.
- Marker positions in the GINA call set are on these same gnm1 assemblies, so no
  lift-over was needed. Chromosomes 1-10 map to A01-A10 and 11-20 to B01-B10.

## Reproduce

```
cd "Aim1/candidate_genes_fig6_20261215"
Rscript 01_annotate_fig6_markers.R
```

## Parameters and decisions

- **Marker set is derived, not typed.** The script recomputes the top three markers
  per trait-by-method scan and keeps those above the threshold, so it cannot drift
  from Figure 6. It asserts 30 top markers and 23 above threshold and stops if either
  fails.
- **Threshold:** Bonferroni on the 7,678 markers these scans tested, −log₁₀ p = 5.186.
  This differs from the 8,429-marker count of the single-locus scan. The count of
  crossing markers is 23 under either value, and no marker falls between them.
- **Window:** ±500 kb, about the within-subspecies LD half-decay of 441–731 kb
  (`Aim1/ld_decay_2026`). Distance 0 means the marker lies inside the gene.
- **Nearest gene** is the one with the smallest distance to the marker, ties broken by
  position order.
- **Keyword flags** mark gene families with a published link to seed size (expansin,
  CYP78A/KLUH, auxin response factor, growth-regulating factor, DA1, BIG BROTHER,
  MINI3, HAIKU, TTG2, APETALA/AP2-ERF, cell-wall invertase, SWEET, sucrose transporter,
  cyclin, MADS-box) or to disease resistance (NB-ARC, LRR, disease resistance, TIR,
  receptor-like kinase, chitinase, PR, WRKY, thaumatin, EDS1). A flag is a hypothesis.
- **No orthology, BLAST, expression or fine-mapping step was run.** Functional notes
  are taken verbatim from the PeanutBase annotation.

## Outputs

| File | Content |
|---|---|
| `fig6_marker_annotation.tsv` | one row per threshold-crossing marker-by-method: position, −log₁₀ p, nearest gene, distance, whether the marker is inside it, its functional note, and up to three flagged families within 500 kb |
| `sessionInfo.txt` | R session record |

Feeds Figure 6 panel b (the gene column) and Supplementary Table S21.

## Results

- 23 markers cross the threshold. 8 lie inside a gene. The median distance to the
  nearest gene is 2.6 kb and the maximum is 36.0 kb, so every marker sits in gene-rich
  sequence rather than in a gene desert.
- Windows hold a median of 60 gene models (range 13–97).
- 18 of 23 have a seed-size or resistance family within 500 kb.
- The 23 rows cover 21 distinct marker-by-trait pairs, because two markers are ranked
  by both methods for the same trait.
- The families that turn up track the trait. The only two SWEET sugar-transporter
  flags in the whole set both fall at pod-weight markers, Araip.ML28J for AX-147250373
  on B05 and Aradu.XS7EJ for AX-177639781 on A08. The second reproduces the SWEET
  reported at this locus in the November reanalysis. The other flagged pod-weight
  markers draw receptor-like kinases instead. The three disease traits draw
  receptor-like kinases, a chitinase/PR-4, WRKY factors and, at the rust B10 marker,
  an LRR and NB-ARC disease-resistance protein 31 kb away.

## Caveats a reviewer will raise

1. **The nearest gene is usually not the flagged one.** Genes at the markers themselves
   are mostly generic (bZIP, ankyrin repeat, separase, coatomer, PCF11P). The
   trait-relevant families are tens to hundreds of kb away. This is a co-location
   argument within one LD half-decay, nothing stronger.
2. **The p-values are conditional.** BLINK and FarmCPU report significance conditional
   on the pseudo-QTNs each model selected. These are not genome-wide test statistics,
   and no marker here is significant under the criterion of the paper (Methods §2.9).
3. **Annotation is diploid.** The gene models come from the two diploid progenitors,
   not from a cultivated tetraploid annotation, so homoeologue-specific content may
   be missed.
4. **Keyword matching is crude.** It finds families by note text and will miss a
   relevant gene whose note is worded differently, and will flag an unrelated gene
   sharing a term.

## Software

R 4.4.2, data.table. See `sessionInfo.txt` for the exact versions.
