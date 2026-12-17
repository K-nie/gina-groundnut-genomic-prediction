# Candidate genes near the pooled-GWAS loci (A and B subgenomes)

Author: Benjamin Narh-Madey · Run: 27 Nov 2026 · Supersedes `Aim1/candidate_gene_annotation_2026` for the November 2026 loci. The old NLR module at A07/A10/B10 came from the disease-GWAS artefact and is withdrawn.

## Question (analysis 8)
Which annotated genes lie near the candidate loci from the pooled GWAS (`Aim2/gwas_pooled_20261126`)? The result is a hypothesis list for follow-up, not evidence of causality.

## Inputs
- **A subgenome:** *A. duranensis* V14167 gnm1 gene models (`Aim1/candidate_gene_annotation_2026/aradu_gene.gff3`, already on disk).
- **B subgenome:** *A. ipaensis* K30076 gnm1 annotation J37m, `araip.K30076.gnm1.ann1.J37m.gene_models_main.gff3.gz`.
  - Source: Legume Information System / PeanutBase data store, `https://data.legumeinfo.org/Arachis/ipaensis/annotations/K30076.gnm1.ann1.J37m/`.
  - Downloaded 27 Nov 2026 with your approval. 10,789,649 bytes; md5 `6de299bcafa58fa1081bd78ab8465c74`.
  - Stored in `araip_annotation_download/`.
- **Coordinates:** marker positions from the GINA call set are on the same gnm1 assemblies.

## Loci
| Locus | Marker | Position | Trait |
|---|---|---|---|
| A08_seed_pod | AX-177639781 | Aradu.A08 48,339,418 | seed and pod weight |
| A03_seed | AX-147217820 | Aradu.A03 123,007,478 | seed weight (BLINK) |
| A01_rust | AX-176819342 | Aradu.A01 106,352,235 | rust |
| B07_pod | AX-176807312 | Araip.B07 112,896,367 | pod weight |
| B01_ELS | AX-176812313 | Araip.B01 131,725,742 | ELS (EMMAX) |
| B01_ELS_blink | AX-176815784 | Araip.B01 132,119,581 | ELS (BLINK) |
| B08_LLS | AX-177639584 | Araip.B08 124,260,548 | LLS |

## Methods (R 4.4.2, data.table)
- **Window:** ±500 kb around each marker, about the within-subspecies LD half-decay (441–731 kb; `Aim1/ld_decay_2026`). All gene models in the window are listed with their PeanutBase functional note and their distance to the marker (0 = marker inside the gene).
- **Keyword flags** mark families with a published link to seed size: expansin, CYP78A/KLUH, auxin response factor, growth-regulating factor, DA1, BIG BROTHER, MINI3, HAIKU, TTG2, APETALA/AP2-ERF, cell-wall invertase, SWEET, sucrose transporter, cyclin, MADS-box.
- **Resistance flags:** NB-ARC, LRR, disease-resistance, TIR, receptor-like kinase, chitinase, PR, WRKY, thaumatin, EDS1.
- **Tightened first-pass list.** The first-pass list used "GRF", which matched unrelated GRF-type zinc fingers, and loose "AP2". These were tightened and both scans re-run.
- **No orthology or BLAST step** was run.

## Results (`candidate_genes_A_genome_500kb.tsv`, `candidate_genes_B_genome_500kb.tsv`)
| Locus | Genes in ±500 kb | Notable genes (distance to marker) |
|---|---|---|
| A08_seed_pod | 77 | two SWEET sugar transporters (Aradu.XS7EJ 25 kb; Aradu.VJ1BE 64 kb); auxin response factor 2 (Aradu.4WT7F 279 kb) |
| A03_seed | 79 | marker inside polyamine oxidase 4 (Aradu.7A6EX); expansin A9 (Aradu.8YD7R 192 kb); MADS-box (Aradu.8KH6E 456 kb) |
| A01_rust | 70 | WRKY (Aradu.7R2WH 257 kb); LRR receptor-like kinase 1 (Aradu.9W4JC 447 kb) |
| B07_pod | 58 | major facilitator superfamily transporter (Araip.7WV1U 20 kb); LRR receptor-like kinase 902 (Araip.LJV7C 213 kb) |
| B01_ELS (EMMAX marker / BLINK marker) | 49 / 60 | WRKY48-like (Araip.WH7IR, 182 kb from the EMMAX marker). From the BLINK marker AX-176815784: myb TF (Araip.KHB2Z, 0.4 kb), alkaline/neutral invertase (Araip.238IA, 23 kb), gibberellin 20-oxidase-like (Araip.JM070, 27 kb) |
| B08_LLS | 52 | LRR receptor-like kinase (Araip.P9QNP 151 kb) |

- No classical NB-ARC (NLR) resistance gene lies within ±500 kb of any disease locus.
- For the seed-weight loci, the nearest plausible candidates are the two SWEET transporters at A08. Sugar transport into the developing seed is a known route to seed-size variation in legumes; the literature anchor will be added after the citation check.

## Caveats
- ±500 kb at ~300 kb marker spacing spans many genes. Proximity is weak evidence.
- PeanutBase notes are automated (homology plus InterPro). Keyword flags inherit their errors.
- Positions are on the diploid progenitor assemblies. Tetraploid (Tifrunner) coordinates were not used.

## Reproduce
```sh
Rscript Aim1/candidate_genes_reanalysis_20261127/01_candidate_genes_A_genome.R
Rscript Aim1/candidate_genes_reanalysis_20261127/02_candidate_genes_B_genome.R
```

## Status after field-data cleaning (27 Nov 2026)
After the cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R`, the disease loci in this table (A01 rust, B01 ELS, B08 LLS) are withdrawn: they were driven by zero scores on unscored plots and are not near suggestive in the cleaned scans (`Aim2/gwas_pooled_20261126`). The A03 BLINK seed-weight marker is no longer in BLINK's top three. Only A08 (seed weight) and B07 (pod weight) are carried into the manuscript; their windows and genes are unchanged, because the markers are unchanged.
