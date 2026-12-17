# Aim 1, sub-section 1 (population structure) - PIL African Groundnut panel (n = 1,049)

Author: Benjamin Narh-Madey
Date: 2026-06-04

Position in the project: this is the first sub-section of Aim 1
(population genomics of the panel; see `../AIMS.md`). It builds on the
QC-clean genotype matrix from `reproducibility_2026/` (Aim 1 methods
backbone) and is the predecessor for every other Aim 1 sub-section -
LD decay per cluster (`ld_decay_2026/`), selection signatures
(`selection_scans_2026/`, `synteny_2026/`), candidate-gene overlap
(`candidate_genes_2026/`, `candidate_gene_annotation_2026/`), and the
demographic history of the Senegal-isolated lineage
(`c3_demography_2026/`) - and the K = 3 cluster labels defined here are
imported by every Aim 2 sub-section that conditions on regional pool
(within-cluster GWAS, leave-one-cluster-out genomic prediction,
heterotic-pool identification, OCS).

## What this step does

sNMF (Frichot et al. 2014) ancestry inference on the full 1,049-accession
panel with 8,429 markers, K = 2 through 10, 5 replicates per K, fixed seed
20260604. Cross-entropy is the K-selection criterion. The output Q
matrices are mapped onto country, subspecies, and market-type passport
fields to read the biology.

## Why

The QC backbone (`reproducibility_2026/`) confirmed that the panel's
marker matrix and the 2019 Corehunter cores reproduce, but it said
nothing about how the diversity surface is organised. Population
structure is the companion question and the entry point for the
population-genomics aim: are the 1,049 accessions one panmictic pool, or
do they cluster into ancestries that track country of origin, subspecies
(*A. hypogaea* subsp. *hypogaea* vs *fastigiata*), and market type
(Virginia, Spanish, Valencia, Confectionery)? The K = 3 clusters defined
here drive every later sub-section - the LD decay per cluster, the
F<sub>ST</sub> + pi selection scans, the OutFLANK demographic-null outlier
test, the C3 Ne-from-LD demography, and (in Aim 2) the regional pools
for within-cluster GWAS, leave-one-cluster-out genomic prediction, and
heterotic-pool / OCS mating recommendations for Dr. Benjamin Danso's
2025 cycle.

## Headline findings

K = 3 is the elbow on the cross-entropy curve and the K with the
sharpest biological reading. At K = 3:

| Cluster | Top countries (n)                        | Dominant subspecies (300-set) | Dominant market type (300-set) |
|---------|------------------------------------------|-------------------------------|--------------------------------|
| 1       | Uganda 109, Ghana 1 36, Senegal 35       | Hypogaea (80%)                | Virginia (60%)                 |
| 2       | Nigeria 97, Uganda 90, Mali 84, Togo 79, Mozambique 79 | Fastigiata (86%)              | Spanish (81%)                  |
| 3       | Senegal 111 (zero from any other country)| n/a (most C3 not in 300-set)  | n/a                            |

- The K = 3 split is the ~3,000-year-old *A. hypogaea* subspecies split,
  *plus* a country-specific Senegalese lineage (Cluster 3). All 111
  Cluster-3 accessions are Senegalese; no Cluster-3 accession comes from
  any other country.
- Cluster 1 is Hypogaea / Virginia, Uganda-dominant — the East African
  pool.
- Cluster 2 is Fastigiata / Spanish, West and Southern Africa — the pool
  that absorbs Mali, Nigeria, Togo, Mozambique, Malawi.
- 162 / 1,049 (15.4%) of accessions are admixed (max Q < 0.7 at K = 3)
  — moderate admixture, consistent with active breeding programmes that
  exchange material across regions.
- Cross-entropy keeps falling smoothly from K = 2 (0.418) to K = 10
  (0.269), with the largest single drop at K = 2 → K = 3 (Δ = -0.045).
  The min-mean-CE rule would pick K = 10, which is biologically
  excessive for cultivated peanut germplasm; the elbow rule picks
  K = 3 and matches the known subspecies + region structure.

## Caveats

1. **The Senegal-only Cluster 3 needs ground-truthing.** It maps onto
   the ISRA breeding-programme pedigree (lines like 55-437, Fleur 11,
   73-33), which is documented to be a closed gene pool with limited
   exchange. The cluster is consistent with that, but the panel's
   passport does not record pedigree directly. A subsequent step could
   pull Cassavabase / Yambase analogues for groundnut (e.g.
   Peanutbase) to confirm pedigree origin.
2. **The CE curve does not bottom out within K = 2..10.** Running
   K = 11..15 might keep lowering CE, but is unlikely to add
   biologically meaningful clusters at this panel size and marker
   density. K = 3 stays the recommended primary; K = 5 is reported as
   a secondary view (see `Q_K5.tsv`).
3. **Subspecies and market-type cross-tabulations are restricted to
   the 300-set core** (the only accessions with these passport fields
   in `Coresets.xlsx`). The full-panel passport in
   `indiv_information.txt` carries only country code. A future step
   should backfill Subspecies / Market.type for the remaining 749
   accessions.
4. **The passport workbook has 9 distinct spellings of "Hypogaea" /
   "Hypogea" / "hypogaea" / "Arachis hypogea L" and similar.** All
   were normalised to `Hypogaea` / `Fastigiata` (Vulgaris was folded
   into Fastigiata as *var. vulgaris*). The normalisation table is in
   `02_postprocess_and_figures.R`.
5. **sNMF with `alpha = 10`.** This is the LEA default regularisation
   parameter, chosen to handle the ~0.5% missing-data fraction without
   over-smoothing. A sensitivity check at `alpha = 1` would tighten
   the Q distributions; at `alpha = 100` it would smooth them. The
   current setting matches Frichot et al. 2014 recommendations for
   panels at this marker density.

## Inputs

| Path                                                       | Source       | Notes                                                       |
|------------------------------------------------------------|--------------|-------------------------------------------------------------|
| `../reproducibility_2026/genotfinal.rds`                   | Rami 2019 QC | 1,049 × 8,429 dosage matrix, generated in the audit step    |
| `../indiv_information.txt`                                 | Rami 2019    | Country code per accession                                  |
| `../Coresets.xlsx`                                         | Rami 2019    | Subspecies, Market.type, Plant.growth.habit for the 300-set |

## Outputs

| Path                                                       | Content                                                             |
|------------------------------------------------------------|---------------------------------------------------------------------|
| `01_snmf_K2to10.R`                                         | sNMF runner; 5 reps × K = 2..10; seed 20260604                       |
| `02_postprocess_and_figures.R`                             | K selection, Q extraction, cross-tabs, figures                      |
| `snmf_input.geno`, `snmf_input.snmfProject`                | LEA project (intermediate; needed to reload `snmf_input.snmf/`)     |
| `crossentropy.tsv`, `bestrun_per_K.tsv`, `chosen_K.txt`    | Cross-entropy per (K, rep); best rep per K; K-selection rules        |
| `Q_K2.tsv` ... `Q_K6.tsv`                                  | Q matrices at biologically plausible K                              |
| `tables/cluster_by_country_K3.tsv`                         | Cluster × Country count matrix at K = 3                             |
| `tables/cluster_by_subspecies_K3.tsv`                      | Cluster × Subspecies (300-set, normalised) at K = 3                 |
| `tables/cluster_by_markettype_K3.tsv`                      | Cluster × Market.type (300-set, normalised) at K = 3                |
| `tables/admixed_accessions_K3.tsv`                         | 162 accessions with max Q < 0.7 at K = 3                            |
| `figures/fig1_K_selection.{png,pdf}`                       | CE vs K with primary (K = 3) and min-mean-CE (K = 10) marked       |
| `figures/fig2_ancestry_K{2,3,4,5}.{png,pdf}`               | Ordered ancestry barplots                                           |
| `figures/fig3_cluster_by_country_K3.{png,pdf}`             | Country × Cluster proportion heatmap                                |
| `figures/fig4_cluster_by_subspecies_K3.{png,pdf}`          | Subspecies composition per cluster (300-set)                        |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript structure_2026/01_snmf_K2to10.R          # ~9 min on a 2024 MacBook
Rscript structure_2026/02_postprocess_and_figures.R   # ~30 s
```

R 4.4.2 with `LEA` (Bioconductor), `data.table`, `ggplot2`, `openxlsx`.
Seed fixed at `20260604` in script 01 so the .geno file and Q matrices
are reproducible; sNMF replicate seeds are derived from this primary
seed.

## Key references

1. Frichot E, Mathieu F, Trouillon T, Bouchard G, Francois O. 2014.
   Fast and efficient estimation of individual ancestry coefficients.
   *Genetics* 196:973–983.
2. Pritchard JK, Stephens M, Donnelly P. 2000. Inference of population
   structure using multilocus genotype data. *Genetics* 155:945–959.
3. Alexander DH, Novembre J, Lange K. 2009. Fast model-based estimation
   of ancestry in unrelated individuals. *Genome Res* 19:1655–1664.
4. Bertioli DJ *et al.* 2016. The genome sequences of *Arachis duranensis*
   and *Arachis ipaensis*. *Nat Genet* 48:438–446.
5. Bertioli DJ *et al.* 2019. The genome sequence of segmental
   allotetraploid peanut *Arachis hypogaea*. *Nat Genet* 51:877–884.
6. Pandey MK *et al.* 2017. Development and evaluation of a high density
   genotyping "Axiom_Arachis" array with 58K SNPs. *Sci Reports* 7:40577.
