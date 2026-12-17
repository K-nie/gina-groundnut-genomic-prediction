# Heterotic-group test: are the K = 3 sNMF clusters breeding pools?

Author: Benjamin Narh-Madey
Date: 2026-06-04

## What this step does

Tests whether the K = 3 sNMF ancestry clusters function as breeding
heterotic pools by:

1. Comparing within-cluster against between-cluster pairwise IBS
   distance on the full 1,049-accession panel.
2. Predicting Mendelian sampling (cross-progeny) variance for
   hypothetical crosses, using
   Var_MS = 0.5 * (G_ii + G_jj - 2 * G_ij) on the VanRaden G matrix.
3. Ranking concrete parent-pair recommendations per cluster
   combination by predicted progeny variance.

Peanut is autogamous and selfing, so "heterotic group" in the strict
hybrid-crop sense is not the right framing — the practical question
Dr. Danso needs answered is whether crossing between clusters
produces wider segregating progeny distributions than crossing
within a cluster, which directly informs parent-pair selection.

## Why

The structure step identified three ancestry clusters with high
between-cluster F_ST (median 0.50). The GS feasibility step showed
that only seed-weight prediction transfers across clusters. The
heterotic question is the breeder-decision corollary: if Dr. Danso
wants to expand the genetic base of his programme without losing
adaptation, which cluster combinations are most likely to deliver
useful progeny variance?

## Headline findings

### Within-cluster vs between-cluster IBS distance

| Comparison    | n pairs  | mean dist | median dist | within? |
|---------------|---------:|----------:|------------:|:-------:|
| C1 vs C1      | 42,778   | 0.248     | 0.256       | within  |
| C2 vs C2      | 207,690  | 0.240     | 0.238       | within  |
| **C3 vs C3**  | 6,105    | **0.080** | **0.038**   | within  |
| C1 vs C2      | 188,985  | **0.575** | **0.566**   | between |
| C1 vs C3      | 32,523   | 0.518     | 0.513       | between |
| C2 vs C3      | 71,595   | 0.322     | 0.317       | between |

Two things stand out:

- **Between-cluster distance is ~2 - 3 × within-cluster distance.**
  C1 vs C2 is the most differentiated comparison (median 0.566),
  consistent with the subspecies-level Hypogaea / Fastigiata split
  these two clusters track.
- **The C3 (Senegal-isolated) within-cluster distance is extremely
  small (median 0.038).** That is ~ 6 × tighter than C1 or C2
  within-cluster distance, and indicates that the 111 Senegalese
  accessions in C3 form a tightly bottle-necked pool — consistent
  with ISRA's known closed-pedigree breeding programme around
  55-437, Fleur 11, and 73-33.

### Predicted Mendelian sampling variance per cross type

For 30 parents sampled per cluster, all pairwise crosses scored:

| Cluster pair | n crosses | mean Var_MS | median Var_MS | within? |
|--------------|----------:|------------:|--------------:|:-------:|
| **C1 × C2**  | 900       | **3.11**    | 3.08          | between |
| C1 × C3      | 900       | 2.74        | 2.77          | between |
| C2 × C3      | 900       | 1.63        | 1.62          | between |
| C1 × C1      | 435       | 1.16        | 1.23          | within  |
| C2 × C2      | 435       | 1.24        | 1.21          | within  |
| **C3 × C3**  | 435       | **0.26**    | 0.17          | within  |

- **C1 × C2 crosses deliver ~2.5 × the predicted progeny variance of
  within-C1 or within-C2 crosses.** Crossing East African Hypogaea
  parents with West / Southern African Fastigiata parents is the
  recommended heterotic combination for maximising the segregating
  variance Dr. Danso's selection step can exploit.
- C1 × C3 is the second-best (mean 2.74), giving Dr. Danso a way to
  bring Senegalese-isolated alleles into the East African pool.
- C3 × C3 (within Senegalese-isolated) produces ~4 × lower predicted
  variance than within-C1 or within-C2, again reflecting the C3 pool's
  bottleneck. Selfing within C3 will not deliver useful segregating
  populations.

### Top recommended parent pairs

The 10 highest predicted-variance crosses (full table in
`recommended_crosses.tsv`) all sit in the C1 × C2 combination.
Headline pair:

- **Ug-123_Oug-ICGV SM 14335** (East African C1) × **Gh1-6_Gha-SARGV 006**
  (Ghana 1, C2). Var_MS = 4.34, the global maximum across the 30 ×
  30 × 2 = 1,800 between-pool pairs scored.

The runners-up similarly pair Uganda / Mozambique Hypogaea material
with Ghana / Mali / Senegal Fastigiata material. None of the top 10
recommended pairs are within-pool — the heterotic ranking is
unambiguous.

## Caveats

1. **Mendelian sampling variance uses marker variance, not trait
   variance.** A high Var_MS predicts a wider segregating marker
   distribution; whether that translates into wider trait
   segregation depends on (a) the marker effect estimates, which
   this step does not use, and (b) the linkage between the
   marker-divergent regions and the trait QTL. For traits whose
   QTL are on chromosomes with low between-cluster F_ST, the
   between-cluster Var_MS overestimates the actual breeder-relevant
   trait variance.
2. **The Var_MS formula assumes additive marker effects.** Dominance
   and epistasis are ignored. For selfing peanut, where additive +
   additive-by-additive variance dominate the recurrent-selection
   gain, this is a defensible simplification.
3. **C3 has limited representation (n = 111).** The within-C3 cross
   recommendations are based on small sub-sampling and have wider
   variance than reported in the summary table.
4. **The recommended crosses are computed without market-type or
   maturity constraints.** Dr. Danso's variety release will need to
   filter the recommended pairs against agronomic constraints
   (Virginia / Spanish / Valencia compatibility, days-to-maturity
   matching, leaf-spot resistance crossing direction). The pairs
   listed here are the genomic-distance frontier, not the final
   crossing list.
5. **Peanut is selfing; the F1 is not directly used.** What this step
   actually predicts is the variance of the F2 (or higher
   inbreeding-generation) progeny distribution, which is what
   single-seed-descent breeding programmes operate on. The
   "Mendelian sampling variance" terminology is borrowed from animal
   breeding; the calculation is identical.

## Inputs

| Path                                                  | Source                       |
|-------------------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds`              | Rami 2019 QC + audit         |
| `../../Aim1/structure_2026/Q_K3.tsv`                          | K = 3 sNMF Q matrix          |

## Outputs

| Path                                                  | Content                                                   |
|-------------------------------------------------------|-----------------------------------------------------------|
| `01_heterotic_groups.R`                               | Pairwise distance + Mendelian sampling variance + figures |
| `within_vs_between_distance.tsv`                      | Mean / median / SD pairwise IBS distance per comparison    |
| `progeny_variance_summary.tsv`                        | Mean / median Var_MS per cluster pair                      |
| `predicted_progeny_variance.tsv`                      | Per-cross Var_MS table (~ 4,000 candidate pairs)           |
| `recommended_crosses.tsv`                             | Top 10 crosses per cluster combination                     |
| `figures/fig_within_vs_between.{png,pdf}`             | Violin / box of pairwise distance                          |
| `figures/fig_predicted_progeny_var.{png,pdf}`         | Box of predicted progeny variance per cluster pair         |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript heterotic_test_2026/01_heterotic_groups.R
```

R 4.4.2 with `data.table`, `ggplot2`. Random seed 20260604 for parent
sampling. Runs in about 5 min wall time (IBS distance pre-computation
~ 45 s, the rest is small).

## Key references

1. Schnell FW. 1982. A synoptic study of methods and categories of
   plant breeding. *Z Pflanzenzucht* 89:1–18.
2. Bonk S *et al.* 2016. Mendelian sampling covariability of
   markers and selection. *Genet Sel Evol* 48:43.
3. Lehermeier C *et al.* 2017. Genomic variance estimates: with or
   without disequilibrium covariances? *J Anim Breed Genet*
   134:232–241.
4. Allier A *et al.* 2019. Improving short- and long-term genetic
   gain by accounting for within-family variance in optimal
   cross-selection. *Front Genet* 10:1006.
5. Akdemir D, Sánchez-Moreno JI. 2016. Efficient breeding by
   genomic mating. *Front Genet* 7:210.
6. Reif JC *et al.* 2007. Direct evidence for heterotic groups
   in plant breeding. *Theor Appl Genet* 114:1233–1241.
