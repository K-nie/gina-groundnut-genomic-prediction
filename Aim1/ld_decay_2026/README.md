# Aim 1, sub-section 2 (LD decay) - LD decay on the PIL African Groundnut panel: global + per-cluster

Author: Benjamin Narh-Madey

Position in the project: Aim 1 sub-section 2 (population genomics; see
`../../AIMS.md`). Consumes the K = 3 cluster labels from
`../structure_2026/Q_K3.tsv` and the QC-clean genotype matrix from
`../reproducibility_2026/genotfinal.rds`. The per-cluster LD decay
sets the GWAS resolution ceiling (Aim 2 sub-section 3) and the
marker-density floor for genomic prediction (Aim 2 sub-section 4); the
within-cluster decay also feeds the C3 demography work in
`../c3_demography_2026/` where short-distance LD is converted to recent
N_e via Sved 1971 / Hayes 2003.
Date: 2026-06-04

## What this step does

Two pairwise r² vs physical-distance analyses per chromosome:

1. **Global** (`01_ld_decay.R`): all 1,049 accessions, MAF >= 0.05.
2. **Within-cluster** (`02_within_cluster_decay.R`): the same pipeline
   run separately on each K = 3 sNMF cluster
   (C1 East African Hypogaea n = 293; C2 West / Southern African
   Fastigiata n = 645; C3 Senegal-isolated n = 111), with each subset's
   own MAF >= 0.05 filter applied.

The within-cluster decay is the breeder-actionable estimate. The global
decay mixes within-cluster recombination LD with between-cluster
admixture LD (the panel spans a subspecies-level split with median
F_ST = 0.50, see `selection_scans_2026/`), so the global number
overestimates the LD a within-pool breeding programme actually sees.

## Why

The audit told us how many markers we have (8,429 post-QC). The GS
feasibility and GWAS steps told us what those markers can do for
prediction and association. LD decay tells us **whether the 8,429
markers are dense enough for the resolution we are reporting** — and
flags chromosomes where LD is so extensive that GWAS fine-mapping
will fail no matter how many more markers we genotype.

## Headline findings

### Global vs within-cluster median half-decay

| Subset                    | n   | Median half-decay (kb) | Chromosomes with no decay within 5 Mb |
|---------------------------|----:|-----------------------:|--------------------------------------:|
| Global (all 1,049)        | 1049 | **1,859**             | 6                                     |
| **C2 (W / S African Fastigiata)** | 645 | **441**       | 3                                     |
| **C1 (E African Hypogaea)** | 293 | **731**              | 3                                     |
| **C3 (Senegal-isolated)** | 111 | **1,032**             | 6                                     |

- **Global half-decay (1.86 Mb) is 2 - 4 × longer than within-cluster
  half-decay.** The previous global estimate is inflated by
  between-cluster admixture LD; the within-cluster numbers (441 kb -
  1.03 Mb) are the right values to use for fine-mapping resolution
  and GS marker-density rationales within a regional breeding pool.
- **C2 has the shortest LD decay (441 kb)** — the largest cluster
  (n = 645) and the one with the broadest country representation
  (Mali, Nigeria, Togo, Mozambique, Malawi), so the most recombination
  history is preserved.
- **C3 has the longest LD decay (1.03 Mb).** With n = 111 and the
  documented closed-pedigree ISRA breeding programme, the Senegalese
  cluster has the smallest effective population size and the least
  recombination history; LD persists farther.
- C1 sits intermediate at 731 kb.

Even the most LD-decaying subset (C2 at 441 kb) is still well above
maize (2 - 100 kb), rice (50 - 200 kb), and broadly inside the range
reported for sorghum and self-pollinating soybean. The within-cluster
numbers are consistent with cultivated peanut biology: autogamous
tetraploid with near-complete selfing, moderate-to-small effective
population size, and a documented narrow founding history (Bertioli
2019, Pandey 2020).

### Global per-chromosome detail

- Range: 230 kb (Araip.B07) to 4.9 Mb (Araip.B04).
- Six chromosomes (Aradu.A01, A05, A09, Araip.B02, B08, B09) do not
  drop below half within the 5 Mb window at all (global panel),
  indicating very extensive LD across the chromosome arm.

## What this means for the surrounding analyses

- **GWAS resolution at this panel size is ~ 1 – 2 Mb.** The
  suggestive A03-distal seed-weight peak (gwas_2026, position 123 Mb)
  and the A06 proximal peak both sit inside the half-decay window of
  their respective chromosomes, so the GWAS Manhattans are reporting
  LD blocks rather than fine-mapped genes. Functional follow-up
  needs targeted re-sequencing within 500 kb of the lead SNPs.
- **8,429 markers are adequate for GBLUP genomic prediction.** At a
  1.86 Mb half-decay distance, the 20 anchored chromosomes have
  collectively > 20 Gb / 1.86 Mb ~ 11,000 LD blocks, which is in the
  same order of magnitude as the marker count. Adding more markers
  would not materially help GBLUP accuracy; **more phenotypes** is
  the path to higher prediction accuracy.
- **The 1.86 Mb decay invalidates fine-mapping claims at this panel
  size.** A future +1,000-accession panel would shrink LD blocks
  by ~ sqrt(n) only marginally; the bottleneck is meiotic-event
  count rather than sample size.

## Per-chromosome half-decay

| chr        | half-decay (kb) | n pairs |
|------------|----------------:|--------:|
| Aradu.A01  | (no decay within 5 Mb) | 6,000 |
| Aradu.A02  | 2,685           | 5,139 |
| Aradu.A03  | 351             | 6,000 |
| Aradu.A04  | 2,735           | 5,670 |
| Aradu.A05  | (no decay within 5 Mb) | 6,000 |
| Aradu.A06  | 251             | 6,000 |
| Aradu.A07  | 361             | 6,000 |
| Aradu.A08  | 2,255           | 3,265 |
| Aradu.A09  | (no decay within 5 Mb) | 3,065 |
| Aradu.A10  | 671             | 2,940 |
| Araip.B01  | 1,593           | 4,843 |
| Araip.B02  | (no decay within 5 Mb) | 3,220 |
| Araip.B03  | 3,257           | 5,111 |
| Araip.B04  | 4,910           | 3,812 |
| Araip.B05  | 421             | 5,648 |
| Araip.B06  | 2,585           | 6,000 |
| Araip.B07  | 230             | 6,000 |
| Araip.B08  | (no decay within 5 Mb) | 6,000 |
| Araip.B09  | (no decay within 5 Mb) | 6,000 |
| Araip.B10  | 2,124           | 6,000 |

The fast-decaying chromosomes (A03, A06, A07, B05, B07) are also the
chromosomes where GWAS produced the most concentrated peaks; the
slow-decaying chromosomes (A01, A05, A09, B02, B04, B08, B09) carry
extensive Fst signal but produce diffuse GWAS associations.

## Caveats

1. **Half-decay is a curve summary, not a fundamental constant.** It
   depends on MAF threshold, window size, and loess span. The values
   here use MAF >= 0.05 and a 5 Mb window. At MAF >= 0.10 the values
   are roughly 60 – 80% of those reported here.
2. **Up to 6,000 pairs per chromosome are sampled, not all pairs.**
   The cap keeps wall time tractable but introduces sampling variation
   for the longer chromosomes. Standard error is not reported per
   chromosome.
3. **"No decay within 5 Mb" is genuine for some chromosomes**
   (Aradu.A01, A05, A09, Araip.B02, B08, B09). Extending the window
   to 20 Mb would reveal the half-decay for these chromosomes, at
   the cost of much longer compute.
4. **LD blocks here include population-structure-driven LD.** Because
   the panel spans 3 sNMF ancestry clusters with high pairwise Fst
   (median 0.5 in 3-population Fst from `selection_scans_2026`),
   some of the LD reported here is between-cluster admixture LD rather
   than within-cluster recombination LD. Within-cluster LD decay would
   give shorter half-decay distances and is the right metric for
   within-pool breeding decisions.

## Inputs

| Path                                     | Source                            |
|------------------------------------------|-----------------------------------|
| `../reproducibility_2026/genotfinal.rds` | Rami 2019 QC + audit              |
| `../../Aim2/gwas_2026/marker_map.tsv`            | Marker -> Chr + Pos               |

## Outputs

| Path                                  | Content                                            |
|---------------------------------------|----------------------------------------------------|
| `01_ld_decay.R`                       | Global panel pair construction + loess decay      |
| `02_within_cluster_decay.R`           | Per-cluster decay pipeline                        |
| `per_chr_decay_summary.tsv`           | Global half-decay per chromosome                  |
| `per_chr_decay_within_vs_global.tsv`  | Half-decay per chromosome per subset              |
| `within_vs_global_median.tsv`         | Median half-decay per subset (global + 3 clusters) |
| `ld_pairs_subsample.tsv`              | Downsampled r² vs distance for plotting           |
| `figures/fig_ld_decay.{png,pdf}`      | Global loess curves per chromosome                |
| `figures/fig_within_cluster_decay.{png,pdf}` | Bar of per-chr half-decay per subset       |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript ld_decay_2026/01_ld_decay.R     # ~15 min wall time
```

R 4.4.2 with `data.table`, `ggplot2`. Seed 20260604 for sample-pair
selection.

## Key references

1. Hill WG, Weir BS. 1988. Variances and covariances of squared
   linkage disequilibria in finite populations. *Theor Popul Biol*
   33:54–78.
2. Remington DL *et al.* 2001. Structure of linkage disequilibrium and
   phenotypic associations in the maize genome. *PNAS* 98:11479–11484.
3. Mather KA *et al.* 2007. The extent of linkage disequilibrium in
   rice (*Oryza sativa* L.). *Genetics* 177:2223–2232.
4. Bertioli DJ *et al.* 2019. The genome sequence of segmental
   allotetraploid peanut *A. hypogaea*. *Nat Genet* 51:877–884.
5. Pandey MK *et al.* 2020. Translational genomics for achieving
   higher genetic gains in groundnut. *Theor Appl Genet*
   133:1679–1702.
