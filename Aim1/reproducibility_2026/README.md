# Aim 1 (methods backbone) - Reproducibility check and audit of the PIL African Groundnut core collection

Author: Benjamin Narh-Madey
Date: 2026-06-04
Mirror (private, scrubbed of per-accession data): https://github.com/K-nie/groundnut-core-audit

Position in the project: Aim 1 methods backbone (population genomics;
see `../AIMS.md`). The QC-clean genotype matrix produced here is the
input substrate for every Aim 1 sub-section (structure, LD decay,
selection scans, synteny, demographic history) and every Aim 2
sub-section that uses molecular data (GWAS, GS, trait-aware cores,
heterotic / OCS). Stays at the methods-backbone level - the biology
lives in the downstream sub-sections.

## What this step does

Two add-ons that sit on top of J.-F. Rami's (CIRAD) 2019 work:

1. **Reproducibility check.** Verify that the three nested core sets
   (set300, set250, set200) stored in `Coresets.xlsx` line up with the
   hardcoded `corehsel200`, `corehsel250`, and `corehsel300` vectors
   embedded in `African_germplasm_analysis.R`. Both are independent
   ledgers of one Corehunter v3 run, so they ought to be identical.
2. **Audit.** Stress-test the core sets quantitatively against the
   full 1,049-accession PIL African Groundnut panel along these axes:
   marker-level diversity retained, per-accession heterozygosity,
   pairwise IBS distance, country composition, within-core breakdown
   by subspecies / market type / growth habit, and PCA structure.

## Why

The core sets date back to 2019 and the original `coreh.R` runs
stochastically (no seed). Before the 2025-season phenotype work
(`APGCORSET DATA Season 1.xlsx`, `APGCORSET Season 2.xlsx`) is read
against the core's claimed representativeness, the core itself needs
an audit trail and a check that the disk contents agree with the
documentation.

## Headline findings

Reproducibility check (`01_deskcheck_coresets.R`):

- set200 / set250 / set300: bit-identical between `Coresets.xlsx` and
  the script vectors. Jaccard = 1.0000 across all three comparisons.
  No set differences anywhere.
- Nesting is intact: 200 ⊂ 250 ⊂ 300.
- Conclusion: across both encodings the 2019 Corehunter output is
  internally consistent, so as a first pass a fresh stochastic
  Corehunter rerun is unnecessary. (For a manuscript reviewer asking
  about run-to-run stability, a seeded rerun would still be worth
  doing.)

QC regeneration (`02_regenerate_genotfinal.R`):

- Reproduces the Rami 2019 dimensions on the nose: **1,049 accessions
  × 8,429 markers** (6,205 codominant + 2,224 dominant-recoded).
- Dominant-marker recoding: of the {0,1}-pattern markers, 976 are
  recoded 1 → 2; of the {1,2}-pattern markers, 1,248 are recoded
  1 → 0.
- Overall missingness sits at 0.5%.
- Heterozygosity rate across the codominant block is ≈ 1.4%, in line
  with the autogamous tetraploid biology of *Arachis hypogaea*.

Audit (`03_audit_coresets.R`):

| Set        |   n  | Markers segregating | Mean MAF | Mean He | Rare (MAF<0.05) retention | Mean obs het | Mean pairwise IBS |
|------------|-----:|--------------------:|---------:|--------:|--------------------------:|-------------:|------------------:|
| full 1,049 | 1049 | 8429                | 0.288    | 0.381   | 9 / 9 (baseline)          | 0.0104       | 0.491             |
| set300     |  300 | 8429                | 0.312    | 0.401   | 9 / 9                     | 0.0148       | 0.489             |
| set250     |  250 | 8429                | 0.318    | 0.404   | 9 / 9                     | 0.0131       | 0.488             |
| set200     |  200 | 8429                | 0.322    | 0.405   | 9 / 9                     | 0.0097       | 0.488             |

- All 8,429 markers continue to segregate in even the smallest (200)
  core, so no marker is lost when accessions are dropped.
- Mean expected heterozygosity He = 2pq rises from 0.381 (full) to 0.405
  (set200). Corehunter pulls the core toward accessions that capture
  diversity per slot, which upweights intermediate-frequency markers.
  That is the AN / Modified Rogers objective doing its job, and it is
  why He goes up rather than down when the sample shrinks.
- Mean pairwise IBS distance is flat (0.491 → 0.488). The core does not
  collapse the panel into one corner of genetic space.
- Mean observed heterozygosity per accession stays low (0.010 to 0.015),
  consistent with selfing tetraploid biology.
- PC1 + PC2 of the full-panel PCA explain **44.2%** of marker variance.
  The core overlays the full PCA cloud rather than clustering in any
  subregion (see `figures/fig2_pca_core_overlay.{png,pdf}`).
- Country composition is preserved across the nested sets, with
  Senegalese and Ugandan accessions (the two largest country
  contributions in the full panel: 171 and 199 respectively) downsampled
  in proportion (see `figures/fig3_country_composition.{png,pdf}`).

## Caveats

1. **The Axiom Arachis 58K array is a common-variation panel.** Only
   9 of 8,429 markers have MAF < 0.05 in the full 1,049-accession panel.
   The "rare-allele retention" metric is therefore not a strong test of
   the core for this dataset. Any manuscript claim about the core
   capturing rare variation has to be qualified: by array design, rare
   variation is barely sampled to begin with.
2. **The hardcoded `corehsel*` vectors and `Coresets.xlsx` are two views
   of the same 2019 run.** A bit-identical comparison between them tests
   only that the two records have not drifted; it does not test
   Corehunter run-to-run stability. For that, the recommended next step
   is a seeded multi-replicate Corehunter run (e.g. 10 replicates at
   each size with `set.seed()` set before each call) and report the mean
   Jaccard overlap.
3. **Categorical balance audit is only complete for `Country`.** The
   passport fields `Subspecies`, `Market type`, and `Plant growth habit`
   are only annotated for the 300-accession core in `Coresets.xlsx`; the
   full 1,049-panel does not carry these annotations in
   `indiv_information.txt`. Within-core balance is plotted, but
   between-core-and-panel comparison is not possible until the full
   passport is collected (worth asking Dr. Danso whether it exists).
4. **The dominant-marker recoding is deterministic and convention-based.**
   Markers with dosage levels {0,1} are recoded 1 → 2; markers with
   {1,2} are recoded 1 → 0. This treats the heterozygote class in a
   dominant-acting marker as the homozygote that is absent. The
   convention follows the original 2019 pipeline and is documented in
   `02_regenerate_genotfinal.R`.
5. **`prcomp` on the 1,049 × 8,429 matrix imputes missing dosages with
   the column mean before scaling.** At 0.5% missingness that is fine
   for PCA. For any downstream genomic-prediction use, mean imputation
   should be replaced with a structured imputer (e.g. `A.mat()` from
   rrBLUP, or LD-aware imputation).

## Inputs

| Path                                                    | Source       | Notes                                                        |
|---------------------------------------------------------|--------------|--------------------------------------------------------------|
| `../AfricaGermplasmAllTogetherNumerical2.txt`           | Rami 2019    | 8,911 markers × 1,049 accessions, 0/1/2 dosage, -1 = missing |
| `../Coresets.xlsx`                                      | Rami 2019    | 300 rows × 14 columns, set300/250/200 flags + passport       |
| `../African_germplasm_analysis.R`                       | Rami 2019    | source of `corehsel200/250/300` vectors and QC code          |
| `../coreh.R`                                            | Rami 2019    | original Corehunter v3 script (AN / MR objective)            |
| `../indiv_information.txt`                              | Rami 2019    | passport metadata, 1,050 rows, country code per accession    |

## Outputs

| Path                                            | Content                                                       |
|-------------------------------------------------|---------------------------------------------------------------|
| `01_deskcheck_coresets.R`                       | Script: vector vs XLSX comparison                             |
| `02_regenerate_genotfinal.R`                    | Script: QC pipeline regeneration                              |
| `03_audit_coresets.R`                           | Script: diversity, balance, PCA                               |
| `deskcheck.rds`                                 | Vectors and XLSX-recovered sets, side by side                 |
| `genotfinal.rds`                                | 1,049 × 8,429 dosage matrix + marker IDs + accession IDs      |
| `genotfinal_dims.tsv`                           | Dimensions at each QC step                                    |
| `tables/diversity_summary.tsv`                  | Per-set diversity metrics (the headline table above)          |
| `tables/pairwise_distance.tsv`                  | Mean pairwise IBS distance per set                            |
| `tables/country_counts.tsv`                     | Country × set count matrix                                    |
| `tables/core_category_counts.tsv`               | Within-core Subspecies / Market / Growth-habit counts         |
| `tables/pca_scores.tsv`                         | PC1 / PC2 scores per accession, with country + core flags     |
| `figures/fig1_maf_ecdf.{png,pdf}`               | MAF ECDF overlay (full vs nested cores)                       |
| `figures/fig2_pca_core_overlay.{png,pdf}`       | PC1 vs PC2 with core membership coloured                      |
| `figures/fig3_country_composition.{png,pdf}`    | Country composition stacked bar per set                       |
| `figures/fig4_core_category_composition.{png,pdf}` | Within-core Subspecies / Market / Growth-habit bars        |
| `figures/fig5_het_and_distance.{png,pdf}`       | Obs het and mean pairwise IBS panels                          |

## Reproducibility

Re-run end to end with:

```sh
cd "Groundnut Core collection molecular data"
Rscript reproducibility_2026/01_deskcheck_coresets.R
Rscript reproducibility_2026/02_regenerate_genotfinal.R
Rscript reproducibility_2026/03_audit_coresets.R
```

R 4.4.2, macOS arm64. Required packages: `data.table`, `openxlsx`,
`ggplot2`, `scales`, `patchwork`, `RColorBrewer`. The audit script
takes about 9 minutes, dominated by `prcomp` on the scaled
1,049 × 8,429 matrix; the other two steps run in under 30 seconds each.

A seeded multi-replicate Corehunter v3 rerun is not part of this step.
It is a follow-up if a reviewer or Dr. Danso wants run-to-run stability
quantified. That rerun needs `rJava` and the `corehunter` CRAN package;
Java 11 (Amazon Corretto) is already available on this system.

## Key references for the manuscript

Theory and methods that any paper using this core must cite:

1. Frankel OH. 1984. Genetic perspectives of germplasm conservation. In
   *Genetic Manipulation: Impact on Man and Society* (Cambridge UP).
2. Brown AHD. 1989. Core collections: a practical approach to genetic
   resources management. *Genome* 31:818–824.
3. van Hintum TJL, Brown AHD, Spillane C, Hodgkin T. 2000. Core
   collections of plant genetic resources. *IPGRI Tech Bull No. 3*.
4. De Beukelaer H, Davenport GF, Fack V. 2018. Core Hunter 3: flexible
   core subset selection. *BMC Bioinformatics* 19:203.
5. Pandey MK *et al.* 2017. Development and evaluation of a high density
   genotyping "Axiom_Arachis" array with 58K SNPs for accelerating
   genetics and breeding in groundnut. *Sci Reports* 7:40577.
6. Bertioli DJ *et al.* 2016. The genome sequences of *Arachis duranensis*
   and *Arachis ipaensis*, the diploid ancestors of cultivated peanut.
   *Nat Genet* 48:438–446.
7. Bertioli DJ *et al.* 2019. The genome sequence of segmental
   allotetraploid peanut *Arachis hypogaea*. *Nat Genet* 51:877–884.
8. Jombart T. 2008. adegenet: a R package for multivariate analysis of
   genetic markers. *Bioinformatics* 24:1403–1405.
9. Kamvar ZN, Tabima JF, Grünwald NJ. 2014. Poppr: an R package for
   genetic analysis of populations with clonal, partially clonal,
   and/or sexual reproduction. *PeerJ* 2:e281.
10. Paradis E, Claude J, Strimmer K. 2004. APE: Analyses of phylogenetics
    and evolution in R. *Bioinformatics* 20:289–290.
11. Nei M. 1973. Analysis of gene diversity in subdivided populations.
    *PNAS* 70:3321–3323.

Pending verification with Dr. Danso:

- The canonical citation for the PIL African Groundnut panel
  (1,049 accessions). The panel is referenced as "PIL African Germplasm
  collection" in Rami's 2019 script; a published passport / panel-
  description paper should exist via the Peanut Innovation Lab and/or
  CIRAD–ICRISAT collaboration, and Dr. Danso will know the exact
  reference.

## genotfinal.rds

The filtered marker matrix analysed in the paper, as an R serialised object: 1,049 accessions by the marker set recorded in `genotfinal_dims.tsv`. Read it with `readRDS("Aim1/reproducibility_2026/genotfinal.rds")`. It is regenerated from the PeanutBase genotypes by `02_regenerate_genotfinal.R`, so the deposited copy is a convenience rather than a separate source.
