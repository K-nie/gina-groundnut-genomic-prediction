# Aim 2, sub-section 4a (GBLUP feasibility) - Genomic-prediction feasibility on the APGCORSET panel

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 4a (genomic prediction; see
`../../AIMS.md`). Builds the VanRaden G matrix and the (cycle, T-code)
-> geno_name bridge that every Aim 2 prediction sub-section
(`../bayesian_gs_2026/`, `../multi_env_gs_2026/`, `../rf_shap_2026/`)
and the Aim 2 mating-design sub-section (`../ocs_2026/`,
`../heterotic_test_2026/`) consume. Runs GBLUP random 5-fold CV +
leave-one-cluster-out CV across all 18 agronomic traits per cycle and
classifies traits into across-pool-predictable (seed and pod weight)
vs pool-by-pool (architecture, phenology, shelling %). The
classification is the actionable decision rule for Dr. Danso's 2025
training-set design.
Date: 2026-06-04

## What this step does

Tests whether GBLUP genomic prediction is feasible at the 2025 panel
scale (~280 genotype-matched accessions, 8,429 markers) for the traits
Dr. Benjamin Danso measured across S1 + S2. Reports random 5-fold CV
accuracy, leave-one-cluster-out (LOCO) CV accuracy using the K = 3 sNMF
clusters, and the Daetwyler 2008 deterministic ceiling per trait.

## Why

The audit confirmed the cores capture marker diversity, the structure
step revealed 3-cluster ancestry, and the phenotype step showed high
within-season Cullis H² but weak across-season repeatability. GS is the
breeder-decision question that comes next: can a marker model predict
the agronomic performance of an unphenotyped accession, given the
phenotypes of related accessions? Two flavours matter to Dr. Danso:

1. **Within-pool** prediction: train and predict among genetically
   similar accessions (random 5-fold CV is the proxy).
2. **Across-pool** prediction: train on Cluster 1 + Cluster 2, predict
   Cluster 3 (and rotate). LOCO is the proxy.

The contrast between the two reveals whether modest random-CV accuracy
is a real predictive signal or just within-cluster training leakage.

## Headline findings

### Genotype-phenotype matching

282 / 299 unique (cycle, T-code) combinations match a genotype-matrix
accession (94%). 10 stubborn formatting variants (e.g. "ICGV-SM 07504"
vs "ICGVSM 07504") remain unmatched and are listed in
`accession_bridge.tsv` for manual follow-up. The 282 matched lines
split SC = 182, LC = 100 after de-duplication.

### Random 5-fold CV accuracy (mean BLUE across S1 + S2)

| cycle | trait              | n    | random CV r | within-season H² | Daetwyler ceiling |
|-------|--------------------|-----:|------------:|-----------------:|------------------:|
| SC    | Hundred_PodWgt_g   | 182  | 0.528       | n.a. (S2 only)   | n.a.              |
| LC    | Hundred_SeedWgt_g  | 98   | 0.437       | n.a. (S2 only)   | n.a.              |
| SC    | PHM_cm             | 186  | 0.390       | 0.85             | 0.19              |
| LC    | DFF                | 103  | 0.387       | 0.92             | 0.15              |
| SC    | PlantSeedWgt       | 186  | 0.372       | 0.78             | 0.18              |
| SC    | PlantPodWgt        | 186  | 0.357       | 0.79             | 0.18              |
| LC    | D50pcF             | 98   | 0.326       | n.a. (S2 only)   | n.a.              |
| SC    | DM                 | 186  | 0.305       | 0.97             | 0.20              |
| LC    | DM                 | 103  | 0.211       | 0.98             | 0.15              |

Median random CV r across all (cycle, trait) combinations is **0.20**.
For most traits, random CV r exceeds the Daetwyler ceiling computed
from within-season H² (Ne = 100, L = 8,429). That gap is a red flag:
random CV captures something the deterministic model does not, namely
within-cluster training-set leakage.

### Leave-one-cluster-out CV exposes the structure dependence

| cycle | trait             | random | LOCO median | drop  |
|-------|-------------------|-------:|------------:|------:|
| SC    | Hundred_PodWgt_g  | 0.528  | 0.552       | -0.02 |
| SC    | Hundred_SeedWgt_g | 0.373  | 0.441       | -0.07 |
| SC    | PHM_cm            | 0.390  | -0.154      | +0.54 |
| SC    | PlantSeedWgt      | 0.372  | -0.375      | +0.75 |
| SC    | PlantPodWgt       | 0.357  | -0.316      | +0.67 |
| SC    | DM                | 0.305  | -0.183      | +0.49 |
| SC    | SHpct             | 0.114  | -0.481      | +0.60 |
| LC    | DFF               | 0.387  | -0.166      | +0.55 |
| LC    | DM                | 0.211  | -0.303      | +0.51 |

Two clean classes emerge:

- **Across-pool predictable**: Hundred_PodWgt_g and Hundred_SeedWgt_g
  (both SC). LOCO accuracy 0.44 – 0.55, essentially identical to random
  CV. The marker signal generalises across the K = 3 cluster
  boundaries. This is consistent with the literature reporting that
  groundnut seed and pod weight carry major effect loci on chromosomes
  A05 / A06 (the *Pa_SS* / *Pa_PW* QTL complex) that are shared across
  the *hypogaea* / *fastigiata* subspecies.
- **Within-pool only**: most other traits. Random CV r drops to near
  zero (or negative) when crossing cluster boundaries. The implication
  is that random 5-fold CV inflates accuracy by sharing kinship
  structure between training and test folds; the underlying genetic
  effects are pool-specific.

### What this means for Dr. Danso's 2025 selection

- **Use GS for 100-pod / 100-seed weight selection** — the signal
  transfers across regional pools.
- **Treat GS predictions for plant height, maturity, days to first
  flower, yield, and shelling % as within-pool only** — train on
  East African material to predict East African material; do the same
  pool-by-pool for West / Southern African and Senegalese lines.
- The panel size (280 lines) is at the lower edge of where GBLUP is
  competitive. To raise the predictive accuracy across all traits,
  the recommended next step is to expand the training panel by ~2x
  (which the full 1,049 panel could provide if phenotyped) and to test
  Bayesian alphabet methods that down-weight low-effect markers.

## Caveats

1. **CV accuracy is averaged over 20 random 5-fold splits**. The
   median is reported; per-rep variation is in `gblup_cv_results.tsv`.
   The 5th–95th percentile band is wide (typically ±0.10) for these
   sample sizes, so any difference smaller than that should not be
   over-interpreted.
2. **The Daetwyler 2008 ceiling assumes Ne = 100 and L = 8,429
   independent loci.** For the structured African groundnut panel, Ne
   is likely 30–80, which would raise the deterministic ceiling. The
   Daetwyler value here is conservative; the LOCO CV is the
   primary reality-check on what the markers can actually predict.
3. **Cluster 3 (Senegal-only) has only 0–1 representatives in SC and
   0 in LC**, so the LOCO partition reduces effectively to
   "Cluster 1 vs Cluster 2" within each cycle. The Senegal-isolated
   ancestry is excluded from the across-pool generalisation test by
   design — those lines are in the full 1,049 panel but were not in
   the APGCORSET trial.
4. **The S1 vs S2 protocol shift identified in the phenotype step
   (plant height and pod / seed dimensions measured as Avg-of-three in
   S2 vs single-plant in S1) propagates into the mean BLUE used as
   the response here.** Future iterations should re-extract the S2
   plant-level data into a season-consistent metric before re-running
   GBLUP.
5. **GBLUP is the simplest model class.** Bayesian alphabet (BayesB,
   BayesCpi, BSLMM) and kernel methods (RKHS) may capture a few of
   the negative-correlation traits better. A short Bayesian-alphabet
   pilot is the natural next step.

## Inputs

| Path                                                  | Source                  |
|-------------------------------------------------------|-------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds`              | Rami 2019 QC + audit    |
| `../phenotype_met_2026/blues_long.tsv`                | Per-(env, trait, T-code) BLUEs |
| `../phenotype_met_2026/heritability_cullis.tsv`       | Per-(env, trait) Cullis H² |
| `../../Aim1/structure_2026/Q_K3.tsv`                          | K = 3 sNMF Q matrix      |

## Outputs

| Path                                       | Content                                                |
|--------------------------------------------|--------------------------------------------------------|
| `01_build_accession_bridge.R`              | Phenotype T-code ↔ genotype name harmonisation         |
| `02_build_G_matrix.R`                      | VanRaden Method 1 G on 282 matched accessions          |
| `03_gblup_cv.R`                            | rrBLUP 5-fold CV per (cycle, trait), 20 reps           |
| `04_cluster_blocked_cv.R`                  | Leave-one-cluster-out CV using K = 3 clusters           |
| `05_figures.R`                             | Headline figures                                       |
| `accession_bridge.tsv`                     | (cycle, T-code) → geno_name + match method             |
| `match_summary.tsv`                        | Per-cycle match-rate counts                            |
| `G_matrix.rds`                             | G, accessions, markers, allele freqs                   |
| `G_diag_summary.tsv` / `kinship_summary.tsv` | Self-relationships, off-diagonal distribution        |
| `gblup_cv_results.tsv`                     | Per (cycle, trait) random-5-fold CV accuracy           |
| `loco_cv_results.tsv` / `loco_cv_summary.tsv` | Per held-out cluster                                |
| `random_vs_loco_compare.tsv`               | Side-by-side comparison                                |
| `figures/fig1_random_vs_loco.{png,pdf}`    | Bar chart, random vs LOCO accuracy                     |
| `figures/fig2_acc_collapse.{png,pdf}`      | Accuracy drop when crossing cluster boundaries         |
| `figures/fig3_kinship_distribution.{png,pdf}` | G-matrix histogram (diagonal + off-diagonal)        |
| `figures/fig4_emp_vs_daetwyler.{png,pdf}`  | Empirical CV vs Daetwyler ceiling                      |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript gs_feasibility_2026/01_build_accession_bridge.R
Rscript gs_feasibility_2026/02_build_G_matrix.R
Rscript gs_feasibility_2026/03_gblup_cv.R
Rscript gs_feasibility_2026/04_cluster_blocked_cv.R
Rscript gs_feasibility_2026/05_figures.R
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`, `ggrepel`. Random seed
`20260604` fixed in `03_gblup_cv.R`; 5 folds × 20 repetitions per
(cycle, trait). The full GBLUP CV sweep runs in about 6 minutes; the
LOCO sweep runs in about 2 minutes.

## Key references

1. VanRaden PM. 2008. Efficient methods to compute genomic predictions.
   *J Dairy Sci* 91:4414–4423.
2. Endelman JB. 2011. Ridge regression and other kernels for genomic
   selection with R package rrBLUP. *Plant Genome* 4:250–255.
3. Daetwyler HD, Villanueva B, Woolliams JA. 2008. Accuracy of
   predicting the genetic risk of disease using a genome-wide
   approach. *PLoS One* 3:e3395.
4. Habier D, Fernando RL, Garrick DJ. 2013. Genomic BLUP decoded:
   a look into the black box of genomic prediction. *Genetics*
   194:597–607.
5. Werner CR *et al.* 2020. How population structure impacts genomic
   selection accuracy in cross-population predictions. *Theor Appl
   Genet* 133:537–550.
6. Pandey MK *et al.* 2020. Translational genomics for achieving
   higher genetic gains in groundnut. *Theor Appl Genet* 133:1679–1702.
7. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in
   peanut (*A. hypogaea*). *Theor Appl Genet* 133:601–610.
8. Bertioli DJ *et al.* 2016. The genome sequences of *A. duranensis*
   and *A. ipaensis*. *Nat Genet* 48:438–446.
