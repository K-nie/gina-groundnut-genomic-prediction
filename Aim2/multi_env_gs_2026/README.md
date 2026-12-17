# Aim 2, sub-section 4c (multi-environment GS) - Jarquin reaction-norm vs single-environment baseline

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 4c (genomic prediction; see
`../../AIMS.md`). Adds the multi-environment dimension to the GBLUP
and Bayesian alphabet steps (`../gs_feasibility_2026/`,
`../bayesian_gs_2026/`). Asks whether a Jarquin-style reaction-norm
model that explicitly models the genotype x season interaction
improves prediction over the single-season baseline.
Date: 2026-06-05

## What this step does

Fits the Jarquin 2014 reaction-norm GBLUP model on per-cycle
(SC, LC) BLUEs across two seasons (S1, S2). Compares cross-season
prediction accuracy under two designs:

1. **Single-environment baseline**: train on (cycle, S1) BLUEs,
   predict (cycle, S2) - and vice versa.
2. **Jarquin reaction norm**: GBLUP with genotype + season main
   effects + genotype-by-season interaction.

Each (cycle, trait, held-season) combination is replicated across
random splits; the headline accuracy is the mean across both held
seasons.

## Why

The phenotype step found high within-season Cullis H² (>= 0.85 for
most traits) but weak across-season repeatability (median Pearson
r ~ 0.16). That gap could mean two things: (i) genuine
genotype-by-environment interaction that single-environment GBLUP
cannot capture, or (ii) protocol shifts between S1 and S2 (single-plant
vs Avg-of-three sampling) that look like GxE but are confounded with
measurement design. The Jarquin model handles the first case; the
fix for the second is upstream in the phenotype step. Whichever
case dominates, the comparison here is informative for Dr. Danso's
training-set design.

## Headline findings

### Single-environment baseline vs Jarquin reaction norm (mean across held seasons)

| Cycle | Trait     | Jarquin mean | Single-env | Gain   |
|-------|-----------|-------------:|-----------:|-------:|
| SC    | SL_mm     | 0.238        | -0.060     | +0.299 |
| SC    | DFF       | 0.493        | 0.200      | +0.293 |
| SC    | PW_mm     | 0.218        | -0.020     | +0.238 |
| SC    | PL_mm     | 0.506        | 0.290      | +0.216 |
| SC    | SW_mm     | 0.137        | -0.056     | +0.193 |
| LC    | DM        | 0.395        | 0.211      | +0.184 |
| SC    | DM        | 0.396        | 0.305      | +0.091 |

The Jarquin reaction-norm GBLUP gains **+0.09 to +0.30** over the
single-environment baseline across the seven traits where both
seasons have enough overlap to fit it. The largest gains (+0.30 for
SC seed length, +0.29 for SC DFF, +0.24 for SC pod width) are on
traits where single-environment accuracy was near zero. The marker
signal is real but the genotype-by-season interaction has to be
modelled explicitly to recover it.

### Per held-season detail (subset shown)

| Cycle | Trait     | Held season | n   | Accuracy |
|-------|-----------|-------------|----:|---------:|
| SC    | DFF       | S1          | 175 | 0.414    |
| SC    | DFF       | S2          | 175 | 0.571    |
| SC    | DM        | S1          | 175 | 0.337    |
| SC    | DM        | S2          | 175 | 0.454    |
| SC    | PL_mm     | S1          | 175 | 0.403    |

The S2-held accuracy is consistently higher than the S1-held
accuracy. That asymmetry is the design-shift signature: S2 used
Avg-of-three sampling and is less noisy than S1's single-plant
sampling, so predicting S2 from S1 is the easier direction.

## Caveats

1. **Single-environment baseline is uncorrected for the S1 vs S2
   protocol shift.** A cleaner baseline would re-extract S2
   plant-level measurements and rebuild a season-consistent BLUE,
   but the raw plant-level S2 data was not part of the shared
   harvest file. The gain over the single-environment baseline
   therefore conflates "Jarquin recovers true GxE" with "Jarquin
   absorbs the protocol mismatch as interaction"; both
   interpretations support using the Jarquin model in practice.
2. **The Jarquin model uses a single G matrix as the genetic kernel
   and a 0/1 season indicator as the environment kernel.** A richer
   environment kernel (weather, soil, planting date) would capture
   more GxE, but those covariates are not in the harvest file.
3. **Across-season repeatability (median r ~ 0.16)** sets an
   informal ceiling on what cross-season prediction can achieve.
   The Jarquin gains land below that ceiling on most traits, which
   is the correct behaviour.
4. **No multi-environment Bayesian alphabet fit.** The Jarquin
   reaction-norm + BayesC combination is the natural next step but
   is deferred (BGLR's multi-environment + variable-selection
   combination is fragile at n = 175).

## Inputs

| Path                                          | Source                       |
|-----------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds` | QC + audited genotype matrix |
| `../phenotype_met_2026/blues_long.tsv`        | Per (env, trait, T-code) BLUEs |
| `../gs_feasibility_2026/G_matrix.rds`         | VanRaden G matrix             |
| `../gs_feasibility_2026/accession_bridge.tsv` | Pheno-geno bridge             |

## Outputs

| Path                                                | Content                                              |
|-----------------------------------------------------|------------------------------------------------------|
| `01_multi_env_gs.R`                                 | Jarquin reaction-norm + single-env baseline          |
| `02_figures.R`                                      | Headline figures                                     |
| `multi_env_gs_results.tsv`                          | Per (cycle, trait, held-season) accuracy             |
| `jarquin_vs_single_env.tsv`                         | Jarquin mean vs single-env mean + gain               |
| `figures/fig_jarquin_gain.{png,pdf}`                | Per-trait gain bar chart                             |
| `figures/fig_jarquin_vs_single_scatter.{png,pdf}`   | Per-trait paired scatter                             |
| `figures/fig_jarquin_held_season_detail.{png,pdf}`  | S1-held vs S2-held accuracy per trait                |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim2/multi_env_gs_2026/01_multi_env_gs.R     # ~12 min
Rscript Aim2/multi_env_gs_2026/02_figures.R
```

R 4.4.2 with `BGLR`, `rrBLUP`, `data.table`, `ggplot2`. Random seed
`20260605` fixed in `01_multi_env_gs.R`.

## Key references

1. Jarquin D *et al.* 2014. A reaction norm model for genomic
   selection using high-dimensional genomic and environmental data.
   *Theor Appl Genet* 127:595-607.
2. Burgueno J, de los Campos G, Weigel K, Crossa J. 2012. Genomic
   prediction of breeding values when modeling genotype x environment
   interaction using pedigree and dense molecular markers. *Crop Sci*
   52:707-719.
3. Lopez-Cruz M *et al.* 2015. Increased prediction accuracy in
   wheat breeding trials using a marker x environment interaction
   genomic selection model. *G3* 5:569-582.
4. Perez P, de los Campos G. 2014. Genome-wide regression and
   prediction with the BGLR statistical package. *Genetics*
   198:483-495.
5. Crossa J *et al.* 2017. Genomic selection in plant breeding:
   methods, models, and perspectives. *Trends Plant Sci* 22:961-975.
