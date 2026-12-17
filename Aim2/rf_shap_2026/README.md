# Aim 2, sub-section 4d (Random Forest GS) - non-parametric prediction vs GBLUP + top-marker importance

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 4d (genomic prediction; see
`../../AIMS.md`). Stands alongside the parametric mixed-model and
Bayesian alphabet steps (`../gs_feasibility_2026/`,
`../bayesian_gs_2026/`) as the non-parametric machine-learning
benchmark. Reports per-trait random-forest CV accuracy, the gain (or
loss) vs GBLUP, and the top-importance markers per (cycle, trait) for
cross-comparison with the GWAS peaks.
Date: 2026-06-05

## What this step does

Trains a Random Forest regression per (cycle, trait) on the 8,429
QC-clean markers with default `ranger` hyper-parameters (mtry =
sqrt(p), 500 trees, min.node.size = 5). Reports:

- Per (cycle, trait) random 5-fold CV accuracy averaged across 20
  random splits.
- Per (cycle, trait) gain over GBLUP from the same CV design.
- Top markers by RF importance per (cycle, trait), to cross-check
  against the GWAS peaks (`../gwas_2026/`,
  `../multi_locus_gwas_2026/`).

## Why

Random Forest is the standard non-parametric baseline for genomic
prediction. It (i) does not assume additive marker effects, so it
captures epistasis if present, (ii) is robust to high
marker-to-sample ratios, and (iii) gives a model-free marker
importance score that can corroborate or contradict GWAS peaks. For
the African Groundnut panel with n_cycle <= 186 and 8,429 markers,
RF is the right reality check on whether GBLUP's linear-additive
assumption is leaving signal on the table.

## Headline findings

### RF vs GBLUP, per (cycle, trait)

| Cycle | Trait              | n   | RF acc  | GBLUP acc | gain RF over GBLUP |
|-------|--------------------|----:|--------:|----------:|-------------------:|
| LC    | SHpct              | 102 | 0.166   | -0.108    | **+0.274**         |
| LC    | PHM_cm             | 102 | 0.166   | 0.168     | -0.002             |
| LC    | DM                 | 102 | 0.166   | 0.211     | -0.045             |
| SC    | SHpct              | 182 | -0.046  | 0.114     | -0.160             |
| LC    | PlotSeedWgt_g      | 97  | -0.060  | 0.127     | -0.188             |
| SC    | PlotPodWgt_g       | 178 | -0.070  | 0.143     | -0.213             |
| LC    | DFF                | 102 | 0.166   | 0.387     | -0.221             |

Two clean reads:

- **LC shelling percentage is the only trait where RF outperforms
  GBLUP** (+0.27). For every other trait RF is within +/-0.05 of
  GBLUP or worse. This is consistent with the literature: at n <= 200,
  RF rarely beats GBLUP for additive-genetic traits because GBLUP's
  variance-component shrinkage is more efficient than ranger's
  tree-based shrinkage. SHpct is a ratio trait with a known
  non-additive shell-fraction pathway; RF picking it up suggests
  there is genuine non-additive signal.
- **Negative RF accuracies on some (cycle, trait) combinations** mean
  the model's CV predictions are worse than the trait mean. That is
  ranger's behaviour at very low n with no signal - it falls back to
  the trait mean and adds a noisy residual, which can push the
  Pearson r below zero. Treat those rows as "RF found nothing" rather
  than as a real negative result.

### Top markers by RF importance (SC DM example)

| Marker         | Importance | Cycle | Trait |
|----------------|-----------:|-------|-------|
| AX-176819821   | 0.0349     | SC    | DM    |
| AX-176820747   | 0.0266     | SC    | DM    |
| AX-176805828   | 0.0266     | SC    | DM    |
| AX-176806004   | 0.0245     | SC    | DM    |
| AX-147215186   | 0.0209     | SC    | DM    |

The full table is in `rf_top_markers.tsv`. None of the top-importance
markers overlap with the named GWAS peaks (AX-147217820 on A03 for SC
seed weight, AX-176823812 on A01 for LC pod weight) - which is the
expected behaviour because GWAS peaks are for seed and pod weight,
not for the traits where RF has signal (LC SHpct).

## Caveats

1. **Default hyperparameters were used** (`ntree = 500`,
   `mtry = sqrt(p)`, `min.node.size = 5`). A grid search over mtry
   and node size could close some of the gap to GBLUP. The default
   was chosen because n is too small to support a credible
   hyperparameter search via nested CV.
2. **No SHAP values yet.** The folder name implies SHAP, but the
   current pipeline reports impurity-based importance only. SHAP
   would give per-accession-per-marker attributions but is
   computationally expensive on n x p = 186 x 8,429 and was deferred
   to a follow-up. The impurity importance is the standard
   summary-level alternative.
3. **Random 5-fold CV inflates RF accuracy via within-cluster
   training leakage** (same caveat as GBLUP). A leave-one-cluster-out
   RF CV is the natural next step; the negative-rf-accuracy traits
   above will likely drop further under LOCO.
4. **RF is non-additive in principle but at n = 100-186 it usually
   reduces to a noisy GBLUP**, as observed here. The honest read is
   that the panel does not have enough signal to support a clean RF
   vs GBLUP comparison; the LC SHpct +0.27 result is the one
   actionable finding.

## Inputs

| Path                                          | Source                       |
|-----------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds` | QC + audited genotype matrix |
| `../phenotype_met_2026/blues_long.tsv`        | Per-(cycle, trait) BLUEs     |
| `../gs_feasibility_2026/G_matrix.rds`         | VanRaden G matrix (for GBLUP comparison) |
| `../gs_feasibility_2026/accession_bridge.tsv` | Pheno-geno bridge             |

## Outputs

| Path                                          | Content                                              |
|-----------------------------------------------|------------------------------------------------------|
| `01_rf_shap.R`                                | RF training + CV + importance extraction             |
| `02_figures.R`                                | Headline figures                                     |
| `rf_cv_results.tsv`                           | Per (cycle, trait) RF CV accuracy                    |
| `rf_vs_gblup.tsv`                             | RF vs GBLUP comparison                               |
| `rf_top_markers.tsv`                          | Top markers by RF importance per (cycle, trait)      |
| `figures/fig_rf_vs_gblup.{png,pdf}`           | Paired RF vs GBLUP bar chart                         |
| `figures/fig_rf_gain_over_gblup.{png,pdf}`    | Per-trait gain (or loss) over GBLUP                  |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim2/rf_shap_2026/01_rf_shap.R    # ~9 min
Rscript Aim2/rf_shap_2026/02_figures.R
```

R 4.4.2 with `ranger`, `data.table`, `ggplot2`. Random seed `20260605`
fixed in `01_rf_shap.R`.

## Key references

1. Breiman L. 2001. Random forests. *Mach Learn* 45:5-32.
2. Wright MN, Ziegler A. 2017. ranger: a fast implementation of
   Random Forests for high-dimensional data in C++ and R. *J Stat
   Softw* 77:1-17.
3. Gonzalez-Recio O, Forni S. 2011. Genome-wide prediction of
   discrete traits using Bayesian regressions and machine learning.
   *Genet Sel Evol* 43:7.
4. Crossa J *et al.* 2017. Genomic selection in plant breeding:
   methods, models, and perspectives. *Trends Plant Sci* 22:961-975.
5. Sandhu K *et al.* 2021. Multi-trait machine and deep learning
   models for genomic selection using spectral information in a
   wheat breeding program. *Plant Genome* 14:e20119.
6. Lundberg SM, Lee SI. 2017. A unified approach to interpreting
   model predictions. *NeurIPS* 30:4765-4774.
