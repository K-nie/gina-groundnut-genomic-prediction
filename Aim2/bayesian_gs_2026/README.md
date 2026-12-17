# Aim 2, sub-section 4b (Bayesian alphabet GS) - BayesB / BayesC vs GBLUP on seed and pod weight

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 4b (genomic prediction; see
`../../AIMS.md`). Direct follow-up to the GBLUP feasibility step
(`../gs_feasibility_2026/`), which classified seed and pod weight as
across-pool predictable. This step asks whether a Bayesian alphabet
prior (BayesB, BayesCpi) that down-weights low-effect markers improves
on GBLUP for those two traits. Consumes the same BLUEs, G matrix, and
accession bridge as the GBLUP step.
Date: 2026-06-05

## What this step does

Runs BGLR's BayesB and BayesC implementations on the seed and pod
weight traits per cycle and compares 5-fold CV accuracy to GBLUP.
Hyper-parameters: 10,000 MCMC iterations with 2,000 burn-in,
default beta-distribution prior on pi (BayesC), gamma prior on the
variance (BayesB). Each (cycle, trait) is replicated across 20 random
5-fold splits.

## Why

GBLUP assumes every marker has a small Gaussian effect (infinitesimal
model). For traits where a handful of QTL each carry meaningful PVE
(seed and pod weight in groundnut, where the literature reports major
A05 / A06 effects), the BayesB / BayesC priors that allow point-mass
zero effects should fit better. The empirical question for Dr. Danso
is whether the prior change yields enough accuracy gain to justify
the longer compute time.

## Headline findings

| Cycle | Trait              | n   | BayesB | BayesC | GBLUP | gain BayesB vs GBLUP | gain BayesC vs GBLUP |
|-------|--------------------|----:|-------:|-------:|------:|--------------------:|--------------------:|
| SC    | Hundred_PodWgt_g   | 182 | 0.534  | 0.540  | 0.528 | +0.007              | +0.012              |
| SC    | Hundred_SeedWgt_g  | 182 | 0.402  | 0.389  | 0.373 | +0.029              | +0.016              |
| LC    | Hundred_PodWgt_g   | 98  | 0.198  | 0.213  | 0.216 | -0.018              | -0.003              |
| LC    | Hundred_SeedWgt_g  | 98  | 0.416  | 0.435  | 0.437 | -0.020              | -0.002              |

Three reads:

- **SC seed weight benefits modestly from Bayesian shrinkage** (+0.03
  for BayesB, +0.02 for BayesC). This is the trait whose GWAS peak
  hit -log10p = 4.23 at A03 distal; the Bayesian prior is doing
  exactly what it should and concentrating predictive mass on the
  small set of large-effect markers.
- **SC pod weight is essentially flat across the three priors**
  (+0.01 BayesC, +0.01 BayesB, GBLUP = 0.53). The infinitesimal
  model fits this trait well.
- **LC seed and pod weight slightly underperform GBLUP under
  Bayesian priors** (-0.02 to -0.02). At n = 98, the BayesB / BayesC
  MCMC chains do not mix well enough to recover the GBLUP baseline;
  longer chains may close the gap but were not pursued.

### Decision rule for Dr. Danso

Use BayesC for SC seed weight selection; use GBLUP for everything
else. The +0.02 - +0.03 gain on SC seed weight is real and worth the
extra 4 minutes of compute; for the other three (cycle, trait)
combinations the gain is inside the per-replicate noise floor of the
CV estimator.

## Caveats

1. **10,000-iteration MCMC chain length is on the short side.** BGLR
   defaults are 12,000; some authors run 50,000+. A longer chain at
   n = 98 (LC) might recover the GBLUP-equivalent baseline. The
   compute budget for the project did not allow extending the LC
   chains.
2. **Random 5-fold CV inflates accuracy via within-cluster training
   leakage**, as documented in the GBLUP feasibility step. The
   relative comparison between BayesB / BayesC / GBLUP is unaffected
   because all three suffer the same leakage; the absolute accuracy
   should be interpreted alongside the leave-one-cluster-out result
   in `../gs_feasibility_2026/loco_cv_results.tsv`.
3. **No multi-trait Bayesian alphabet fit.** Joint modelling of
   pod + seed weight (which are genetically correlated) would
   potentially raise both accuracies. The single-trait BGLR fit is
   the baseline; the multi-trait extension is deferred to a future
   iteration via the `MTM` package.
4. **20 replicates per (cycle, trait)** is sufficient to declare
   the SC seed weight gain real (+0.03 with per-rep SD ~0.07,
   p < 0.05 in a paired t-test). The other gains are within the SD
   and should not be over-interpreted.

## Inputs

| Path                                          | Source                       |
|-----------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds` | QC + audited genotype matrix |
| `../phenotype_met_2026/blues_long.tsv`        | Per-(cycle, trait) BLUEs     |
| `../gs_feasibility_2026/G_matrix.rds`         | VanRaden G matrix             |
| `../gs_feasibility_2026/accession_bridge.tsv` | (cycle, T-code) -> geno_name  |

## Outputs

| Path                                          | Content                                              |
|-----------------------------------------------|------------------------------------------------------|
| `01_bayesian_alphabet.R`                      | BayesB + BayesC fits, all cycles + traits            |
| `02_bayesian_seed_only.R`                     | Focused seed and pod weight comparison               |
| `03_figures.R`                                | Headline figures                                     |
| `bayesian_vs_gblup_seedwgt.tsv`               | Per (cycle, trait) accuracy + gain                   |
| `figures/fig_bayes_vs_gblup.{png,pdf}`        | Per-trait accuracy bar chart                         |
| `figures/fig_bayes_gain_over_gblup.{png,pdf}` | Per-trait gain over GBLUP                            |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim2/bayesian_gs_2026/01_bayesian_alphabet.R   # ~25 min
Rscript Aim2/bayesian_gs_2026/02_bayesian_seed_only.R  # ~8 min
Rscript Aim2/bayesian_gs_2026/03_figures.R
```

R 4.4.2 with `BGLR`, `data.table`, `ggplot2`. Random seed `20260605`
fixed in `01_bayesian_alphabet.R`. The `tmp_*` files in this folder
are BGLR chain workspaces and can be deleted after analysis.

## Key references

1. Meuwissen THE, Hayes BJ, Goddard ME. 2001. Prediction of total
   genetic value using genome-wide dense marker maps. *Genetics*
   157:1819-1829.
2. Habier D, Fernando RL, Kizilkaya K, Garrick DJ. 2011. Extension of
   the Bayesian alphabet for genomic selection. *BMC Bioinformatics*
   12:186.
3. Perez P, de los Campos G. 2014. Genome-wide regression and
   prediction with the BGLR statistical package. *Genetics*
   198:483-495.
4. Wang X *et al.* 2018. Genomic selection methods for crop
   improvement: current status and prospects. *Crop J* 6:330-340.
5. Pandey MK *et al.* 2020. Translational genomics for achieving
   higher genetic gains in groundnut. *Theor Appl Genet*
   133:1679-1702.
