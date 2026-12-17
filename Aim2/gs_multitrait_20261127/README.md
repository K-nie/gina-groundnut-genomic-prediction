# Multi-trait prediction of seed weight, and genetic correlations among diseases and seed weight

Author: Benjamin Narh-Madey · Run: 27 Nov 2026

## Questions
- **Analysis 6:** hundred-seed and hundred-pod weight were scored only in season 2. Can cheap season-1 single-plant measurements of a new line stand in for them in a genomic model?
- **Analysis 7:** how strongly are early leaf spot (ELS), late leaf spot (LLS), rust and seed weight genetically correlated? Does selecting for resistance cost seed weight?

## Inputs
- `Aim2/analysis_inputs_20261126` (y_c, G; one record per genotype, cycles pooled).
- Season-1 single-trial BLUEs (`Aim2/phenotype_twostage_20261126/single_trial_blues.tsv`) of seed length, seed width and plant seed weight. These were joined through the corrected bridge and z-scored within trial.

## Methods (R 4.4.2, BGLR 1.1.4, rrBLUP 4.6.3; seed 20261127)
**Analysis 6.** 5 folds × 3 repeats, 274 lines. The focal trait is masked for the test fold. Three predictors:
- **ST:** single-trait GBLUP (`mixed.solve`).
- **MT:** 4-trait GBLUP (`BGLR::Multitrait`, UN genetic and residual covariance; 6,000 iterations, 1,500 burn-in). Test lines keep their season-1 secondary records.
- **PHEN:** linear regression of the focal trait on the three season-1 traits, fitted on the training lines.

Accuracy is r(prediction, y_c) in the fold.

**Analysis 7.** 4-trait `BGLR::Multitrait` on ELS severity, LLS severity, rust severity and seed weight (283 lines, 274 with seed weight). 20,000 iterations, 5,000 burn-in, thin 10. r_g per posterior sample from `Omega` (vech order), with 95% posterior intervals. Phenotypic correlations are reported alongside.

## Results
**Analysis 6 (`mt_seedweight_cv_summary.tsv`).** Season-1 single-plant traits add no predictive value.

| Focal trait | ST | MT | PHEN | MT − ST (range over repeats) |
|---|---|---|---|---|
| Seed weight | 0.39 | 0.40 | 0.20 | +0.007 (0.000, 0.016) |
| Pod weight | 0.43 | 0.43 | 0.16 | 0.000 (−0.003, 0.003) |

On their own, these traits predict the season-2 traits weakly (0.16–0.20). This is consistent with the low season-to-season repeatability and the S1 single-plant protocol.

**Analysis 7 (`disease_seedweight_genetic_correlations.tsv`).**

| Pair | r_g (95% CrI) | r_p |
|---|---|---|
| ELS – LLS | 0.93 (0.86, 0.97) | 0.85 |
| ELS – rust | 0.35 (0.01, 0.65) | 0.30 |
| LLS – rust | 0.36 (0.02, 0.65) | 0.28 |
| ELS – seed weight | −0.23 (−0.58, 0.20) | −0.17 |
| LLS – seed weight | −0.24 (−0.59, 0.20) | −0.19 |
| Rust – seed weight | −0.18 (−0.51, 0.18) | −0.09 |

- **The two leaf spots share almost all their genetic control** (r_g 0.93). Their AUDPC scores were taken on the same plots at the same times, so part of this may come from co-scoring the two diseases, not only shared resistance genes.
- **Rust is only weakly genetically linked to leaf spots.**
- **No detectable genetic trade-off** between resistance and seed weight (all intervals include 0).

## Caveats
- Disease phenotypes are AUDPC BLUEs averaged over the two seasons. Their heritabilities were not re-estimated with the corrected Cullis formula (old values are inflated; see `Aim1/review_reanalysis_20261126`).
- The inverse-Wishart prior shrinks r_g toward 0 when information is weak (see `gs_mechanism_20261127`). Here all traits are measured on the same lines, so identification is far better than in the between-subspecies model.

## Reproduce
```sh
Rscript Aim2/gs_multitrait_20261127/01_multitrait_seedweight_and_disease_rg.R
```


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- The multi-trait result changed direction after cleaning (S1 zero dimensions removed): MT − ST +0.09 for seed weight (0.38 → 0.48) and +0.07 for pod weight (0.44 → 0.51); season-1 traits alone 0.50 and 0.45; n = 269.
- Disease r_g (Bayes): ELS–LLS 0.78 (0.60–0.90); rust–ELS −0.25, rust–LLS −0.31; disease–seed −0.02 to −0.26, all intervals include zero.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
