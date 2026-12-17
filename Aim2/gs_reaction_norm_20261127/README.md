# Season-aware (reaction-norm) genomic prediction: CV1 and CV2

Author: Benjamin Narh-Madey · Run: 27 Nov 2026 · Supersedes `Aim2/multi_env_gs_2026` (Jarquin), whose reported "+0.09 to +0.30" gains came from a different design and a mis-assigned trait.

## Question (analysis 5)
Genotype × season variance is large for the agronomic traits (`Aim2/phenotype_twostage_20261126`). How much of that season-to-season re-ranking can a genomic reaction-norm model recover?

## Inputs
- Season-specific genotype BLUEs (single-trial BLUEs, `Aim2/phenotype_twostage_20261126/single_trial_blues.tsv`) for the 8 traits scored in both seasons, joined through the corrected bridge.
- Only lines with records in both seasons: SC 179, LC 96. LC T39 is excluded because its accession label differs between seasons.
- Values standardised within trial.
- VanRaden G from `Aim2/analysis_inputs_20261126`.

## Methods (R 4.4.2, BGLR 1.1.4; 5,000 iterations, 1,000 burn-in; seed 20261127)
- **M1:** y = season + Zg, g ~ N(0, σ²g G).
- **M2:** M1 + g × season, with kernel (Z G Z′) ∘ (Zs Zs′) (Jarquín et al. 2014, season incidence as the environment kernel).
- **CV1 (new lines):** 5 folds of genotypes; all records of the fold masked.
- **CV2 (known lines, missing season):** for fold genotypes, one randomly chosen season record is masked and the other is kept (Burgueño et al. 2012).
- 2 repeats × 5 folds. Accuracy = Pearson r between prediction and observed value among masked records, computed within each season and averaged.

## Results (`reaction_norm_cv_summary.tsv`)
| | Mean M1 | Mean M2 | M2 − M1 | Tests where M2 > M1 |
|---|---|---|---|---|
| CV1 (new lines) | 0.256 | 0.271 | +0.014 | 5 of 16 |
| CV2 (known lines, new season) | 0.329 | 0.310 | −0.019 | 4 of 16 |

- **The reaction-norm kernel adds almost nothing.** Gains of ≥ 0.05 appear only for:
  - SC plant height: CV1 +0.08, CV2 +0.07
  - SC seed width (CV1 +0.09) and SC seed length (CV1 +0.07)
  - LC shelling %: CV1 +0.13 and CV2 +0.08, from near-zero baselines (−0.05 and 0.00)

  For most other traits M2 is equal or slightly worse.
- **One season of a line's own data helps more than any model term.** CV2 beats CV1 by about 0.07 on average (0.33 vs 0.26).
- **Interpretation.** With two seasons and no environmental covariates, the season-specific part of genotype performance is not predictable from markers. This is consistent with the low between-season genetic correlations and supports testing lines across seasons rather than modelling G × S from two environments.

## Caveats
- Two environments is the minimum for a G × S kernel. With more seasons or weather covariates (e.g. rainfall during pod filling) the kernel could do better; that is untested here.
- Fold-level accuracies are noisy (`reaction_norm_cv_folds.tsv`). Differences under ~0.05 should be read as no difference.
- Seed and pod weight are absent because they were scored in season 2 only.

## Reproduce
```sh
Rscript Aim2/gs_reaction_norm_20261127/01_reaction_norm_cv1_cv2.R   # ~3 h on 12 cores
```


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Mean over traits: M2 − M1 +0.005 (CV1), −0.003 (CV2); CV2 − CV1 ≈ 0.13 (0.43 vs 0.30).

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
