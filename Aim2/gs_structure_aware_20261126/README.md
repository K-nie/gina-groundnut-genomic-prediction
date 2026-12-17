# Structure-aware genomic prediction: does the subspecies boundary limit GBLUP?

Author: Benjamin Narh-Madey · Run: 26–27 Nov 2026 · Supersedes the LOCO analysis in `Aim2/gs_feasibility_2026/04_cluster_blocked_cv.R`.

## Question (H1)
Is a genomic prediction model trained on the other subspecies (hypogaea C1 ↔ fastigiata C2) less accurate than one trained within the target subspecies, when both use the same number of training lines and predict the same test lines?

## Why the old design was replaced
The October manuscript's headline "seed and pod weight carry across pools (LOCO r = 0.44–0.55)" was a single short-cycle fold: train on 166 lines, test on 16 C1 lines (95% CI for r = 0.55: 0.08–0.82). In the long-cycle panel the same traits did not transfer (r = −0.21 to 0.09). LOCO also confounded training size with the boundary. The bridge errors and the single "C3" line are fixed upstream (`accession_bridge_corrected_20261126`).

## Inputs
`Aim2/analysis_inputs_20261126/`: 283 distinct lines: 97 C1 and 186 C2 (98 C1 cycle records, because Ug-164 ICGV SM 06518 is in both cycles), y_c = trait standardised within cycle, VanRaden G on 7,681 markers.

## Methods (R 4.4.2, rrBLUP 4.6.3)
- **GBLUP.** `mixed.solve(y_train, X = [1, cycle], K = G_train)`. Test-line GEBV = G_test,train G_train⁻¹ û_train.
- **Script 01: pooled cycles, 20 repeats × 5 folds of the target subspecies** (seed 20261126). Three schemes predict the same test fold:
  - *within*: train on the other target folds, subsampled to n_train.
  - *cross*: train on n_train random lines of the other subspecies.
  - *pooled*: train on the other target folds plus all lines of the other subspecies.

  n_train = min(target training folds, other subspecies): 72–78 when the target is C1 (fold-level minimum 72, from `structure_aware_cv_folds.tsv`), 91–97 when it is C2. Accuracy is the Pearson r in the test fold, averaged per repeat. The 95% interval is the 2.5–97.5 percentiles over repeats (descriptive only; inference in the manuscript uses the corrected resampled t-test of script 03). The paired difference *within − cross* is the test statistic.
- **Script 02: deconfounding control.** Subspecies and trial are confounded (LC 81 C1 / 20 C2; SC 17 C1 / 166 C2), so script 01's cross sets also come mostly from the other trial. Script 02 keeps all lines within one cycle:
  - LC, target C1: within = 20 random C1-LC lines; cross = the 20 C2-LC lines.
  - SC, target C2: within = 16–17 C2-SC lines; cross = the 16–17 C1-SC lines.
  - 50 repeats × 5 folds (seed 20261127).
- **Reference.** Random 5-fold CV on all lines, 20 repeats.

## Results
**Script 01 (`structure_aware_cv_summary.tsv`).** within − cross > 0 for all 26 trait × target tests (mean +0.20). The repeat interval excludes 0 in 17 of 26. Seven cross-trained models have negative accuracy.

| Trait | Target | Within | Cross | Within − cross (95% interval) | Pooled − within |
|---|---|---|---|---|---|
| Hundred-seed weight | C1 | 0.36 | 0.31 | 0.06 (−0.03, 0.18) | +0.06 (0.02, 0.09) |
| Hundred-seed weight | C2 | 0.32 | 0.18 | 0.14 (0.07, 0.20) | +0.08 (0.03, 0.15) |
| Hundred-pod weight | C1 | 0.31 | 0.15 | 0.16 (0.02, 0.32) | −0.03 |
| Hundred-pod weight | C2 | 0.45 | 0.20 | 0.25 (0.15, 0.32) | +0.05 |
| Seed width | C1 / C2 | 0.37 / 0.08 | −0.17 / −0.14 | 0.54 / 0.22 (both exclude 0) | −0.03 / −0.09 |
| Shelling % | C1 / C2 | 0.27 / 0.15 | −0.22 / −0.16 | 0.49 / 0.31 (both exclude 0) | −0.16 / −0.07 |
| Rust severity | C1 / C2 | 0.35 / 0.34 | 0.25 / 0.24 | 0.10 / 0.11 | +0.03 / +0.06 |

Adding the other subspecies to the training set improved accuracy in 5 of 26 tests (both seed-weight targets, ELS-C2, both LLS targets) and reduced it in 2 (shelling %-C1, seed width-C2).

**Random 5-fold CV, all lines (`random_cv_pooled_summary.tsv`):**

| Trait | r |
|---|---|
| Hundred-seed weight | 0.37 (0.32–0.40) |
| Hundred-pod weight | 0.41 |
| Plant height | 0.36 |
| Rust | 0.38 |
| ELS | 0.35 |
| LLS | 0.36 |
| Shelling % | 0.13 |
| Seed length / width | 0.17 |

**Script 02, within one trial (`within_cycle_deconfounded_summary.tsv`).** within > cross in 23 of 26 tests (mean +0.18). The interval excludes 0 in 11 of 26, despite n_train of 16–20. Examples: LC seed weight 0.35 vs −0.06; LC pod weight 0.30 vs −0.26; SC shelling % 0.10 vs −0.18. The three tests where cross ≥ within: SC pod weight (within 0.40 vs cross 0.47), LC plant height (0.07 vs 0.09), SC pod width (0.09 vs 0.09). SC rust is near-equal (0.21 vs 0.19).

**Interpretation.** The subspecies boundary cuts genomic prediction accuracy for most traits, and the gap persists when trial is held constant. Rust and, in the short-cycle trial, pod weight transfer best. Seed and pod dimensions and shelling percentage do not transfer, and a model trained on the other subspecies can rank lines worse than chance. For seed weight, adding the other subspecies to a within-subspecies training set gives a small gain (+0.06 to +0.08).

## Caveats
- The C1 test folds hold only 18–19 lines; per-fold r is noisy, which is why intervals are taken over repeats.
- The script-02 training sets are tiny (16–20 lines). They test the direction of the effect, not deployable accuracies.
- y_c is standardised within cycle. Absolute mean differences between subspecies do not enter the accuracy, which measures ranking only.

## Reproduce
```sh
Rscript Aim2/gs_structure_aware_20261126/01_structure_aware_gs.R      # ~7 min
Rscript Aim2/gs_structure_aware_20261126/02_within_cycle_deconfounded.R
```

## Correction: intervals over CV repeats are too narrow (26 Nov 2026, script 03)
The 2.5–97.5% intervals above are percentiles over CV repeats. Each repeat re-splits the same lines, so the spread leaves out between-sample variance. This is pseudoreplication, flagged independently by two reviewers. `03_corrected_resampled_ttest.R` applies the corrected resampled t-test (Nadeau & Bengio 2003) to the fold-level within − cross differences: var = (1/J + n_test/n_train)·s², df = J − 1. Output is in `corrected_resampled_ttest.tsv`.

| Design | Tests | within − cross > 0 | Corrected 95% CI excludes 0 | Holm p < 0.05 | Mean difference |
|---|---|---|---|---|---|
| Paired, pooled cycles (script 01) | 26 | 26 | 5 | 0 | 0.199 |
| Within one trial (script 02) | 26 | 23 | 1 | 0 | 0.184 |

[Superseded by the cleaned-data re-run below: 6/26 paired and 2/26 within-trial intervals exclude zero.] Pre-cleaning, under the corrected test, the individual intervals that exclude 0 were pod weight C2, pod length C1, seed length C1, seed width C1 and shelling % C2 (script 01), and LC pod weight C1 (script 02). **Corrected conclusion.** The evidence that cross-subspecies training loses accuracy rests on the consistent direction across traits, designs, models and the semi-simulation. Single trait × target tests are underpowered. The earlier counts of "17 of 26" and "11 of 26" intervals excluding 0 are superseded.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Paired design: within > cross in 24/26 tests (was 26/26), mean d 0.17 (was 0.20); corrected-t interval excludes zero in 6/26; Holm < 0.05 in 1/26 (pod length, C2, p_Holm 0.005).
- Within-one-trial: 23/26 positive, mean d 0.20, 2/26 intervals exclude zero (LC pod weight, LC seed length).
- `04_pooled_vs_within_matched.R` (new; size-matched pooling test, replaces the confounded pooled arm of 01): pooled − within_full mean +0.004 (14/26 positive), with subspecies fixed effect +0.006 (15/26); one interval above zero (seed weight C2, +0.07, 0.01 to 0.12, p_Holm 0.38); no Holm < 0.05. The `pooled` column of `structure_aware_cv_summary.tsv` is no longer used in the manuscript.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.

## Re-run, 15 Dec 2026 (ten one-season disease lines dropped)
Disease traits now use 274 lines (91 C1, 183 C2); other traits unchanged. Paired design: within > cross in 25 of 26 tests, mean difference 0.160; 5 of 26 corrected intervals exclude zero (rust C2 no longer does); 1 of 26 Holm-significant (pod length, C2). n_train 72–78 (C1 target) and 91–97 (C2 target). Pooled vs within (matched folds): mean +0.001, 15 of 26 positive; with subspecies fixed effect +0.003, 15 of 26. Within one trial: 22 of 26 positive, mean 0.20, 2 of 26 intervals exclude zero. Random CV: seed 0.38, pod 0.42, ELS 0.39, LLS 0.39, rust 0.42.
