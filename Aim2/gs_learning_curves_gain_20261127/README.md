# Training-set learning curves and genomic vs phenotypic selection

Author: Benjamin Narh-Madey · Run: 27 Nov 2026

## Questions
- **Analysis 3:** how many training lines does genomic prediction need within each subspecies, and what accuracy would larger training sets reach?
- **Analysis 4:** under what conditions does genomic selection (GS) beat phenotypic selection (PS) for seed and pod weight?

## Inputs
`Aim2/analysis_inputs_20261126` (y_c, VanRaden G, 283 lines, subspecies from K = 3 sNMF). Heritabilities from `Aim2/phenotype_twostage_20261126`.

## Methods (R 4.4.2, rrBLUP 4.6.3; seed 20261127)
- **Learning curves (`01`).** Within each subspecies, a fixed random test set (20 C1 or 40 C2 lines) per repeat, 30 repeats.
  - Training sizes: C1 15, 25, 35, 50, 65 and all remaining lines; C2 15, 25, 40, 60, 90, 120 and all remaining lines.
  - GBLUP: `mixed.solve` with cycle as fixed effect when both cycles are present.
  - Predictive ability (PA) = Pearson r(GEBV, y_c).
- **Daetwyler fit.** Daetwyler et al. (2008, 2010): PA(N) = h·√(N h²/(N h² + Me)), with h² the genomic heritability of y_c within the subspecies (REML; σ²u·mean(diag G)/(σ²u·mean(diag G) + σ²e)). Me is fitted by NLS to the mean curve and extrapolated to N = 150, 300, 500. Me is an empirical fit, not a population-genetic estimate.
- **Random 5-fold CV within subspecies** (10 repeats) gives PA at the full current training size.
- **GS vs PS (`02`, seed and pod weight only).** R = i·r·σA/L, so R_GS/R_PS = (r_GS/r_PS)·(L_PS/L_GS).
  - r_PS = √H², with H² the single-trial Cullis H² of the S2 entry mean (seed and pod weight were scored in S2 only), weighted by each subspecies' line counts in SC and LC.
  - r_GS = PA/√H².
  - Break-even cycle-length ratio = r_PS/r_GS.
- **Why only seed and pod weight.** For the 8 two-season traits, σ²G×S ≥ σ²G. The across-season mean then mixes genotype with shared season response, and PA/√H² gave impossible values (plant height C2: 1.47; table in `gs_vs_ps_response_ratio.tsv`, kept for the record). Disease traits were not included because their heritabilities need the same Cullis correction and a two-season model on AUDPC.

## Results
**Learning curves (`daetwyler_fit_extrapolation.tsv`, PA):**

| Trait | Subspecies | Now (N) | N = 150 | N = 300 | N = 500 | √h² ceiling |
|---|---|---|---|---|---|---|
| Hundred-seed weight | C1 | 0.34 (71) | 0.44 | 0.48 | 0.50 | 0.54 |
| Hundred-seed weight | C2 | 0.32 (143) | 0.37 | 0.46 | 0.52 | 0.68 |
| Hundred-pod weight | C1 | 0.28 (71) | 0.37 | 0.42 | 0.44 | 0.47 |
| Hundred-pod weight | C2 | 0.49 (143) | 0.56 | 0.62 | 0.65 | 0.70 |
| Rust severity | C1 / C2 | 0.37 / 0.37 | 0.48 / 0.41 | 0.55 / 0.48 | 0.59 / 0.52 | |
| Plant height | C1 / C2 | 0.11 / 0.44 | | 0.12 / 0.54 | | |

Genomic h² differs sharply between subspecies for several traits. Plant height is 0.06 in C1 and 0.41 in C2. Seed width is 0.56 in C1 and 0.05 in C2. Seed length is 0.52 in C1 and 0.07 in C2.

**GS vs PS (`gain_seed_pod_weight.tsv`):** [Superseded for the manuscript: the break-even values in §3.6, Fig. 6b and the Abstract come from `learning_curve_sensitivity.tsv` (script 03, redrawn test set, N_now 71/143). This table and the file below are kept as the earlier script-02 record (N_now 74/146).]

| Trait | Subspecies | H² | r_PS | r_GS now | Break-even L_PS/L_GS now | at N = 300 | at N = 500 |
|---|---|---|---|---|---|---|---|
| Seed weight | C1 | 0.96 | 0.98 | 0.36 | 2.74 | 1.98 | 1.89 |
| Seed weight | C2 | 0.98 | 0.99 | 0.34 | 2.92 | 2.13 | 1.89 |
| Pod weight | C1 | 0.96 | 0.98 | 0.32 | 3.02 | 2.30 | 2.20 |
| Pod weight | C2 | 0.97 | 0.99 | 0.48 | 2.04 | 1.57 | 1.50 |

**Interpretation.** Seed and pod weight are so heritable within a trial that phenotypic selection on entry means is nearly as accurate as possible. GS gains per year only by shortening the cycle:
- by more than about 2–3× at today's training sizes;
- by about 1.5–2.3× once each subspecies has 300 training lines.

## Caveats
- r_PS assumes selection on a replicated single-season entry mean. The low between-season correlations of the other traits suggest that single-season seed-weight values may also re-rank across seasons, which is untested because seed weight was scored in one season only. If they do, r_PS is overstated and GS looks better than shown here.
- Equal selection intensity and σA for both methods.
- The learning-curve extrapolation assumes the panel's relatedness structure persists at larger N.

## Reproduce
```sh
Rscript Aim2/gs_learning_curves_gain_20261127/01_learning_curves_and_gain.R
Rscript Aim2/gs_learning_curves_gain_20261127/02_gain_seed_pod_weight.R
```

## Correction: the extrapolation depends on the fixed ceiling (26 Nov 2026, script 03)
Round-1 review found that the fit in `01` fixed h² at the REML genomic h² and fitted only Me. The observed curves are nearly flat, so the imposed ceiling, not the data, set the projected accuracies. `03_learning_curve_sensitivity.R` compares that fixed-h² fit with a free fit of h² and Me. Each fit gets a 500-resample bootstrap over the 30 repeats (seed 20261129). Output is in `learning_curve_sensitivity.tsv`.

| Trait | Subspecies | PA at N = 500, fixed h² (95% CI) | PA at N = 500, free h² (95% CI) | Break-even L_PS/L_GS at N = 500, fixed / free |
|---|---|---|---|---|
| Seed weight | C1 | 0.50 (0.48–0.52) | not identified (free fit fails) | 1.89 / — |
| Seed weight | C2 | 0.52 (0.47–0.56) | 0.37 (0.30–0.45); free h² 0.16 | 1.89 / 2.64 (2.16–3.30) |
| Pod weight | C1 | 0.44 (0.41–0.45) | not identified | 2.20 / — |
| Pod weight | C2 | 0.65 (0.63–0.66) | 0.52 (0.48–0.56); free h² 0.28 | 1.50 / 1.89 (1.75–2.04) |

**Corrected conclusion.** The current-size break-even ratios (2.04–3.02, from `02`) stand. The values for larger training sets are not identified by these data. The free fit gives a break-even of about 1.9–2.6 at N = 500 for fastigiata, and it cannot be fitted for hypogaea. The earlier "about 1.5–2.3× once each subspecies has 300 lines" is superseded. Report projections as a range from the two fits, and only for C2.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- PA at the largest training set: seed 0.36 (C1, 71) / 0.32 (C2, 143); pod 0.32 / 0.49. H² for seed and pod weight 0.98.
- The manuscript now takes current-size break-even from `learning_curve_sensitivity.tsv` (`breakeven_now` = H²/PA_now, the learning-curve PA): seed 2.71 (C1), 3.06 (C2); pod 3.07, 1.99. `gs_vs_ps_response_ratio.tsv` (02) still uses the CV accuracy at 74/146 lines and is no longer cited.
- C2 at 500 lines: seed PA 0.52 (fixed h²) / 0.37 (free), break-even 1.90 / 2.66; pod 0.65 / 0.52, break-even 1.51 / 1.90. C1: free fit not identified for seed; pod free fit M_e ≈ 1.9 (implausible); no C1 projection is reported.

- **Note (Round 6):** any earlier statement in this README that the 2.04–3.02 (or other CV-based) break-even ratios stand is superseded by the learning-curve values above (`breakeven_now`).

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
