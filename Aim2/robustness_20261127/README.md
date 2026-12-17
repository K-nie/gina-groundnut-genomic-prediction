# Robustness checks for the three main findings (2026-11-27)

Author: Benjamin Narh-Madey

## Why

Each headline finding of the rewritten GINA paper rests on one primary method.
This folder re-tests each finding with methods that make different assumptions,
so a reviewer cannot attribute the result to one model choice. Each script
answers one question:

| Script | Finding tested | Primary analysis it checks |
|---|---|---|
| `01_season_effect_robustness.R` | H2: genotype × season interaction dominates several traits | lme4 two-season models, `Aim2/phenotype_twostage_20261126` |
| `02_subspecies_gap_model_robustness.R` | H1: prediction trained on the other subspecies is less accurate | paired GBLUP within vs cross, `Aim2/gs_structure_aware_20261126/01` |
| `03_gwas_robustness.R` | H3: candidate loci from the pooled scan | EMMAX P3D + permutation, `Aim2/gwas_pooled_20261126` |
| `04_disease_rg_reml_and_ldphase_alt.R` | disease genetic correlations; LD-phase mechanism | BGLR Multitrait (`gs_multitrait_20261127`); LD phase (`gs_mechanism_20261127`) |

## Inputs

- `Aim2/analysis_inputs_20261126/phenotypes_long.tsv`: per-cycle genotype BLUEs (y) and the within cycle × trait standardised value (y_c). Corrected bridge, 283 lines.
- `Aim2/analysis_inputs_20261126/geno_phenotyped_lines.rds`: M (283 × 7,681), map, VanRaden G.
- `Aim2/phenotype_twostage_20261126/`: plot-level data and the lme4 r_B used for comparison.
- `Aim1/reproducibility_2026/genotfinal.rds` + `Aim2/gwas_2026/marker_map.tsv` + `Aim1/structure_2026/Q_K3.tsv`: all 1,049 lines, used by 04(b).

## Commands

```bash
cd "Aim2/robustness_20261127"
Rscript 01_season_effect_robustness.R > run_01.log 2>&1
Rscript 02_subspecies_gap_model_robustness.R > run_02.log 2>&1   # ~2.5 h
Rscript 03_gwas_robustness.R > run_03.log 2>&1                   # ~10 min
Rscript 04_disease_rg_reml_and_ldphase_alt.R > run_04.log 2>&1
```

Seeds: 20261128 in 02–04. Software: R 4.4.2 (x86_64-apple-darwin20), data.table 1.18.2.1, lme4 1.1.35.1, sommer 4.4.5, rrBLUP 4.6.3, BGLR 1.1.4 (`sessionInfo_01.txt`).

## Methods and results

### 01: season effect (H2)

(a) **sommer REML with a separate residual variance per season** (`season_hetres_sommer.tsv`). The lme4 model assumes one residual variance. r_B = σ²G / (σ²G + σ²G×S).

| Cycle | Trait | r_B, het. residual | r_B, lme4 |
|---|---|---|---|
| LC | PHM | 0.000 | 0.000 |
| SC | PHM | 0.060 | 0.053 |
| LC | SHpct | 0.074 | 0.075 |
| SC | SHpct | 0.218 | 0.218 |
| LC | DFF | 0.309 | 0.311 |
| SC | DFF | 0.584 | 0.585 |
| LC / SC | PL | 0.61 / 0.51 | 0.72 / 0.53 |
| LC / SC | SW | 0.29 / 0.24 | 0.43 / 0.25 |

The low-r_B traits do not change. Where r_B moves by more than 0.05, it falls for three of four traits under heterogeneous residuals: LC PL (0.72 to 0.61), SL (0.47 to 0.33) and SW (0.43 to 0.29). It rises for LC PW (0.60 to 0.69). So the single-residual model did not exaggerate G×S overall. Seasons differ in residual variance. For seed and pod dimensions, the S1 residual is larger than the S2 residual by 2.3–5.8× (PL, SL and SW in both cycles; PW in SC). The exception is LC PW, where S2 is larger (0.85 vs 0.46).

(b) **Model-free rank checks** (`season_rank_retention.tsv`): Spearman correlation of season-1 vs season-2 genotype means, and the share of season-1 top-20% lines that stay in the top 20% in season 2. Both come with bootstrap 95% intervals. Chance retention is 0.20.

- PHM: Spearman −0.01 (LC, −0.19 to 0.18) and 0.08 (SC, −0.06 to 0.22). Top-20% retention 0.19 (LC) and 0.21 (SC), which is chance level.
- SHpct: Spearman 0.04 (LC) and 0.19 (SC). Retention 0.33 and 0.32.
- PL: Spearman 0.40 (LC) and 0.58 (SC). Retention 0.52 and 0.58. These are the most stable traits.

**Verdict: holds.** Three approaches agree on the trait ordering: a variance model with one residual, one with heterogeneous residuals, and a model-free ranking.

### 02: subspecies gap (H1)

This uses the same paired design as the primary analysis. Folds come from the target subspecies. "Within" trains on the other target folds and "cross" trains on the other subspecies, both at a matched training size n_train. The difference d = within − cross is averaged over folds per repeat. Intervals are 2.5–97.5% quantiles over repeats. There are 7 traits × 2 targets = 14 tests per model.

| Model | Repeats × folds | d > 0 | 95% interval excludes 0 | mean d |
|---|---|---|---|---|
| BayesB (BGLR, 3,000 iter / 1,000 burn-in) | 5 × 5 | 13/14 | 12/14 | 0.205 |
| RKHS, Gaussian kernel exp(−D²/median D²) | 5 × 5 | 14/14 | 12/14 | 0.235 |
| GBLUP, non-admixed lines only (K = 3 max Q ≥ 0.7) | 20 × 5 | 14/14 | 9/14 | 0.235 |
| *Primary GBLUP (for reference, 26 tests)* | 20 × 5 | 26/26 | 17/26 | 0.20 |

Tests whose interval includes 0 are all C1 targets: PHM C1 (all three models), RS C1 (BayesB, non-admixed), ELS C1 (RKHS, non-admixed), and seed and pod weight C1 (non-admixed only; d = 0.01 and 0.06). The only negative d is BayesB PHM C1 (−0.01, −0.08 to 0.05). The C1 targets have the smallest training sets (62–77 lines). Seed weight with a C1 target is also the trait whose cross-subspecies prediction works best in Simulation 1 (implied ρ ≈ 1.2; `Aim2/simulation_20261127`), so a near-zero gap there is consistent with that result.

**Verdict: holds.** The gap does not come from GBLUP's assumption of many small effects, because BayesB, a sparse model, shows it too. It does not come from additivity, because RKHS shows it too. It does not come from how admixed lines were labelled, because the non-admixed subset shows it too. Power is lower in the non-admixed subset, where the C1 training set falls to 62 lines.

### 03: GWAS candidate loci (H3)

All tests use the EMMAX-type P3D F-test of the primary scan, with cycle as a fixed covariate and no PCs (BIC chose 0). The output is `gwas_robustness.tsv`. The columns below are: −log10 p in the primary scan; −log10 p with LOCO kinship (kinship built without the marker's own chromosome); −log10 p within SC only and within LC only (the effect has the same sign as the pooled estimate in every case); rank-based inverse-normal y_c; and raw BLUE. The last two columns use 200 subsamples of 80% of lines: the share in which the genome-wide top marker falls within ±1 Mb of the candidate, and the share in which the candidate reaches −log10 p ≥ 3.

| Locus (trait) | primary | LOCO | SC | LC | inv-normal | raw BLUE | top within ±1 Mb | cand ≥ 3 |
|---|---|---|---|---|---|---|---|---|
| A08 AX-177639781 (seed wt) | 4.68 | 4.78 | 3.84 | 0.73 | 4.41 | 3.15 | 0.51 | 0.92 |
| A08 AX-177639781 (pod wt) | 4.21 | 4.36 | 3.34 | 0.75 | 4.28 | 3.56 | 0.23 | 0.86 |
| B07 AX-176807312 (pod wt) | 4.34 | 4.48 | 0.97 | 4.08 | 3.28 | 5.42 | 0.27 | 0.79 |
| B01 AX-176812313 (ELS) | 4.44 | 5.38 | 6.30 | 1.22 | 1.95 | 4.06 | 0.45 | 0.90 |
| B08 AX-177639584 (LLS) | 5.02 | 4.87 | 2.80 | 2.45 | 4.06 | 5.28 | 0.44 | 0.86 |
| A01 AX-176819342 (rust) | 4.57 | 4.93 | 2.22 | 3.45 | 4.32 | 4.31 | 0.47 | 0.90 |
| A03 AX-147217820 (seed wt, BLINK) | 3.12 | 2.82 | 4.45 | 0.25 | 3.71 | 1.27 | 0.03 | 0.29 |

How to read this:
- **LOCO does not weaken any EMMAX candidate.** The signal is not produced by the tested chromosome being absorbed into, or left out of, the kinship.
- **The cycle-split pattern follows the allele frequencies.** The A08 allele that increases seed weight is at 0.003 in C1 and 0.281 in C2 (`gwas_locus_by_subspecies_20261127`), so A08 is detected in SC, which is mostly C2, and not in LC, which is mostly C1. The B07 allele is at 0.414 in C1 and 0.011 in C2, and B07 is detected in LC and not in SC. These are expected power patterns, not failures to replicate.
- **The effect direction agrees between cycles for all seven tests.**
- **B01 ELS depends on the phenotype scale.** It falls to 1.95 under the inverse-normal transform. Report it as scale-sensitive: a few extreme lines may drive it.
- **A03 is weak.** It drops under LOCO (2.82) and raw BLUE (1.27), is rarely the top marker (0.03), and reaches −log10 p ≥ 3 in only 29% of subsamples. It should be presented as a BLINK-only, SC-driven suggestive locus, not a candidate.
- **The genome-wide top marker is not stable.** It falls within ±1 Mb of a candidate in 23–51% of subsamples, but the candidate itself stays at −log10 p ≥ 3 in 79–92%. This is the expected behaviour for loci near the detection limit at n ≈ 280. The paper should say so plainly.

**Verdict: holds for A08 (seed and pod weight), B07, B08, A01 and B01 (with the scale caveat). Downgrade A03 to suggestive.**

> **Update (26 Nov 2026).** A03 and the B01 BLINK-only marker were dropped from the candidate list (BLINK/FarmCPU are confirmation only). The output tables in this folder still list A03; the manuscript does not. The checks here were run on the model without the subspecies term. Under Q+K (`gwas_pooled_20261126/04_qk_valid_nulls.R`) no locus is genome-wide significant.

### 04(a): disease genetic correlations

Bivariate REML GBLUP (sommer `mmer`, unstructured genetic and residual 2 × 2, VanRaden G), one trait pair at a time, on each line's y_c (SC value if phenotyped in both cycles). This is compared with the Bayesian four-trait model (`disease_rg_reml_vs_bayes.tsv`). sommer's `vpredict` failed, so no REML standard errors were produced, and r_g was computed directly from the variance components.

| Pair | r_g REML | r_g Bayes (95% CrI) |
|---|---|---|
| ELS–LLS | 0.93 | 0.93 (0.86–0.97) |
| ELS–rust | 0.40 | 0.35 (0.01–0.65) |
| LLS–rust | 0.47 | 0.36 (0.02–0.65) |
| ELS–seed wt | −0.36 | −0.23 (−0.58 to 0.20) |
| LLS–seed wt | −0.33 | −0.24 (−0.59 to 0.20) |
| rust–seed wt | −0.21 | −0.18 (−0.51 to 0.18) |

**Verdict: holds in direction and ranking.** REML gives slightly larger magnitudes, as expected without Bayesian shrinkage. The disease–seed-weight correlations stay non-significant by the Bayesian interval, and REML gives no interval. The paper should cite the Bayesian intervals and give REML as a check.

### 04(b): LD-phase consistency

Marker pairs ≤ 2 Mb apart on the 20 chromosomes, with MAF ≥ 0.10 in both C1 (n = 293) and C2 (n = 633), Precol and 12CS excluded: 1,865 markers and 6,574 pairs (`ld_phase_alt_maf010.tsv`). Phase consistency is the correlation of the signed r between the two groups across pairs in a distance bin (de Roos et al. 2008). As a reference for sampling noise, the same statistic is computed between two random halves of C1.

| Distance | pairs | C1 vs C2 | C1 half vs C1 half |
|---|---|---|---|
| 0–100 kb | 669 | 0.97 | 1.00 |
| 100–250 kb | 591 | 0.91 | 0.99 |
| 250–500 kb | 848 | 0.88 | 0.99 |
| 0.5–1 Mb | 1,541 | 0.89 | 0.99 |
| 1–2 Mb | 2,925 | 0.87 | 0.98 |

**Verdict: holds.** Using all lines and a stricter MAF gives the same picture as the primary analysis (0.98 at 0–100 kb, 0.77–0.87 beyond 250 kb). Phase agrees across subspecies only at short range. Beyond 100 kb it falls below the within-C1 sampling reference by about 0.1, so a marker–QTL association learned in one subspecies is partly reversed or diluted in the other.

## Outputs

`season_hetres_sommer.tsv`, `season_rank_retention.tsv`, `subspecies_gap_models_folds.tsv`, `subspecies_gap_models_summary.tsv`, `gwas_robustness.tsv`, `disease_rg_reml_vs_bayes.tsv`, `ld_phase_alt_maf010.tsv`, `run_0*.log`, `sessionInfo_01.txt`.

## Caveats

- 02 runs BayesB and RKHS with 5 repeats rather than 20, because of their cost. Their intervals are wider and coarser than GBLUP's.
- 02 uses default BGLR priors. The chain length (3,000 / 1,000) is short. Accuracy estimates from BGLR's posterior mean are usually stable at this length, but convergence was not formally checked.
- 03 uses one record per line (SC preferred when a line is in both cycles), as in the primary scan.
- 04(a): no REML standard errors (`vpredict` fell back). The REML values are point estimates only.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Season: separate residuals change no r_B by more than 0.04; PHM Spearman 0.01 (LC) / 0.08 (SC), top-20% retention 0.19 / 0.21; PL most stable (0.72 / 0.63).
- Gap models: BayesB 12/14 positive (mean 0.19), RKHS 13/14 (0.23), non-admixed GBLUP 14/14 (0.21).
- GWAS robustness (A08, B07): LOCO −log10 p 4.81 / 4.73; ≥ 3 in 92% / 86% of subsamples; top within 1 Mb in 44% / 41%; inverse-normal 4.40 / 3.54; raw BLUE 3.22 / 5.72.
- Disease r_g REML: ELS–LLS 0.95; rust–leaf spots −0.30, −0.36; disease–seed weight −0.17 to −0.19. Note: `disease_rg_reml_vs_bayes.tsv` has an empty `se` column (written as NA).
- `ld_phase_alt_maf010.tsv` unchanged (genotype only).

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
