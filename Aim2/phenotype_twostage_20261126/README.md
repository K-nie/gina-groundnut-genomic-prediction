# Two-season mixed models, exact Cullis heritability, and genotype BLUEs

Author: Benjamin Narh-Madey · Run: 26 Nov 2026 · Replaces the BLUE/H² step of `Aim2/phenotype_met_2026/` for all downstream work.

## Question
Does season-to-season variation swamp genotype for the agronomic traits of the GINA panel trialled in Ghana (hypothesis H2)? And what are correct per-trial heritabilities and genotype means to feed GWAS and genomic prediction?

## Why this re-run
The earlier pipeline (`phenotype_met_2026/02_design_audit_and_blues.R`) computed Cullis H² as 1 − mean(PEV)/(2σ²G). It used the PEV of single BLUPs where Cullis et al. (2006) use the mean variance of a *difference* between two BLUPs (≈ 2·PEV). That inflates every H² (old median 0.94 SC, 0.86 LC). The manuscript also described a sommer AR1⊗AR1 model and two replicates. The code fitted `lme4` with no spatial term, and the design has three replicates. No row/column coordinates exist in the field files, so spatial models cannot be fitted.

## Inputs
- `Aim2/phenotype_met_2026/long_agronomic.tsv`: plot-level values for 4 trials (S1_SC, S1_LC, S2_SC, S2_LC), 18 agronomic traits.
- Design (from the same file): alpha-lattice, 3 replicates per trial, 48 incomplete blocks (SC, 192 entries) / 36 (LC, 108 entries).

## Data rules
- Values coerced to numeric; non-numeric dropped.
- Plots whose every scored trait equals 0 are treated as unscored (same rule as the earlier pipeline). The unscored plots per trial are about 2 (S1_SC), 7–8 (S1_LC), 30 (S2_SC) and 37 (S2_LC). 22,287 plot × trait records are kept.
- Treatment code = genotype within a cycle; codes match accessions across seasons except LC T39, which has two different accession labels ("3DAYS13300" in S1, "7333V" in S2). T39 is excluded from the two-season fits.

## Models (R 4.4.2, lme4 1.1.35.1, emmeans 1.10.0, REML)
| Model | Formula | Output |
|---|---|---|
| (a) single trial, genotype random | `y ~ 1 + (1|G) + (1|rep) + (1|rep:block)` | σ²G, Cullis H² |
| (b) single trial, genotype fixed | `y ~ G + (1|rep) + (1|rep:block)` | genotype BLUE ± SE |
| (c) two seasons, genotype random | `y ~ season + (1|G) + (1|G:season) + (1|season:rep) + (1|season:rep:block)` | σ²G, σ²G×S, σ²e, across-season H², r_B |
| (d) two seasons, genotype fixed | `y ~ season + G + (1|G:season) + …` | across-season genotype BLUE ± SE |

- **Cullis H²** = 1 − v̄Δ/(2σ²G). v̄Δ is the mean pairwise variance of BLUP differences, computed from the full inverse of the mixed-model coefficient matrix (built from `getME()` design matrices and the REML variance components): v̄Δ = [n·tr(PEV) − 1′PEV1] / [n(n−1)/2].
- **r_B** (type-B genetic correlation between seasons) = σ²G/(σ²G + σ²G×S).
- **Test of σ²G×S = 0:** REML likelihood-ratio test against the model without (1|G:season), with p halved for the boundary.
- Models are fitted within cycle, because SC and LC share one genotype.
- One model fit gave an lme4 convergence warning (run.log) (max|grad| = 0.004, tol 0.002); its estimates were kept.

## Outputs
| File | Content |
|---|---|
| `single_trial_variance_H2.tsv` | per trial × trait: n, σ²G, σ²block, σ²rep, σ²e, Cullis H², v̄Δ |
| `single_trial_blues.tsv` | per trial × trait × treatment: BLUE, SE |
| `two_season_variance_components.tsv` | per cycle × trait (8 traits scored in both seasons): σ²G, σ²G×S, σ²e, r_B, σ²G×S/σ²G, across-season H², LRT, p |
| `two_season_blues.tsv` | across-season genotype BLUE, SE |
| `genotype_blues_per_cycle.tsv` | **the phenotype used downstream:** two-season BLUE for the 8 shared traits, single-trial BLUE for season-specific traits (source column) |

## Key results
- **Single-trial Cullis H² (exact), median by trial:** S1_SC 0.89, S1_LC 0.70, S2_SC 0.80, S2_LC 0.79 (range 0.26–0.98).
  - Hundred-seed weight: 0.98 (S2_SC), 0.95 (S2_LC).
  - Hundred-pod weight: 0.98, 0.95.
  - Plant height: 0.56–0.82.
  - Shelling %: 0.29 (S2_SC) to 0.83.
- **Eight traits scored in both seasons.** σ²G×S is significant for every trait in both cycles (p from 0.03 to 10⁻¹⁵⁶). σ²G×S exceeds σ²G for most traits.

  | Trait | r_B (LC) | r_B (SC) |
  |---|---|---|
  | Plant height | 0.00 | 0.05 |
  | Shelling % | 0.07 | 0.22 |
  | Days to maturity | 0.45 | 0.37 |
  | Days to first flower | 0.31 | 0.58 |
  | Pod length | 0.72 | 0.53 |
  | Pod width | 0.60 | 0.25 |
  | Seed length | 0.47 | 0.34 |
  | Seed width | 0.43 | 0.25 |

  Across-season H² ranges 0.08 (SC plant height) to 0.68 (SC days to first flower).
- **Seed and pod weight** were scored in S2 only, so their G×S cannot be estimated.

## Caveats a reviewer will ask about
- **Season and measurement protocol are confounded for the pod and seed dimension traits.** S1 sampled single plants and S2 averaged three. For PL, PW, SL, SW and SHpct, σ²G×S therefore includes protocol-by-genotype variance. Days to flower, days to maturity and plant height are not affected by that protocol change, and they still show r_B of 0.00–0.58.
- Residual variance is assumed common to both seasons (lme4 cannot fit heterogeneous residuals per season). This tends to load season-specific error onto σ²G×S when one season is noisier.
- Two environments are the minimum for estimating σ²G×S. The estimates carry wide sampling error and say nothing about which environments drive the interaction.

## Reproduce
```sh
Rscript Aim2/phenotype_twostage_20261126/01_two_season_mixed_models.R
```
Runtime ≈ 35 s. `sessionInfo.txt` records package versions.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Entry-mean H² medians: S1 SC 0.83, S1 LC 0.82, S2 SC 0.80, S2 LC 0.90 (were 0.89 / 0.70 / 0.80 / 0.79). Hundred-seed and hundred-pod weight H² 0.98 in both S2 trials.
- r_B (LC, SC): PHM 0.00, 0.05; SHpct 0.00, 0.54; DFF 0.31, 0.58; DM 0.45, 0.37; SW 0.49, 0.44; SL 0.72, 0.62; PW 0.74, 0.66; PL 0.83, 0.75. Pod and seed dimensions rose most (e.g. SC PW 0.25 → 0.66; LC PW H² across seasons rose after the A3 swap).
- G×S significant in all 16 tests (largest p 0.0033; all Holm < 0.05).
- Caveat: LC T39 and LC T12 remain excluded (corrupted names; see manuscript §2.4).

## Addendum, 2026-12-15: bootstrap intervals for r_B (`02_rB_bootstrap.R`)

### Why

`01_two_season_mixed_models.R` reports the type-B genetic correlation
r_B = σ²_G / (σ²_G + σ²_GxS) as a point estimate per trait × cycle. Manuscript
Figure 5a drew these as bars, which gave no sense of their precision and made the
two traits with r_B = 0 invisible. Reviewers reading "plant height does not rank
consistently between seasons" need to see how tightly that zero is bounded. This
step attaches an interval to every estimate.

### Method

Parametric bootstrap with `lme4::bootMer`, on exactly the model `01_` fits:

    lmer(value ~ season + (1|G) + (1|GS) + (1|srep) + (1|sblk), REML = TRUE)

- `type = "parametric"`, `use.u = FALSE` — responses are simulated from the fitted
  model, so both random-effect levels and residuals are redrawn.
- `nsim = 500`, `set.seed(20261215)`.
- The statistic recomputed on each simulated dataset is r_B itself, returning 0 when
  σ²_G + σ²_GxS collapses to zero.
- Interval = the 2.5% and 97.5% quantiles of the 500 replicate statistics (percentile
  interval). No bias correction, because r_B is bounded in [0, 1] and several
  estimates sit on that boundary, where BCa is unreliable.
- `lmerControl(check.conv.singular = "ignore")` matches `01_`, so singular fits
  (expected when σ²_G → 0) contribute rather than erroring out.
- T39 is dropped from the long-cycle trial, as in `01_`.

### Reproduce

```
cd Aim2/phenotype_twostage_20261126
Rscript 02_rB_bootstrap.R
```

Runtime about 9 minutes for all 16 trait × cycle combinations.

### Output

`rB_bootstrap_ci.tsv`, 16 rows: `cycle, trait, r_B, r_B_file, lo, hi, n_ok`.

`r_B_file` is the value carried in `two_season_variance_components.tsv`. It is
included as a regression check — a refit that disagreed with the stored estimate
would mean the model specification had drifted. All 16 agree to full printed
precision, and `n_ok` is 500 everywhere, so no replicate failed to converge.

### Caveat on the boundary estimates

Long-cycle shelling percentage returns r_B ≈ 9×10⁻⁹ with interval
[4×10⁻¹¹, 4×10⁻⁸], and long-cycle plant height r_B = 0.003 with interval [0, 0.25].
A parametric bootstrap simulating from a model whose genotype variance is already at
zero cannot produce replicates far above zero, so these intervals are narrower than
the true uncertainty about r_B. They should be read as "indistinguishable from zero
under this model", not as a precise estimate. The manuscript backs these two traits
with model-free statistics (Spearman correlation and top-20% retention) for exactly
this reason.

### Software

R 4.4.2 (2024-10-31), lme4 1.1-35.1, Matrix 1.7-1, data.table 1.18.2.1.
Full output in `sessionInfo_02.txt`.
