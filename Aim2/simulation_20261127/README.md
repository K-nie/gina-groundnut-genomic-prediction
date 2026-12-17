# Simulations and a predictive relationship for cross-subspecies prediction (2026-11-27)

Author: Benjamin Narh-Madey

## Why

The data show that genomic prediction trained on the other subspecies is less accurate than prediction trained within the target subspecies (`Aim2/gs_structure_aware_20261126`; robustness checks in `Aim2/robustness_20261127`). These simulations ask three questions:

1. **Simulation 1 (`01_semisim_cross_subspecies.R`).** How much of that loss can genotype structure alone produce, when gene effects are identical in both subspecies?
2. **Predictive relationship (`03_predictive_relationship.R`).** Can the loss be written as a simple, testable relationship? If so, what does that relationship imply about each real trait?
3. **Simulation 2 (`02_breeding_program_sim.R`).** Over ten breeding cycles of a fastigiata programme, does genomic selection beat phenotypic selection per year? What does training on hypogaea cost? This tests the analytic break-even cycle-length ratios in `Aim2/gs_learning_curves_gain_20261127` with a forward simulation.

## Inputs

- `Aim2/analysis_inputs_20261126/geno_phenotyped_lines.rds`: real genotypes of the 283 phenotyped lines (7,681 markers), used in Simulation 1. 97 lines are C1 and 186 are C2 (`run_01.log`). The cluster label is taken from `phenotypes_long.tsv`.
- `Aim2/gs_structure_aware_20261126/structure_aware_cv_folds.tsv`: observed within and cross accuracies, used in 03.
- `Aim1/reproducibility_2026/genotfinal.rds`, `Aim2/gwas_2026/marker_map.tsv`, `Aim1/structure_2026/Q_K3.tsv`: all genotyped lines, used in Simulation 2. The founders are 633 C2 lines and 293 C1 lines, excluding Precol and 12CS.

## Commands

```bash
cd "Aim2/simulation_20261127"
Rscript 01_semisim_cross_subspecies.R > run_01.log 2>&1     # ~1 h
Rscript 03_predictive_relationship.R  > run_03.log 2>&1     # minutes; needs 01
Rscript 02_breeding_program_sim.R     > run_02.log 2>&1     # ~4 h
```

Seed 20261128 in all three. Software: R 4.4.2 (x86_64-apple-darwin20), data.table 1.18.2.1, rrBLUP 4.6.3 (`sessionInfo_01.txt`, `sessionInfo_02.txt`).

## Simulation 1: semi-simulation on real genotypes

**Design.**
- **Causal loci.** nQTL markers are drawn at random and removed from the predictor set, so prediction must work through LD, as in real data.
- **Effects.** Effects for C1 and C2 are drawn as correlated standard normals with correlation ρ. Genotypes are centred on the pooled mean, and each line takes the effects of its own subspecies.
- **Heritability.** Residual noise is set so that heritability equals h² within each subspecies.
- **Prediction.** The prediction design is identical to the real analysis. There are 5 folds of the target subspecies. "Within" trains on the remaining target folds and "cross" trains on random lines of the other subspecies, at a matched training size. Both use GBLUP (`rrBLUP::mixed.solve`) on VanRaden G built from the predictor markers.
- **Grid.** nQTL {10, 50, 200, 1000} × h² {0.3, 0.6} × ρ {1, 0.5, 0} × 2 targets, with 20 replicates each. Each replicate draws a new causal set and new effects.

**Result** (`semisim_summary.tsv`). Here are the scenarios with a C2 target:

| nQTL | h² | ρ = 1 ratio | ρ = 0.5 ratio | ρ = 0 ratio |
|---|---|---|---|---|
| 50 | 0.3 | 0.63 | 0.35 | 0.08 |
| 50 | 0.6 | 0.68 | 0.37 | 0.00 |
| 200 | 0.3 | 0.62 | 0.37 | −0.19 |
| 200 | 0.6 | 0.78 | 0.31 | 0.10 |

Ratio = mean cross accuracy / mean within accuracy. Even with identical effects (ρ = 1), cross-subspecies prediction keeps only about two-thirds of within-subspecies accuracy. That loss comes purely from which loci segregate in each subspecies and from LD phase.

## Predictive relationship (03)

**Model.** E[cross / within] = κ · ρ. Here κ is the structural transfer factor: the share of accuracy kept when ρ = 1.
- **Fit.** κ is fitted by least squares through the origin on the 48 scenario-level ratios.
- **Interval.** The 95% interval comes from a bootstrap over replicates (1,000 resamples).
- **Checks.** The fit is checked by an unconstrained linear fit (intercept and R²).

**Fit** (`kappa_fit.tsv`).
- κ = 0.688 (95% interval 0.657–0.724).
- Free fit: intercept −0.001, slope 0.689, R² = 0.89.
- κ at ρ = 1 by nQTL: 10 → 0.72, 50 → 0.64, 200 → 0.72, 1000 → 0.66.

The near-zero intercept and stable κ across 10 to 1,000 causal loci support the multiplicative form. κ does not depend on genetic architecture within this range.

> **Superseded (round-2 internal review, 26 Nov 2026).** The implied-ρ inversion and the trait classes below are withdrawn. A single dataset's ratio varies too much (per-replicate 95% range −0.05 to 1.54 at ρ = 1 and −1.02 to 1.01 at ρ = 0). They are replaced by the pooled comparison in `06` (section below). The table is kept only as a record.

**Inversion for the real traits** (`implied_rho_observed_traits.tsv`).
- **Estimate.** Implied ρ = observed ratio / κ.
- **Interval.** The 95% interval combines a bootstrap over the 20 observed CV repeats with the κ bootstrap.
- **Classes.** A trait is "largely shared" if the lower bound is > 0.6 and "largely different" if the upper bound is < 0.5. Anything else is "intermediate / uncertain".

| Trait (target) | within | cross | implied ρ (95% interval) | class |
|---|---|---|---|---|
| 100-seed wt (C1) | 0.36 | 0.31 | 1.23 (1.10–1.34) | shared |
| Pod width (C2) | 0.11 | 0.08 | 1.12 (0.93–1.33) | shared |
| Rust (C1) | 0.35 | 0.25 | 1.05 (0.91–1.19) | shared |
| Rust (C2) | 0.34 | 0.24 | 1.00 (0.94–1.07) | shared |
| LLS (C2) | 0.27 | 0.16 | 0.87 (0.80–0.96) | shared |
| 100-seed wt (C2) | 0.32 | 0.18 | 0.82 (0.76–0.89) | shared |
| Pod length (C2) | 0.33 | 0.18 | 0.80 (0.75–0.85) | shared |
| 100-pod wt (C2) | 0.45 | 0.20 | 0.65 (0.60–0.70) | shared |
| 100-pod wt (C1) | 0.31 | 0.15 | 0.70 (0.54–0.87) | intermediate |
| Plant height (C1 / C2) | 0.11 / 0.40 | 0.06 / 0.16 | 0.84 / 0.57 | intermediate |
| LLS (C1) | 0.22 | 0.04 | 0.29 (0.09–0.52) | intermediate |
| ELS (C2) | 0.27 | 0.07 | 0.39 (0.33–0.45) | different |
| ELS (C1) | 0.25 | −0.02 | −0.09 (−0.30 to 0.12) | different |
| Days to flowering (C2) | 0.21 | 0.05 | 0.32 (0.26–0.37) | different |
| Maturity (C2) | 0.21 | −0.02 | −0.12 (−0.17 to −0.08) | different |
| Seed length (C1 / C2) | 0.38 / 0.06 | 0.02 / −0.02 | 0.09 / −0.50 | different |
| Seed width (C1 / C2) | 0.37 / 0.08 | −0.17 / −0.14 | −0.69 / −2.51 | different |
| Shelling % (C1 / C2) | 0.27 / 0.15 | −0.22 / −0.16 | −1.20 / −1.55 | different |

How to read this:
- For rust, seed weight, pod weight and late leaf spot in fastigiata (C2 target), the observed loss is about what structure alone produces. Their gene effects look largely shared across subspecies.
- Seed width, shelling % and seed length (C2) give negative cross accuracies. The simulation does not reach these ratios even at ρ = 0, where it gives −0.19 to 0.10. Models trained in the other subspecies rank lines in the wrong order. For these traits the genetic control, or the trait's meaning in each subspecies, differs. Market-type differences in seed shape, and shelling % being partly a pod-shell trait, are plausible reasons, but these are hypotheses.
- Implied ρ > 1 (seed weight C1, pod width C2) is not a real correlation above 1. It means cross accuracy was a little higher than structure alone predicts. Treat it as "consistent with ρ = 1".

## Pooled ratio against κ (`06_pooled_ratio_vs_kappa.R`, 26 Nov 2026)

**Question.** Does genotype structure alone explain the observed cross-subspecies loss, pooled over traits?

**Method.** Observed pooled ratio = mean(cross)/mean(within) over the 26 paired-design tests (`gs_structure_aware_20261126/structure_aware_cv_summary.tsv`), and over the 4 seed/pod-weight tests. Reference: draw one replicate from `semisim_replicates.tsv` per observed test (same target, all architectures) at ρ = 1 and ρ = 0; 10,000 draws; seed 20261130.

**Command.** `Rscript 06_pooled_ratio_vs_kappa.R` (log `run_06.log`, output `pooled_ratio_vs_kappa.tsv`, `sessionInfo_06.txt`).

| Set | Tests | Observed | ρ = 1 mean (95%) | ρ = 0 mean (95%) |
|---|---|---|---|---|
| All traits | 26 | 0.247 | 0.689 (0.566, 0.809) | 0.004 (−0.164, 0.171) |
| Seed + pod weight | 4 | 0.581 | 0.693 (0.365, 1.015) | 0.002 (−0.443, 0.447) |

**Reading.** Across traits the loss exceeds what structure alone produces. Seed and pod weight are consistent with structure alone.

**Caveat.** The observed tests share lines; the simulated draws are independent. The reference intervals are therefore too narrow, and the comparison is descriptive.

## Pooled ratio with dependent draws (`07_pooled_ratio_dependent.R`, 26 Nov 2026) — supersedes `06`

**Why.** Round-3 review: `06` drew each test independently, so its reference bands were too narrow. Dependencies now respected:
- **Paired targets.** A trait's C1 and C2 targets are taken from the same simulated replicate.
- **Correlated traits.** Each draw pools n_eff independent paired replicates, with n_eff = 8 or 11. I verified this range within each subspecies: Li–Ji 8–9, Nyholt 10.8–11.3 before cleaning; 9–10 and 11.6–11.8 after (`08_effective_traits.R`), from `analysis_inputs_20261126/phenotypes_long.tsv`.
- **Seed and pod weight** are treated as one effective trait (within-subspecies r 0.73–0.83).

It also adds a ρ = 0.5 reference and an h² = 0.3-only sensitivity. Seed 20261201, 10,000 draws.

**Command.** `Rscript 07_pooled_ratio_dependent.R` (log `run_07.log`, output `pooled_ratio_dependent.tsv`, `sessionInfo_07.txt`).

**Result.**

| Set | ρ = 1 band, across settings | Where the observed value falls |
|---|---|---|
| All 26 tests (observed 0.247) | 0.42–0.91 | Below the band in every setting; inside the ρ = 0.5 band; at the 95–98th percentile of ρ = 0 |
| Seed + pod (observed 0.581) | 0.07–1.52 | Uninformative: inside all three bands |

**Limits (disclosed in §2.9).**
- There is no genotype × trial term.
- Causal loci are drawn from markers with pooled MAF ≥ 0.05.
- Each simulated replicate uses one CV split, while the observed values average 20.
- The first two make ρ = 1 an upper bound (manuscript now: probably overstates what structure alone leaves) for the observed cross arm.

## Simulation 2: forward breeding-programme simulation (calibrated; `04`, `05`)

> **Demoted to Supplementary Note 3 (renumbered Supplementary Note 1 on 27 Nov) (Benjamin's decision, 26 Nov 2026).** Round-2 review found four structural limits:
> - the calibration cannot match both PA (0.32) and REML h² (0.46);
> - the k grid is capped at 2 by the 10-cycle horizon;
> - GS633_upd retrains on the cycle it selects from;
> - the untagged variance does not shrink with inbreeding.
>
> Only one result is used in the paper: static GBLUP decays (GS633 accuracy 0.24–0.31 at cycle 1 → 0.01–0.06 at cycle 5). Also note that GS633_upd accuracy at cycle 5 is missing (NA) in the non-transmissible scenario of `breeding_sim_calibrated_by_cycle.tsv`; this was not investigated, because the scheme is not used.

**History.**
- `02_breeding_program_sim.R` was stopped after polygenic replicate 5. It put all genetic variance on panel markers at entry-mean H² 0.96, so simulated GS accuracy was far above the observed value (round-1 review). Its partial log is kept, and it produced no outputs.
- The first run of `04` used marker-captured h² 0.46, the REML genomic h² within C2. Its founder accuracy at N_train = 143 was 0.49–0.50 against the observed 0.32, so it still favoured GS. Those outputs are kept as `*_h2m046.tsv` and `run_04_h2m046.log`.
- `05_calibration_sweep.R` then showed two things. The number of causal loci does not move accuracy (`calibration_sweep_nQTL.tsv`: 0.48–0.52 for 50 to 3,000 QTL). Marker-captured h² does (`calibration_sweep_h2.tsv`): 0.20 gives 0.30, 0.25 gives 0.31, and 0.30 gives 0.38. `04` was re-run at **h² = 0.25**, which is close to the pooled-panel SNP h² of 0.29 for seed weight.

**Design (`04`).**
- **Founders.** The 633 C2 lines, plus 293 C1 lines used only as a training set. There are 7,358 markers in the calibrated run (7,356 in the stopped `02`; the count depends on the random resolution of heterozygous calls). Recombination is 1 cM/Mb with Poisson crossovers and no interference. RILs come after five selfing generations.
- **Trait (per single-season phenotype, founder scale).** It has three components:
  - Tagged additive variance of 1, from 50 causal panel markers removed from the SNP set.
  - Other genetic variance Vo, set so that entry-mean H² = 0.98 and tagged h² = 0.25: Vo = 2.92, Ve = 0.08.
  - Error variance Ve.
- **Two scenarios for Vo.**
  - **A, untagged heritable:** infinitesimal transmission, RIL = parent mean + N(0, Vo/2).
  - **B, non-transmissible:** Vo redrawn at every phenotyping, like G×S.
- **Cycle.** 20 parents → 40 random crosses × 10 RILs.
- **Schemes.**
  - **PS:** phenotype all 400 candidates.
  - **GS143:** GS trained once on 143 founders.
  - **GS633:** GS trained once on all 633 founders.
  - **GS633_upd:** as GS633, plus 100 phenotyped candidates added each cycle.
  - **GS_C1:** GS trained once on the 293 C1 lines, with identical effects.
- **Runs.** 10 cycles × 10 replicates per scenario, on 8 cores, seed 20261129.
- **Response.** The mean transmissible genetic value, in founder SD units.
- **Break-even.** The smallest k on a 0.5–2 grid at which GS after 5k cycles reaches PS after 5 cycles (`breeding_sim_calibrated_breakeven.tsv`).

**Calibration check (`breeding_sim_calibration_check.tsv`).** Founder 5-fold predictive ability at N_train = 143 was 0.32 (range 0.25–0.42) in scenario B and 0.32 (0.20–0.38) in scenario A. The observed value is 0.32.

**Results** (`breeding_sim_calibrated_by_cycle.tsv`; mean gain, with the 2.5–97.5% range over replicates).

| Scenario | Scheme | Gain after 1 cycle | after 5 | after 10 | Accuracy, cycle 1 | Break-even cycle ratio |
|---|---|---|---|---|---|---|
| B non-transmissible | PS | 1.11 | 3.96 (3.10–5.09) | 5.14 | — | — |
| | GS143 | 1.43 | 1.93 | 1.97 | 0.19 | not reached by 2× |
| | GS633 | 1.74 | 2.83 | 2.97 | 0.31 | not reached by 2× |
| | GS633_upd | 1.68 | 4.05 (2.52–5.93) | 4.65 | 0.47 | 0.95 |
| | GS_C1 | 0.81 | 1.43 | 1.89 | 0.13 | not reached by 2× |
| A untagged heritable | PS | 2.16 | 8.08 (7.53–8.77) | 14.84 | — | — |
| | GS143 | 1.01 | 1.74 | 2.01 | 0.10 | not reached by 2× |
| | GS633 | 1.31 | 2.37 | 2.67 | 0.24 | not reached by 2× |
| | GS633_upd | 1.35 | 4.78 (4.37–5.27) | 7.69 | 0.49 | not reached by 2× (10 GS cycles 7.69 < 8.08) |
| | GS_C1 | 0.52 | 0.84 | 1.27 | 0.08 | not reached by 2× |

**Reading.**
- **One-off training stalls.** Without retraining, GS accuracy collapses within a few cycles (GS633: 0.31 → 0.06 by cycle 5), and gain stalls. No one-off training set matches PS, even with a cycle twice as short.
- **Retraining is what makes GS competitive.** With 100 newly phenotyped lines each cycle, GS matches PS per cycle when the extra genetic variance is not transmitted (break-even 0.95). It still trails PS at a 2× shorter cycle when that variance is heritable and visible only to PS.
- **Training on hypogaea is the weakest scheme.** It is weakest in both scenarios, even with identical gene effects.
- **Short-term advantage.** In scenario B, GS beats PS in cycle 1. Phenotypic selection there is diluted by the non-transmissible component, which genomic prediction ignores.

## Caveats

- **Uncertainty.** The κ and implied-ρ intervals are bootstrap intervals over replicates and CV repeats. They do not include uncertainty from the choice of fold, the line sample or the bridge. Treat them as lower bounds on uncertainty.
- **Equal heritability.** The relationship assumes similar heritability in the two subspecies, as Simulation 1 does by construction. This does not hold for every trait. For seed width the within accuracy is 0.37 in C1 but 0.08 in C2.
- **Small within accuracy.** When within accuracy is small (< ~0.15: pod width C2, seed length C2, seed width C2, plant height C1, maturity C1), the ratio is unstable and implied ρ should not be read quantitatively.
- **Simulation 1 limits.** Simulation 1 uses additive effects only and the real 283-line sample. It does not model G×S.
- **Simulation 2 limits.** It uses one fixed recombination rate, random mating among selected parents, and ρ = 1 for the C1-trained model, which is the best case. The infinitesimal untagged component ignores loss of variance under selection (no Bulmer effect). Calibration matches a single accuracy (N_train = 143), not the whole learning curve. Cycle lengths in years are not modelled; the break-even is a ratio of cycle lengths.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- `03_predictive_relationship.R` re-run by hand (it reads the observed folds; `run_rerun_03_predictive_relationship.log`). The implied-ρ table is not used in the manuscript.
- 06/07 re-run: observed pooled ratio, all 26 tests, 0.36 (was 0.25); seed and pod weight 0.56 (was 0.58). Simulated reference distributions are unchanged (they depend only on genotypes): ρ = 1 mean 0.66–0.69, 95% range 0.42–0.91 across settings, so the observed ratio is still excluded at ρ = 1; it now lies inside ρ = 0.5 and just above ρ = 0 (upper limit 0.24–0.29).
- Seed–pod phenotypic correlation within subspecies on cleaned data: 0.73 (C2), 0.82 (C1) (was quoted as 0.73–0.83).
- Semi-simulation (01), κ fit, forward simulation (02, 04, 05): unchanged byte for byte; the calibration target (observed C2 seed-weight PA at 143 lines) is 0.32 before and after cleaning.
- **Round 5 (27 Nov):** `08_effective_traits.R` computes the effective number of traits among the 13 used in the pooled ratio, on cleaned data: Li–Ji 9 (C1) / 10 (C2), Nyholt 11.6 / 11.8 (`effective_traits.tsv`). The 07 references use 8 and 11 effective traits, the conservative end.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
