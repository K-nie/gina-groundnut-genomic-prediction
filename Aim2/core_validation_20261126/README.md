# Out-of-season validation of the trait-aware core

Author: Benjamin Narh-Madey · Run: 26 Nov 2026

## Question
Does a core chosen jointly on marker diversity and agronomic traits capture more agronomic spread than the GINA core (Condé et al. 2023) when it is judged on data it was not built on?

## Why
`Aim2/trait_aware_core_2026` selected on S1+S2 mean BLUEs of 8 traits and scored the cores on the same 8 traits. Its "+31% trait variance at K = 200" is therefore partly guaranteed by construction. Its comparator was also called a "marker-only core built here". In fact it is the GINA core from `Coresets.xlsx`: Corehunter3 diversity sampling around the breeder-nominated lines (Condé et al. 2023).

## Design
- **Selection data:** season-1 single-trial BLUEs (`Aim2/phenotype_twostage_20261126/single_trial_blues.tsv`) of DFF, DM, PHM_cm, PL_mm, PW_mm, SL_mm, SW_mm, SHpct, z-scored within trial. Trial entries are joined to genotypes through the corrected bridge.
- **Validation data:**
  - (a) Season-2 BLUEs of the same 8 traits: independent plots in another season.
  - (b) Season-2-only traits never used in selection: hundred-seed weight, hundred-pod weight, plot pod and seed weight, days to 50% flowering.
- **Objective (as in the original script):** 0.5 × pairwise IBS distance + 0.5 × pairwise trait Euclidean distance; unphenotyped pairs score 0 on the trait part. Greedy forward selection from the 116 breeder-nominated lines to K = 300, then backward elimination to 250 and 200. The 114 Precol lines are excluded.
- **Control:** the same greedy algorithm with trait weight 0 (marker-only).
- **Comparators:**
  - GINA set300/250/200.
  - 1,000 random cores per K that keep the 116 breeder lines and exclude Precol (seed 20261126).
- **Metric:** sum over validation traits of the variance of the z-scores among a core's phenotyped members, with the number of phenotyped members and the percentile within the random-core null.

## Results (`core_validation_summary.tsv`)
| K | Validation | GINA | Trait-aware (S1) | Marker-only greedy | Trait-aware vs GINA |
|---|---|---|---|---|---|
| 200 | S1 traits (in-sample) | 8.04 | 10.36 | 7.63 | +28.8% |
| 200 | S2, same traits | 7.67 | 8.02 | 8.16 | +4.5% |
| 200 | S2, new traits | 4.81 | 5.09 | 4.41 | +6.0% |
| 250 | S2, same traits | 8.05 | 8.18 | 8.24 | +1.6% |
| 250 | S2, new traits | 4.87 | 5.06 | 4.50 | +3.9% |
| 300 | S2, same traits | 7.92 | 7.86 | 8.10 | −0.7% |
| 300 | S2, new traits | 4.85 | 4.87 | 4.41 | +0.5% |

- **The in-sample advantage is mostly not real.** At K = 200 it is +28.8%, which reproduces the earlier ~31%. Out of season it shrinks to +4.5% on the same traits and +6.0% on new traits.
- **A pure marker-diversity greedy does as well on the same traits.** At K = 200 it reaches 8.16, against 8.02 for the trait-aware core, but it is worse on new traits.
- **All three designs beat random cores on the S2 traits** (≥ 96th percentile), except the marker-only greedy on new traits (28th–61st percentile).
- **Overlap with the GINA core is high:** Jaccard 0.89 (K = 300), 0.72 (250), 0.61 (200).
- **Interpretation:** at K = 200 a trait-aware selection adds a modest 4–6% of agronomic spread out of season over the GINA core. The advantage disappears by K = 300.

## Caveats
- Only 283 of 1,049 accessions have phenotypes, so the metric is computed on 128–194 phenotyped members per core. The trait-aware design includes more phenotyped lines by construction.
- Spread (variance) is a proxy for the range a breeder can screen. It is not a selection gain.

## Reproduce
```sh
Rscript Aim2/core_validation_20261126/01_core_out_of_season_validation.R
```
Runtime ≈ 47 s.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- K = 200 trait-aware core vs published GINA core: +22.8% (S1 selection traits), +6.8% (S2 same traits), +8.2% (S2 new traits); K = 300: −0.8% to +0.5%.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
