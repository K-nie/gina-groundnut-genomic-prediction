# Shared inputs for the November 2026 re-analyses

Author: Benjamin Narh-Madey · Run: 26 Nov 2026

Builds the phenotype table and genotype matrix used by `gwas_pooled_20261126`, `gs_structure_aware_20261126` and (for line identities) `core_validation_20261126`.

## Inputs
| Source | Use |
|---|---|
| `Aim2/phenotype_twostage_20261126/genotype_blues_per_cycle.tsv` | agronomic genotype BLUEs (two-season BLUE for DFF, DM, PHM_cm, PL_mm, PW_mm, SL_mm, SW_mm, SHpct; single-trial BLUE for season-specific traits) |
| `Aim2/disease_gwas_2026/disease_blues.tsv` | disease AUDPC BLUEs per trial (ELS, LLS, rust × severity, incidence), averaged over S1 and S2 within cycle |
| `Aim2/accession_bridge_corrected_20261126/accession_bridge_corrected.tsv` | trial entry → genotype |
| `Aim1/reproducibility_2026/genotfinal.rds` | 1,049 × 8,429 GINA call set |
| `Aim1/structure_2026/Q_K3.tsv` | K = 3 cluster (argmax Q) |
| `Aim2/gwas_2026/marker_map.tsv` | marker positions (Aradu/Araip) |

## Processing
- Genotype matrix restricted to the 283 phenotyped lines and to the 7,696 markers anchored on chromosomes (733 scaffold markers dropped). MAF ≥ 0.05 is recomputed on the 283 lines, leaving 7,681 markers.
- Missing calls are mean-imputed. G = WW′/(2Σp(1−p)) with W = M − 2p (VanRaden 2008, method 1).
- y_c = (y − mean)/sd within cycle × trait. This puts SC and LC on one scale and stops the cycle mean difference, which is confounded with subspecies, from acting as signal.

## Outputs
- `phenotypes_long.tsv` (geno, cycle, trait, y, SE, source, cluster, y_c)
- `geno_phenotyped_lines.rds` (M, map, G, lines)

## Counts
- 283 lines: LC 81 C1 + 20 C2; SC 17 C1 + 166 C2.
- Hundred-seed and hundred-pod weight: 96 LC + 179 SC.
- Disease and the 8 shared traits: 101 LC + 183 SC.

## Reproduce
```sh
Rscript Aim2/analysis_inputs_20261126/01_build_inputs.R
```


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Rebuilt from the cleaned two-season BLUEs and cleaned disease AUDPC BLUEs (`disease_gwas_2026/disease_blues.tsv`, regenerated in stage 1). Still 283 lines (97 C1, 186 C2); pod/seed dimensions and shelling now n = 280, seed/pod weight 274.

## T12 and season-adjusted disease means (2 Dec 2026)
- **LC T12 added** through the corrected bridge (see `accession_bridge_corrected_20261126/README.md`): 284 lines (98 C1, 186 C2; LC 82 C1 + 20 C2, SC 17 C1 + 166 C2). Disease traits LC 102 + SC 183; agronomic traits unchanged (T12 has no agronomic scores; seed and pod weight still 96 LC + 179 SC). MAF filter still leaves 7,681 markers.
- **Season-adjusted disease mean.** The first T12 run showed T12 as the most ELS-resistant line of 284 (y_c = −4.22). Its severity came from S1 only, and S1 had much lighter leaf-spot pressure than S2 (LC ELS severity 3.79 vs 6.51; LLS 2.97 vs 6.46; rust 2.88 vs 2.13, the other way). Ten genotyped lines have severity from S1 only: LC T12, T20, T25, T38, T92, T96 and SC T21, T107, T152, T184. Nine of them were in the data before T12, so earlier disease results also carried this bias. Fix in `01_build_inputs.R`: each disease BLUE is centred on its trial (season × cycle) mean, the deviations are averaged, and the cycle mean of the trial means is added back. For lines scored in both seasons this equals the old plain mean exactly; only the ten one-season lines change (30 values; checked against the archived file). T12's ELS y_c moved from −4.22 to −2.41.
- Archives: `Aim2/_preT12_archive_20261202/` (before T12) and `Aim2/_T12plainmean_archive_20261202/` (T12 with the plain mean). Drivers: `_rerun_stage3_T12.sh` (logs `run_t12_*.log`) then `_rerun_stage3_seasonadj.sh` (logs `run_sadj_*.log`).
- The exploratory disease sweep (`disease_gwas_2026_fixed_20261126/02_disease_gwas_sweep.R`, Supplementary Note 2) builds its own two-season mean with the same plain-mean bias; the same season adjustment is applied there (see that folder's README).

## Ten one-season disease lines dropped (14 Dec 2026, review round 8)
- **Change.** `01_build_inputs.R` now keeps disease records only for entries scored in both seasons (`dz <- dz[n_seasons == 2]`), replacing the season-adjusted mean as the disease phenotype. Ten entries were dropped (log: `run_drop10_01_build_inputs.log`).
- **Why.** The ten lines were scored in S1 only. S2 carried almost no genetic variance for rust (both cycles) or LC ELS (`disease_heritability` S2 var_g: LC rust 4.2e-4, LC ELS 3.8e-10, SC rust 0), so a one-season value is not on the scale of a two-season mean. The sensitivity run is in `Aim2/disease_oneseason_sensitivity_20261214/`.
- **Result.** 284 genotyped lines, 7,681 markers; ELS, LLS, rust and seed weight n = 274 (91 C1, 183 C2), the same line set for disease and seed weight; DFF n = 283.
- The pre-change outputs of every affected folder are archived in `Aim2/_seasonadj_archive_20261214/`. The full downstream re-run used `Aim2/_rerun_stage3_drop10.sh` (29 steps, all rc = 0, finished 15 Dec 2026 00:43).
