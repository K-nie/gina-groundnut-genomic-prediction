# Why prediction fails across subspecies: between-subspecies r_g and LD-phase consistency

Author: Benjamin Narh-Madey · Run: 27 Nov 2026

## Question (mechanism behind H1)
Do the same marker effects act in hypogaea (C1) and fastigiata (C2)? And do markers tag genes with the same linkage phase in both?

## Inputs
- `Aim2/analysis_inputs_20261126`: y_c, VanRaden G on the 283 phenotyped lines.
- All 1,049 genotypes (`Aim1/reproducibility_2026/genotfinal.rds`) and the K = 3 clusters for LD.

## Methods (R 4.4.2, BGLR 1.1.4; seed 20261127)
**(a) Between-subspecies genetic correlation.**
- Each trait is split into a C1 column and a C2 column; each line has a record in only one.
- Bivariate GBLUP: `BGLR::Multitrait`, RKHS kernel G, unstructured genetic covariance, diagonal residual, cycle fixed; 12,000 iterations, 2,000 burn-in, thin 10.
- r_g is computed per posterior sample from the genetic covariance (BGLR `Omega` file, `vech` order).
- Positive control: the same model on two random halves of C2, where the true r_g is 1. Run for seed weight, pod weight, plant height and rust.

**(b) LD-phase consistency (de Roos et al. 2008).**
- Signed r for every marker pair on the same chromosome within 2 Mb, computed separately in C1 (293 lines) and in two disjoint random C2 subsets of the same size (C2a, C2b). Precol and 12CS lines are excluded.
- Markers have MAF ≥ 0.05 in both C1 and C2 (3,977 markers, 23,640 pairs).
- Consistency = correlation of r across pairs, by distance bin. C1 vs C2 is the test; C2a vs C2b is the within-subspecies reference.

## Results
**(a) `rg_between_subspecies.tsv`**

| Trait | r_g C1 vs C2 (95% CrI) | Control r_g C2 vs C2 |
|---|---|---|
| Seed weight | 0.44 (−0.15, 0.84) | 0.49 (−0.07, 0.83) |
| Pod weight | 0.18 (−0.48, 0.72) | 0.58 (0.09, 0.87) |
| Plant height | 0.07 (−0.62, 0.68) | 0.51 (0.02, 0.83) |
| Rust | 0.34 (−0.39, 0.80) | 0.51 (−0.03, 0.83) |
| ELS / LLS | 0.40 / 0.39 | — |
| DFF, DM, PL, PW, SL, SW, SHpct | −0.25 to 0.12 | — |

- **The method can't resolve r_g here.** The control, whose true value is 1, returns 0.49–0.58. With no shared lines and modest n, kinship between the two groups gives little information, and the inverse-Wishart prior pulls r_g toward 0.
- **The between-subspecies estimates are not evidence either way.** Every interval overlaps the control's.
- **The ordering is consistent with the prediction results, without confirming them.** Traits that transfer (seed weight, the leaf diseases, rust) sit nearest the control. Traits that do not transfer sit near zero.

**(b) `ld_phase_consistency.tsv`**

| Distance | Pairs | Phase consistency C1 vs C2 | C2a vs C2b | mean r² C1 / C2 |
|---|---|---|---|---|
| 0–100 kb | 3,316 | 0.980 | 0.999 | 0.78 / 0.75 |
| 100–250 kb | 1,788 | 0.897 | 0.993 | 0.41 / 0.37 |
| 250–500 kb | 3,322 | 0.769 | 0.989 | 0.44 / 0.27 |
| 0.5–1 Mb | 5,458 | 0.872 | 0.989 | 0.33 / 0.29 |
| 1–2 Mb | 9,756 | 0.861 | 0.989 | 0.32 / 0.28 |

- **Phase is shared at short range, not at this array's marker spacing.** Within 100 kb, LD phase is almost the same in the two subspecies (0.98). Beyond 250 kb, the distances typical of this array (~300 kb average spacing), it falls to 0.77–0.87, while two random fastigiata halves stay at ≥ 0.99.
- **Consequence for prediction.** A marker–gene association learnt in one subspecies is often reversed or weakened in the other. This is a standard explanation for poor across-population genomic prediction, and is consistent with the locus-level frequency differences in `Aim2/gwas_locus_by_subspecies_20261127`.

## Caveats
- LD is computed on dosages in inbred lines, so r reflects haplotype association directly.
- Distance bins are physical (diploid-reference bp), not genetic.

## Reproduce
```sh
Rscript Aim2/gs_mechanism_20261127/01_rg_subspecies_ldphase.R    # ~20 min
```


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Between-subspecies r_g remains unidentifiable; positive controls 0.42–0.58.
- `ld_phase_consistency.tsv` changed slightly although it depends only on genotypes, because its random C2 subsets draw from the RNG after the BGLR runs: C1 vs C2 0.98 (0–100 kb), 0.80–0.90 beyond; C2 halves ≥ 0.98.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
