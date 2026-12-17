# Candidate-locus frequency and effect by subspecies

Author: Benjamin Narh-Madey · Run: 27 Nov 2026

## Question (links H1 and H3)
For each candidate locus from the pooled GWAS, how common is the allele, and how large is its effect, in hypogaea (C1) and fastigiata (C2)? If a locus segregates in only one subspecies, a prediction model trained on the other cannot learn it.

## Inputs
- Loci: from `Aim2/gwas_pooled_20261126` (EMMAX permutation-passing markers and BLINK/FarmCPU-confirmed markers), plus the original A03 seed-weight marker.
- Phenotypes and G: `Aim2/analysis_inputs_20261126` (y_c, 283 lines).
- Allele frequencies: all 1,049 genotyped lines (`Aim1/reproducibility_2026/genotfinal.rds`), K = 3 sNMF clusters.

## Methods (R 4.4.2, rrBLUP 4.6.3)
- **Allele frequency:** frequency of the trait-increasing allele, defined by the sign of the pooled EMMAX effect, in C1, C2 and C3.
- **Marker effect:** y_c ~ cycle + marker + g, with g ~ N(0, σ²g G), fitted by REML (`mixed.solve`, SE = TRUE). Fitted within C1, within C2, and pooled.
- **Heterogeneity:** z = (b_C1 − b_C2)/√(se_C1² + se_C2²), two-sided p.
- **Variance explained:** within-subspecies PVE = 2pq·b²/var(y_c).
- **Bug fixed during the run:** a first pass returned NA effects because `c(b = <named value>)` renamed the vector elements. The values were wrapped in `unname()` and the script re-run.

## Results (`locus_effects_by_subspecies.tsv`)
| Locus | Trait | Increasing-allele freq C1 / C2 / C3 | b C1 (se) | b C2 (se) | PVE C1 / C2 | p_het |
|---|---|---|---|---|---|---|
| AX-177639781 Aradu.A08 48.34 Mb | seed weight | 0.003 / 0.281 / 0.018 | −0.35 (0.54) | −0.42 (0.10) | 0.002 / 0.064 | 0.90 |
| AX-177639781 Aradu.A08 | pod weight | 0.003 / 0.281 / 0.018 | 0.10 (0.54) | −0.39 (0.10) | 0.000 / 0.053 | 0.38 |
| AX-147217820 Aradu.A03 123.0 Mb | seed weight | 0.939 / 0.602 / 0.414 | 0.15 (0.20) | −0.37 (0.08) | 0.004 / 0.070 | 0.013 |
| AX-176807312 Araip.B07 112.9 Mb | pod weight | 0.414 / 0.011 / 0.005 | −0.49 (0.10) | −0.20 (0.20) | 0.105 / 0.003 | 0.19 |
| AX-176812313 Araip.B01 131.7 Mb | ELS severity | 0.228 / 0.932 / 0.577 | 0.37 (0.15) | 0.49 (0.10) | 0.044 / 0.066 | 0.50 |
| AX-176815784 Araip.B01 132.1 Mb | ELS severity | 0.131 / 0.929 / 0.564 | 0.32 (0.15) | 0.51 (0.10) | 0.027 / 0.074 | 0.31 |
| AX-177639584 Araip.B08 124.3 Mb | LLS severity | 0.574 / 0.967 / 1.000 | 0.32 (0.12) | 0.50 (0.15) | 0.045 / 0.029 | 0.35 |
| AX-176819342 Aradu.A01 106.4 Mb | rust severity | 0.311 / 0.968 / 0.986 | −0.45 (0.12) | −0.46 (0.18) | 0.107 / 0.019 | 0.96 |

(b is the effect per ALT-allele dose on the y_c scale; the sign gives the direction of the ALT allele.)

## Interpretation
- **Effects are shared; frequencies are not.** Where a locus segregates in both subspecies, its effect is similar in both (heterogeneity p = 0.19–0.96). The A03 marker is the exception (p = 0.013): it has an effect in C2 and is near-fixed (0.94) in C1.
- **Seed and pod loci segregate in one subspecies only.** A08 segregates in fastigiata (28%) and is almost absent from hypogaea (0.3%). B07 segregates in hypogaea (41%) and is almost absent from fastigiata (1%).
- **Disease loci are near-fixed in fastigiata.** The rust and LLS loci have their increasing allele at 0.97 in C2, so they explain more variance in C1.
- **Consequence for prediction.** A model trained on one subspecies cannot learn these loci for the other. This is consistent with the cross-subspecies prediction gap (`Aim2/gs_structure_aware_20261126`) arising mainly from differences in which loci segregate, not from loci acting differently.

## Caveats
- C1 effect estimates for A08 have large SEs (0.54) because the allele is almost absent there.
- The loci are GWAS candidates at n ≈ 280 and their effects are subject to winner's curse in the pooled estimate.

## Reproduce
```sh
Rscript Aim2/gwas_locus_by_subspecies_20261127/01_locus_effects_by_subspecies.R
```


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Loci are now data-driven (top marker per trait under Q+K ancestry and under K). A08 (seed) and B07 (pod) unchanged; disease loci are new (ELS B07 118.28 Mb and B08 128.14 Mb; LLS A06 89.62 Mb and A07 0.09 Mb; rust A10 5.02 Mb), none suggestive. LLS A06 and rust A10 vary in both subspecies; heterogeneity p 0.36 and 0.68.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.
