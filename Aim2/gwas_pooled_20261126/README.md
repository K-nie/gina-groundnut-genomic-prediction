# Pooled-cycle GWAS with permutation thresholds and multi-locus confirmation

> **Correction (26 Nov 2026, script 03).** The permutation threshold in `01_pooled_gwas.R` (Methods step 2 and the Results table below) is anti-conservative. It shuffled the raw phenotype and reused the variance components fitted on the real phenotype, which destroys the kinship covariance the test assumes. Two independent reviewers found this, and `03_valid_null_thresholds.R` replaces it with two valid nulls: a parametric bootstrap from the fitted null model, and a whitened-residual permutation. Each used 1,000 draws (seed 20261128); output in `valid_null_thresholds.tsv`.
>
> | Trait | Top marker | −log₁₀p | 95% threshold (parametric / whitened perm.) | Genome-wide p (parametric / whitened perm.) | ×5 traits |
> |---|---|---|---|---|---|
> | Hundred-seed weight | AX-177639781 (A08) | 4.68 | 4.92 / 4.88 | 0.076 / 0.073 | 0.38 / 0.37 |
> | Hundred-pod weight | AX-176807312 (B07) | 4.34 | 4.86 / 4.80 | 0.140 / 0.139 | 0.70 / 0.69 |
> | ELS severity | AX-176812313 (B01) | 4.44 | 4.92 / 4.81 | 0.146 / 0.120 | 0.73 / 0.60 |
> | LLS severity | AX-177639584 (B08) | 5.02 | 4.71 / 4.93 | 0.027 / 0.041 | 0.14 / 0.21 |
> | Rust severity | AX-176819342 (A01) | 4.57 | 4.85 / 4.84 | 0.091 / 0.099 | 0.46 / 0.50 |
>
> **Corrected conclusion.** Only the B08 LLS marker passes its own trait's genome-wide 5% threshold. No locus survives correction across the five traits. A08 (seed weight) and A01 (rust) are suggestive (p ≈ 0.07–0.10). The "permutation p" and "×5" values in the table below are superseded.

Author: Benjamin Narh-Madey · Run: 26 Nov 2026

## Question (H3)
Which loci control hundred-seed weight, hundred-pod weight and foliar disease (early leaf spot, late leaf spot, rust severity) in the GINA panel? Do the loci hold up under a genome-wide permutation threshold and an independent multi-locus model?

## Why this design
The per-cycle scans (`Aim2/gwas_2026/`) split the panel into ~180 short-cycle and ~95 long-cycle lines. The two cycles share one genotype, so pooling them roughly doubles n. The earlier disease and within-cluster scans were fitted on record counts, not phenotypes (a `dcast` without `fun.aggregate` fell back to `length()`), and are superseded. The earlier bridge also mis-assigned 30 trial entries (see `Aim2/accession_bridge_corrected_20261126/`).

## Inputs
- `Aim2/analysis_inputs_20261126/phenotypes_long.tsv`:
  - Agronomic traits: genotype BLUEs from `Aim2/phenotype_twostage_20261126`. Hundred-seed and hundred-pod weight are single-trial S2 BLUEs.
  - Disease: AUDPC BLUEs per trial from `Aim2/disease_gwas_2026/disease_blues.tsv`, averaged over S1 and S2 within cycle.
  - y_c is each trait standardised within cycle.
- `Aim2/analysis_inputs_20261126/geno_phenotyped_lines.rds`: 283 lines; 7,681 markers on Aradu/Araip chromosomes (scaffold markers dropped) with MAF ≥ 0.05 among the phenotyped lines; mean-imputed; VanRaden method-1 G.
- n = 274 lines for seed and pod weight (95 LC); 283 for disease (100 LC). The one line entered in both cycles keeps its SC record.

## Methods (R 4.4.2; rrBLUP 4.6.3; GAPIT 4.1.0)
1. **Single-locus EMMAX-type mixed model (P3D).**
   - Null model y = Xb + g + e, g ~ N(0, σ²g G), fitted by ML (`rrBLUP::mixed.solve`).
   - X = intercept + cycle + k PCs of G. k ∈ {0,…,5} chosen by BIC of the null model; BIC chose k = 0 for all five traits.
   - Each marker tested by F-test after whitening with V = σ²g G + σ²e I.
   - MAF ≥ 0.05 re-applied per trait subset (7,678–7,681 markers).
2. **Genome-wide threshold.** 1,000 phenotype permutations per trait (seed 20261126). The 95th percentile of the per-permutation maximum −log₁₀p is the 5% genome-wide threshold. Genome-wide p = (1 + #{perm max ≥ observed max})/1,001.
3. **Other thresholds reported:** Bonferroni −log₁₀(0.05/m) = 5.19; Benjamini–Hochberg FDR across all markers × 5 traits.
4. **Multi-locus check.** GAPIT BLINK and FarmCPU on the same lines, y_c, cycle covariate and PCA.total = 0. Their p-values are used only to confirm loci, never as thresholds. BLINK/FarmCPU p-values are not calibrated at n ≈ 280 and run optimistic: each model reports 1–7 Bonferroni hits per trait.

## Outputs
| File | Content |
|---|---|
| `emmax_pooled_all.tsv` | per trait × marker: chr, pos, MAF, beta, p, −log₁₀p, BH q (across 5 traits) |
| `emmax_pooled_summary.tsv` | per trait: n, PCs, SNP h², λGC, Bonferroni, permutation threshold, top marker, genome-wide permutation p |
| `emmax_pooled_top.tsv` | markers with −log₁₀p ≥ 4 or q < 0.1 |
| `gapit_blink_farmcpu_all.tsv`, `gapit_top3.tsv` | BLINK / FarmCPU results |
| `02_gapit_blink_farmcpu.R` | multi-locus script (`01_pooled_gwas.R` failed at its GAPIT step on a column-name error; the EMMAX outputs were already written) |

## Results
| Trait | SNP h² | λGC | Perm. 5% threshold | Top EMMAX marker | −log₁₀p | Genome-wide perm. p | BLINK / FarmCPU top-3 |
|---|---|---|---|---|---|---|---|
| Hundred-seed weight | 0.29 | 0.82 | 4.02 | AX-177639781, Aradu.A08 48,339,418 | 4.68 | 0.007 | FarmCPU (A08 same marker); BLINK also AX-147217820, Aradu.A03 123,007,478 |
| Hundred-pod weight | 0.26 | 0.82 | 4.11 | AX-176807312, Araip.B07 112,896,367 | 4.34 | 0.031 | both models, same marker |
| ELS severity | 0.38 | 0.88 | 4.36 | AX-176812313, Araip.B01 131,725,742 | 4.44 | 0.040 | BLINK AX-176815784, B01 132,119,581 |
| LLS severity | 0.35 | 0.90 | 4.34 | AX-177639584, Araip.B08 124,260,548 | 5.02 | 0.013 | not in top 3 (FarmCPU lists B01 132.1 Mb) |
| Rust severity | 0.24 | 0.94 | 4.08 | AX-176819342, Aradu.A01 106,352,235 | 4.57 | 0.015 | both models, same marker |

- AX-177639781 (A08 ~48.3 Mb) also passes the pod-weight permutation threshold (−log₁₀p 4.21), which points to a shared seed- and pod-size locus.
- **Multiplicity across traits.** Five traits were scanned. After Bonferroni across traits (5 × genome-wide p), only the A08 seed-weight locus stays below 0.05 (0.035). Rust (0.075), LLS (0.065), pod weight (0.155) and ELS (0.20) are suggestive. No marker reaches BH q < 0.1 across all markers × traits (minimum q = 0.29), and none reaches Bonferroni.
- λGC of 0.82–0.94 indicates mild deflation even with no PCs; kinship absorbs most structure.

## Caveats
- Cycle is confounded with subspecies (LC: 81 C1 / 20 C2; SC: 17 C1 / 166 C2). The within-cycle standardisation removes cycle means but not subspecies-specific variance.
- Marker positions are diploid-progenitor coordinates (Aradu V14167 / Araip K30076) from the GINA call set. Overlap with published QTL is only meaningful against loci reported on the same assembly; see `Aim2/literature_qtl_verified_20261126/`.
- Power: at n ≈ 280, only loci explaining a large share of variance are detectable. The reported loci are candidates for validation in an independent panel, not established QTL.

## Reproduce
```sh
Rscript Aim2/analysis_inputs_20261126/01_build_inputs.R
Rscript Aim2/gwas_pooled_20261126/01_pooled_gwas.R
Rscript Aim2/gwas_pooled_20261126/02_gapit_blink_farmcpu.R
```

## Q+K model with valid nulls (`04_qk_valid_nulls.R`, 26 Nov 2026)

**Why.** Every top marker carried an allele nearly private to one subspecies (round-2 review). The model was therefore refitted with subspecies as a fixed effect: X = [1, cycle, cluster == C2]. Both valid nulls (parametric bootstrap and whitened-residual permutation, 1,000 draws each) were re-run with the same seed as `03`.

**Command.** `Rscript 04_qk_valid_nulls.R` (log `run_04.log`, output `qk_valid_null_thresholds.tsv`, `sessionInfo_04.txt`).

| Trait | Top marker (unchanged) | −log₁₀ p | Threshold para. / perm. | p_GW para. / perm. |
|---|---|---|---|---|
| Hundred-seed weight | AX-177639781 | 4.54 | 4.96 / 4.81 | 0.112 / 0.078 |
| Hundred-pod weight | AX-176807312 | 4.50 | 4.90 / 4.73 | 0.114 / 0.087 |
| ELS | AX-176812313 | 4.55 | 4.91 / 4.80 | 0.102 / 0.090 |
| LLS | AX-177639584 | 4.66 | 4.71 / 4.88 | 0.059 / 0.082 |
| Rust | AX-176819342 | 4.45 | 4.77 / 4.78 | 0.126 / 0.116 |

**Result.** No locus is significant under Q+K. B08 LLS, which was significant without the subspecies term, drops to p = 0.06–0.08 (suggestive). The manuscript treats Q+K as primary.

**Power.** At n = 274–283 and threshold −log₁₀ p = 4.8, 80% power needs a marker explaining 8.6–8.9% of phenotypic variance. This is a 1-df χ² approximation that ignores kinship.

**Caveats.**
- The LOCO, within-trial, subsampling and scale checks were run on the model without the subspecies term.
- Monte Carlo SE of a genome-wide p near 0.05 with 1,000 draws is about 0.007.

## Q+K with continuous ancestry (`05_qcont_valid_nulls.R`, 26 Nov 2026)

**Why.** Round-3 review (stat-gen M2): the 0/1 cluster label in `04` misclassifies admixed lines. Here the fixed effects are the K = 3 sNMF ancestry coefficients Q1 and Q2. Q3 is dropped because Q1 + Q2 + Q3 = 1 and the intercept is already in the model. Same nulls, same 1,000 draws each, same seed as `04`.

**Command.** `Rscript 05_qcont_valid_nulls.R` (log `run_05.log`, output `qcont_valid_null_thresholds.tsv`, `sessionInfo_05.txt`).

| Trait | Top marker | −log₁₀ p | Threshold para. / perm. | p_GW para. / perm. |
|---|---|---|---|---|
| Hundred-seed weight | AX-177639781 (A08) | 4.85 | 4.94 / 4.96 | 0.060 / 0.060 |
| Hundred-pod weight | AX-177639781 (A08; was B07) | 4.28 | 4.88 / 4.83 | 0.154 / 0.150 |
| ELS | AX-176812313 (B01) | 4.32 | 4.91 / 4.95 | 0.159 / 0.172 |
| LLS | AX-177639584 (B08) | 4.82 | 4.81 / 4.93 | 0.050 / 0.072 |
| Rust | AX-176819342 (A01) | 4.65 | 4.89 / 4.88 | 0.071 / 0.070 |

**Result.** No locus passes under both nulls, so the null conclusion holds. B08 passes the parametric threshold by 0.003 −log₁₀ units but not the permutation threshold. Under the p < 0.10 rule, three loci are suggestive here: A08, B08 and A01. Under the hard-label model, only B08 was. Which loci count as suggestive therefore depends on how subspecies is coded. Report both, and do not single out any one locus.

## GLS power (`06_gls_power.R`, 26 Nov 2026)

**Why.** Round-3 review (math-stats M3). The earlier figure (8.6–8.9% PVE for 80% power) used the OLS non-centrality n·PVE/(1 − PVE). That formula ignores what the kinship whitening and the covariates absorb.

**Method.** For each marker, NCP = b²·‖Q W x‖², where W = V̂^(−1/2) is the whitening matrix and Q projects out X in whitened space. PVE = b²·var(x)/var(y_c). The required PVE is NCP₈₀·var(x)/(var(y)·‖Q W x‖²), where NCP₈₀ is the 1-df non-centrality giving 80% power at the trait's lower Q+K threshold. Computed for both codings (label, `04`; continuous ancestry, `05`).

**Command.** `Rscript 06_gls_power.R` (log `run_06.log`, output `gls_power.tsv`, `sessionInfo_06.txt`).

**Result.**
- Median PVE required: 21.6–24.8% across traits and codings.
- 10th–90th percentile over markers: 13.7–44.9%.
- OLS formula: 8.5–9.1%.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- `01_pooled_gwas.R` exited rc=1 in its GAPIT block (stale column names `Chr`/`Pos`); the EMMAX outputs had already been written. The block was fixed to `Chromosome`/`Position` (as in `02_gapit_blink_farmcpu.R`, which produced the GAPIT outputs used).
- K model: λ_GC 0.82–1.00. No marker passes both kinship-valid nulls in any model (K, Q+K label, Q+K ancestry). The former B08 LLS hit (p 0.027/0.041) is gone.
- Suggestive (p < 0.10 under both nulls): seed weight A08 AX-177639781 (K 0.083/0.062; ancestry 0.053/0.063; label 0.102/0.091, not suggestive); pod weight B07 AX-176807312 in all three codings (0.054–0.095). Disease top markers p ≥ 0.19 everywhere and change with coding.
- GLS power: median PVE for 80% power 19–25% (10th–90th percentile 12–44%).
- **Round 5 (27 Nov):** `06_gls_power.R` now uses the higher of the two thresholds (the rule needs both nulls) and reports PVE as a share of total variance, b²var(x)/(var(y)+b²var(x)), the same scale as the OLS figure. Median required PVE 16–20% (10th–90th percentile 11–31%); OLS 9%. Log `run_round5_06_gls_power.log`. The previous version is kept as `_preclean_archive_20261126/gwas_pooled_20261126/06_gls_power_round4.R`.

- **Round 7 (27 Nov):** the scans (03/04/05/07) test F(1, n − p − 1), but `06_gls_power.R` solved for the noncentrality of a 1-df χ². It now uses the noncentral F with the same residual df. Median required PVE (share of total) 16–21% (10th–90th percentile 12–31%); OLS 9% unchanged. Before the change the script was re-run unmodified and reproduced the Round 5 `gls_power.tsv` byte for byte, confirming the 17:09 Round 6 edit touched comments only. Log `run_round7_06_gls_power.log`; χ² version archived as `_preclean_archive_20261126/gwas_pooled_20261126/06_gls_power_round6_chisq.R` (output `gls_power_round6_chisq.tsv`). The 1-df χ² note at line 91 and the 16–20% figure above are superseded.

## Re-run, 2 Dec 2026 (T12 added; season-adjusted disease means)
All outputs here were regenerated twice from `analysis_inputs_20261126`: first after LC T12 was joined to its genotype (284 lines; driver `Aim2/_rerun_stage3_T12.sh`, logs `run_t12_*.log`), then after disease phenotypes were changed to a season-adjusted two-season mean, because ten lines scored in S1 only had been scored as falsely resistant (driver `Aim2/_rerun_stage3_seasonadj.sh`, logs `run_sadj_*.log`; details in `analysis_inputs_20261126/README.md`). Current outputs are from the second run. Previous outputs: `Aim2/_preT12_archive_20261202/` and `Aim2/_T12plainmean_archive_20261202/`. All scripts exited with code 0. Seed- and pod-weight results are essentially unchanged; disease results changed (top markers, rust–leaf-spot genetic correlations), with no disease marker significant either way.

## Re-run, 14–15 Dec 2026 (ten one-season disease lines dropped; 10,000 null draws)
- **Null draws.** `03_valid_null_thresholds.R`, `04_qk_valid_null_thresholds.R` and `05_qcont_valid_nulls.R` now use `NS <- 10000` draws for both the parametric bootstrap and the whitened-residual permutation. Genome-wide p = (1 + #{null max >= obs})/10,001; Monte Carlo SE about 0.002 at p = 0.05. Each trait uses `set.seed(20261128 + trait index)` in all three scripts, so the three subspecies codings are compared on common random numbers.
- **Why.** Round-8 review: with 1,000 draws (SE about 0.007) Monte Carlo error alone could move a p-value across the 0.10 suggestive line.
- **Phenotypes.** All five traits now n = 274 (disease lines scored in both seasons only; see `analysis_inputs_20261126/README.md`). Seed and pod weight data are unchanged.
- **Results** (p_GW parametric / permutation):

| Trait | K | Q+K, label | Q+K, ancestry |
|---|---|---|---|
| Seed weight (A08 AX-177639781) | 0.068 / 0.067 | 0.094 / 0.096 | 0.055 / 0.053 |
| Pod weight (B07 AX-176807312) | 0.090 / 0.089 | 0.061 / 0.061 | 0.099 / 0.098 |
| ELS (A06 AX-176795317 in all three) | 0.264 / 0.260 | 0.260 / 0.262 | 0.476 / 0.468 |
| LLS | 0.434 / 0.431 (B07 AX-176819531) | 0.478 / 0.492 (A04 AX-176819424) | 0.070 / 0.068 (A06 AX-176817586) |
| Rust (B10 AX-177637289 in all three) | 0.173 / 0.171 | 0.181 / 0.184 | 0.218 / 0.210 |

- Nothing is significant (p < 0.05 under both nulls) in any coding. Seed and pod weight are suggestive in all three codings, LLS only with continuous ancestry. With 1,000 draws the pod-weight ancestry p had been 0.097 / 0.126. λ_GC (model without subspecies) 0.81–0.98. GLS power: median PVE for 80% power 16–20% (10th–90th percentile 11–31%).
