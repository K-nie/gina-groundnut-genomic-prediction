# disease_gwas_2026_fixed_20261126

Author: Benjamin Narh-Madey. Re-run on 26 Nov 2026.

## What and why
Exploratory GWAS of six disease measures (ELS, LLS, rust × severity, incidence; AUDPC BLUEs) per cycle, rrBLUP kinship + 5 PCs, marker-wise Bonferroni (−log10 p 5.23). Reported in manuscript Supplementary Note 2: 1 of 12 scans passes the marker-wise threshold (SC ELS severity, 5.55); none passes after correcting for the 12 scans.

## The fix
The original script in `Aim2/disease_gwas_2026/` reshaped per-season BLUEs to wide format with `data.table::dcast(..., value.var = "BLUE")`. Where a genotype appeared more than once in a cycle × trait × season cell (two trial entries bridged to the same accession), `dcast` filled the cell with a **count** (its default `fun.aggregate = length`) instead of a phenotype. Checked 26 Nov 2026: 104 of 7,249 cells, from 4 genotypes, were duplicated under the bridge these scripts use. The fixed copy adds `fun.aggregate = mean` and writes to this folder, reading unchanged inputs from `Aim2/disease_gwas_2026/`. Results in `Aim2/disease_gwas_2026/` should not be used.

## Inputs
- Per-season BLUEs and marker map from `Aim2/disease_gwas_2026/` (and the files the script names there).
- Genotypes: `Aim1/reproducibility_2026/genotfinal.rds` (8,429 SNPs, 1,049 accessions), via the script's paths.

## Command
`Rscript 02_disease_gwas_sweep.R` (log in `run.log`). Batch re-run of all five fixed folders finished with every script returning 0; the wrapper's final step returned exit code 1 after the last script had finished.

## Outputs
- `disease_gwas_all.tsv`
- `disease_gwas_per_trait.tsv`
- `disease_gwas_suggestive.tsv`
- `figures`
- `run.log`

## Software
R 4.4.2, data.table 1.18.2.1, rrBLUP 4.6.3 (BGLR 1.1.4 for the Bayesian folder; ranger for RF); see `run.log`.

## Caveats
- **Old bridge.** These scripts still join trials to genotypes through `Aim2/gs_feasibility_2026/accession_bridge.tsv`, not the programme-matched `Aim2/accession_bridge_corrected_20261126/` used for the manuscript (25 entries re-pointed, 5 dropped). The results are therefore approximate.
- Exploratory. These scans do not use the kinship-valid genome-wide nulls of `Aim2/gwas_pooled_20261126`, and they are outside the manuscript's inference family.

## Re-run on cleaned field data (26 Nov 2026)
All outputs in this folder were regenerated after the cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (log `run_rerun_*.log`; pre-cleaning outputs in `Aim2/_preclean_archive_20261126/`). Hit counts quoted above this section are pre-cleaning. Current marker-wise Bonferroni hits (−log10 p > 5.23), as in Supplementary Table S3 and Supplementary Note 2: all traits × cycle — SC single-plant seed weight 5.97, LC plant height 5.87, SC single-plant pod weight 5.44; disease × cycle — none; within subspecies — *fastigiata* SC days to 50% flowering 5.95 and single-plant seed weight 5.54.

## Season-adjusted two-season mean (2 Dec 2026)
- Ten genotyped lines have disease severity from S1 only, and S1 had much lighter leaf-spot pressure than S2 (LC ELS severity 3.79 vs 6.51). The plain `rowMeans(na.rm = TRUE)` therefore scored them as resistant. `02_disease_gwas_sweep.R` now centres each BLUE on its trial (season × cycle) mean before averaging and adds back the cycle mean of the trial means, the same fix as `analysis_inputs_20261126/01_build_inputs.R`. Lines with both seasons keep their old value exactly. The bridge used here is unchanged (`gs_feasibility_2026/accession_bridge.tsv`).
- Re-run: `Rscript 02_disease_gwas_sweep.R` (43 s; log `run_sadj_02_disease_gwas_sweep.log`). Previous outputs: `Aim2/_T12plainmean_archive_20261202/disease_gwas_2026_fixed_20261126/`.
- Effect: severity (SV) maxima changed (LC ELS 3.54→3.53, LC LLS 2.97→3.51, LC RS 4.36→3.49, SC ELS 3.80→3.95, SC LLS 3.40→3.51, SC RS 4.28→3.78); incidence (INC) traits are unchanged. Suggestive hits (−log10 p ≥ 4) fell from 6 to 4: LC rust A06 AX-147224833 and SC rust B10 AX-177639117 dropped out. Neither had been cited. Still no Bonferroni hit in any of the 12 scans.
- Caveat: the one-season lines carry S2 incidence BLUEs near zero (e.g. LC T12: ELS −0.02, LLS 0.46, rust 0.00), which look like unscored plots that the cleaning rule (severity zeros) did not catch for incidence. Incidence is used only in this exploratory sweep, not in any inferential analysis.

## Re-run, 15 Dec 2026 (lines scored in both seasons only)
- `02_disease_gwas_sweep.R` now keeps only lines with finite S1 and S2 BLUEs (`blues_wide <- blues_wide[is.finite(S1) & is.finite(S2)]`) before forming the two-season mean, matching the main analysis (ten one-season lines dropped). Log: `run_drop10_02_disease_gwas_sweep.log`.
- Result: no disease measure passed the marker-wise Bonferroni threshold (−log₁₀ p 5.23) in any of the 12 scans; the largest was SC ELS incidence (4.94). Severity scans used 178 (SC) and 97 (LC) lines.
