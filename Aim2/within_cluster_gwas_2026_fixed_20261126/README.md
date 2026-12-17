# within_cluster_gwas_2026_fixed_20261126

Author: Benjamin Narh-Madey. Re-run on 26 Nov 2026.

## What and why
Exploratory GWAS within each K = 3 subspecies cluster (C1 hypogaea, C2 fastigiata) per cycle, all traits, rrBLUP kinship + 3 PCs (`n.PC = 3` in the GAPIT call), marker-wise Bonferroni 5.23. Supplementary Note 2: 3 of 36 scans pass the marker-wise threshold (all C2 SC: shelling % 6.05, days to 50% flowering 5.95, single-plant seed weight 5.56); none passes after correcting for 36 scans (~6.8). NOTE: the script header's cluster descriptions ('East African n~150', 'West/Southern n~120') are stale; C1 = hypogaea, C2 = fastigiata, with n given in the per-trait summary.

## The fix
The original script in `Aim2/within_cluster_gwas_2026/` reshaped per-season BLUEs to wide format with `data.table::dcast(..., value.var = "BLUE")`. Where a genotype appeared more than once in a cycle × trait × season cell (two trial entries bridged to the same accession), `dcast` filled the cell with a **count** (its default `fun.aggregate = length`) instead of a phenotype. Checked 26 Nov 2026: 104 of 7,249 cells, from 4 genotypes, were duplicated under the bridge these scripts use. The fixed copy adds `fun.aggregate = mean` and writes to this folder, reading unchanged inputs from `Aim2/within_cluster_gwas_2026/`. Results in `Aim2/within_cluster_gwas_2026/` should not be used.

## Inputs
- Per-season BLUEs and marker map from `Aim2/within_cluster_gwas_2026/` (and the files the script names there).
- Genotypes: `Aim1/reproducibility_2026/genotfinal.rds` (8,429 SNPs, 1,049 accessions), via the script's paths.

## Command
`Rscript 01_within_cluster_gwas.R` (log in `run.log`). Batch re-run of all five fixed folders finished with every script returning 0; the wrapper's final step returned exit code 1 after the last script had finished.

## Outputs
- `figures`
- `run.log`
- `within_cluster_gwas_all.tsv`
- `within_cluster_per_trait_summary.tsv`
- `within_cluster_suggestive_hits.tsv`

## Software
R 4.4.2, data.table 1.18.2.1, rrBLUP 4.6.3 (BGLR 1.1.4 for the Bayesian folder; ranger for RF); see `run.log`.

## Caveats
- **Old bridge.** These scripts still join trials to genotypes through `Aim2/gs_feasibility_2026/accession_bridge.tsv`, not the programme-matched `Aim2/accession_bridge_corrected_20261126/` used for the manuscript (25 entries re-pointed, 5 dropped). The results are therefore approximate.
- Exploratory. These scans do not use the kinship-valid genome-wide nulls of `Aim2/gwas_pooled_20261126`, and they are outside the manuscript's inference family.

## Re-run on cleaned field data (26 Nov 2026)
All outputs in this folder were regenerated after the cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (log `run_rerun_*.log`; pre-cleaning outputs in `Aim2/_preclean_archive_20261126/`). Hit counts quoted above this section are pre-cleaning. Current marker-wise Bonferroni hits (−log10 p > 5.23), as in Supplementary Table S3 and Supplementary Note 2: all traits × cycle — SC single-plant seed weight 5.97, LC plant height 5.87, SC single-plant pod weight 5.44; disease × cycle — none; within subspecies — *fastigiata* SC days to 50% flowering 5.95 and single-plant seed weight 5.54.

## within_cluster_gwas_all.tsv is not in this repository

The full per-marker result table (24 MB) is in the Zenodo archive for this study. It is written by the numbered script in this folder and read only by the Manhattan and QQ script beside it, so running this folder in order regenerates it.
