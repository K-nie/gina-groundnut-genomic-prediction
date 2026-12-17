# bayesian_gs_2026_fixed_20261126

Author: Benjamin Narh-Madey. Re-run on 26 Nov 2026.

## What and why
BayesB / BayesC vs GBLUP accuracy per cycle and trait (BGLR 1.1.4). Superseded in the manuscript by the paired-design BayesB/RKHS checks (§2.8); kept as a record. Run time about 10 h.

## The fix
The original script in `Aim2/bayesian_gs_2026/` reshaped per-season BLUEs to wide format with `data.table::dcast(..., value.var = "BLUE")`. Where a genotype appeared more than once in a cycle × trait × season cell (two trial entries bridged to the same accession), `dcast` filled the cell with a **count** (its default `fun.aggregate = length`) instead of a phenotype. Checked 26 Nov 2026: 104 of 7,249 cells, from 4 genotypes, were duplicated under the bridge these scripts use. The fixed copy adds `fun.aggregate = mean` and writes to this folder, reading unchanged inputs from `Aim2/bayesian_gs_2026/`. Results in `Aim2/bayesian_gs_2026/` should not be used.

## Inputs
- Per-season BLUEs and marker map from `Aim2/bayesian_gs_2026/` (and the files the script names there).
- Genotypes: `Aim1/reproducibility_2026/genotfinal.rds` (8,429 SNPs, 1,049 accessions), via the script's paths.

## Command
`Rscript 01_bayesian_alphabet.R` (log in `run.log`). Batch re-run of all five fixed folders finished with every script returning 0; the wrapper's final step returned exit code 1 after the last script had finished.

## Outputs
- `bayesian_vs_gblup.tsv`
- `figures`
- `run.log`

## Software
R 4.4.2, data.table 1.18.2.1, rrBLUP 4.6.3 (BGLR 1.1.4 for the Bayesian folder; ranger for RF); see `run.log`.

## Caveats
- **Old bridge.** These scripts still join trials to genotypes through `Aim2/gs_feasibility_2026/accession_bridge.tsv`, not the programme-matched `Aim2/accession_bridge_corrected_20261126/` used for the manuscript (25 entries re-pointed, 5 dropped). The results are therefore approximate.
- Exploratory. These scans do not use the kinship-valid genome-wide nulls of `Aim2/gwas_pooled_20261126`, and they are outside the manuscript's inference family.
