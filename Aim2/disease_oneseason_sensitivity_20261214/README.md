# Disease association without the ten one-season lines (14 Dec 2026)

Author: Benjamin Narh-Madey

## Question

Ten genotyped lines have disease scores from season 1 (S1) only. Their entries were unscored on every season-2 (S2) plot, for every disease and agronomic trait. Until 14 Dec 2026 the disease phenotype was a season-adjusted mean. Each AUDPC BLUE was centred on its trial mean, the deviations were averaged, and the cycle mean was added back. For two-season lines this equals the plain two-season mean.

Review round 8 (math-stats referee and statistical-genetics reviewer) found a problem with this. The adjustment fixes the mean of the one-season lines but not their scale. S2 carries almost no genetic variance for rust and for long-cycle ELS. In `Aim2/disease_gwas_2026/disease_heritability.tsv`, the S2 severity var_g is:
- 4.2e-4 for LC rust;
- 3.8e-10 for LC ELS;
- 0 for SC rust.

A single S1 value therefore enters on roughly twice the genetic spread of a two-season mean. This script asks whether these ten lines drive the top disease markers.

## What it does

`01_drop_oneseason_lines.R`:
1. Reads `analysis_inputs_20261126/phenotypes_long.tsv`, which at run time still held the season-adjusted values for all 284 lines.
2. Identifies the ten lines as those with disease records but no S2 seed-weight record. A `stopifnot` checks that there are exactly ten.
3. Drops these lines and re-standardises each disease trait within cycle.
4. Repeats the pooled EMMAX P3D scan:
   - under the three subspecies codings: K only; K = 3 cluster label + K; continuous ancestry Q1 + Q2 + K;
   - each with both kinship-valid nulls (parametric bootstrap and whitened-residual permutation);
   - with 1,000 draws each and seed 20261214;
   - with MAF ≥ 0.05 recomputed on the 274 lines, which leaves 7,678 markers.

Command (from this folder): `Rscript 01_drop_oneseason_lines.R > run.log 2>&1`

## Output

`disease_drop_oneseason_valid_nulls.tsv` has one row per trait × coding: n, markers, SNP heritability, top marker, observed maximum −log₁₀ p, both 95% thresholds and both genome-wide p.

| Trait | Coding | Top marker | max −log₁₀ p | p (parametric / permutation) |
|---|---|---|---|---|
| ELS | K | AX-176795317 | 4.01 | 0.272 / 0.273 |
| ELS | label + K | AX-176795317 | 3.99 | 0.274 / 0.274 |
| ELS | ancestry + K | AX-176795317 | 3.66 | 0.454 / 0.468 |
| LLS | K | AX-176819531 | 3.70 | 0.456 / 0.432 |
| LLS | label + K | AX-176819424 | 3.62 | 0.492 / 0.491 |
| LLS | ancestry + K | AX-176817586 | 4.69 | 0.069 / 0.063 |
| Rust | K | AX-177637289 | 4.22 | 0.180 / 0.166 |
| Rust | label + K | AX-177637289 | 4.21 | 0.187 / 0.188 |
| Rust | ancestry + K | AX-177637289 | 4.11 | 0.221 / 0.227 |

Without the ten lines, the rust top marker under continuous ancestry is no longer AX-177642256 (B10), which the round-8 statistical-genetics review traced to two one-season lines (T107, T184) that carry its rare allele. It is AX-177637289 under every coding. No disease marker reaches genome-wide significance.

## Decision

On 14 Dec 2026 Benjamin chose to drop the ten lines from every disease analysis. They are dropped in `analysis_inputs_20261126/01_build_inputs.R` (`dz <- dz[n_seasons == 2]`) and in `disease_gwas_2026_fixed_20261126/02_disease_gwas_sweep.R`. Disease now uses the same 274 lines as seed and pod weight.

The full stage-3 re-run (`Aim2/_rerun_stage3_drop10.sh`) regenerated every disease-dependent output, with the genome-wide nulls raised to 10,000 draws. This folder keeps the 1,000-draw check that motivated the decision. The manuscript values come from the re-run outputs, not from this table.

## Software

R 4.4.2, data.table, rrBLUP 4.6.3. See `sessionInfo.txt`.
