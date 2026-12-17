# Trait means by subspecies and by trial × season

Run on 2026-12-15.

## Question

The manuscript reported prediction, stability and association results without ever
describing the phenotypes themselves. A reviewer cannot judge whether the two
subspecies are agronomically distinct, nor whether the trial means are plausible for
Fumesua, without a descriptive table. This analysis produces two:

1. Do *hypogaea* (C1) and *fastigiata* (C2) differ in the 13 traits used for prediction
   and association, once the maturity-cycle trial is accounted for?
2. What were the entry-level means, spreads and precision in each trial × season?

The first feeds manuscript Table 3 and Figure 4. The second feeds Supplementary Table S17.

## Inputs

| File | What it holds |
|---|---|
| `../analysis_inputs_20261126/phenotypes_long.tsv` | Line BLUEs used in every downstream analysis, with subspecies cluster and trial |
| `../phenotype_met_2026/blues_long.tsv` | Entry BLUEs per trial × season, with their standard errors |

Phenotype provenance is documented in those two folders' READMEs. Nothing is
re-derived here.

The 13 traits are hundred-seed weight, hundred-pod weight, pod length, pod width,
seed length, seed width, shelling percentage, plant height, days to first flower,
days to maturity, and ELS, LLS and rust AUDPC.

## Method

Subspecies and trial are confounded in this experiment. Most C1 lines sit in the
long-cycle trial (76–81 of 92–98) and most C2 lines in the short-cycle trial
(163–166 of 183–186). A raw difference of means would therefore partly measure the
trial, not the subspecies. Each trait is instead fitted as

    lm(y ~ cycle + cluster)

so the reported `diff_C2_minus_C1_adj` is the subspecies contrast holding trial
constant. The test of the subspecies term is the `anova()` F-test, Holm-adjusted
across the 13 traits (`p.adjust(..., "holm")`).

This adjustment reduces but does not remove the confounding, because the two factors
are far from orthogonal. That limit is stated in the manuscript (Table 3 note and
§4.7) and is the reason the paper does not rest a causal claim on these contrasts.

Only C1 and C2 lines enter. C3 (Senegalese Precol) lines were not phenotyped in these
trials. Trait values are two-season BLUEs for the eight traits scored in both seasons,
season-2 BLUEs for hundred-seed and hundred-pod weight (scored in S2 only), and the
two-season mean of the AUDPC BLUEs for the three diseases.

## Reproduce

```
cd Aim2/trait_means_20261215
Rscript 01_trait_means.R
```

No random seed is needed. `lm`, `anova` and `p.adjust` are deterministic.

## Outputs

| File | Contents |
|---|---|
| `trait_means_by_subspecies.tsv` | 13 rows. Per trait: n per cluster and per trial, mean ± SD per cluster, overall range, trial-adjusted C2 − C1 with SE, F, residual df, raw p and Holm p |
| `trait_means_by_trial_season.tsv` | 36 rows. Per trait × season × trial: entries, mean, SD, minimum, maximum, mean SE of the entry BLUE |
| `run.log` | Console output of the run |
| `sessionInfo.txt` | R and package versions |

`trait_means_by_trial_season.tsv` is shipped as `Supplementary_Table_S17.tsv`.

## Results worth noting

Eight of 13 traits differ between subspecies after Holm adjustment. *Hypogaea* lines
carry heavier seeds (−5.31 g per hundred for C2, p = 0.006), longer seeds (−1.23 mm,
p = 4.9×10⁻⁷) and longer pods (−1.92 mm, p = 0.009), and flower and mature later
(−1.35 and −2.50 days). *Fastigiata* lines are taller (+3.45 cm) and score higher for
ELS (+0.36) and LLS (+0.52) AUDPC. Hundred-pod weight, pod width, seed width,
shelling percentage and rust show no difference after adjustment.

The disease direction is worth flagging: *fastigiata* reached higher leaf spot AUDPC
despite maturing earlier, so shorter field exposure does not explain it. Because
disease and trial are confounded exactly as subspecies and trial are, this contrast
needs lines of both subspecies in one trial before it can be attributed to subspecies.

## Software

R 4.4.2 (2024-10-31), x86_64-apple-darwin20, macOS 26.6.1. Base `stats` only, no
contributed packages. Full output in `sessionInfo.txt`.

## Line counts corrected (2026-12-16)

`n_C1` and `n_C2` counted rows, not distinct lines:

```r
n_C1 = sum(d$cluster == "C1")          # before
n_C1 = length(unique(d$geno[d$cluster == "C1"]))   # after
```

One C1 genotype, `Ug-164_Oug-ICGV SM 06518`, carries two entries in
`phenotypes_long.tsv`, so the row count returned 92 where there are 91 lines. Every
C1 count in the file, and therefore in main-text Table 3, was one too high across all
13 traits (92/96/98 rather than 91/95/97); every C2 count was already right, because
no C2 genotype is duplicated. The column is headed "Lines", so distinct genotypes is
the intended quantity.

Means, SDs, the adjusted difference, F and p are unchanged: they are computed over
observations, and the duplicate contributes two observations of one line by design,
with `cycle` in the model. Re-run gives `n_C1` 91/95/97 against the cleaned
phenotypes for all 13 traits, checked by recounting distinct `geno` per cluster.

The same off-by-one reached Table 3 in the manuscript and was corrected there on
2026-12-15, before this script was fixed; the two now agree. Two claims in
`factcheck_cleaned.R` pin the table to the phenotype file so it cannot drift again.
