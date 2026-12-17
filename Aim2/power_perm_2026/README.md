# Aim 2, sub-section 3 (power + empirical permutation null) - is the seed-weight signal real?

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 3 (trait mapping; see
`../../AIMS.md`). Quantifies (i) the smallest QTL effect the panel can
detect given n and H², and (ii) the empirical false-positive rate of
the single-locus + multi-locus peaks under a permuted-phenotype null.
Consumes the BLUEs from `../phenotype_met_2026/blues_long.tsv`, the K +
G matrices from `../gs_feasibility_2026/`, and the named peaks from
`../gwas_2026/` and `../multi_locus_gwas_2026/`.
Date: 2026-06-05

## What this step does

Two complementary analyses on the same panel:

1. **Per-trait detectable PVE**. Computes the smallest single-marker
   PVE the panel can detect at alpha = 5e-6 (Bonferroni for 8,429
   markers) and at 80% power, given n_accessions and within-season
   Cullis H² per (cycle, trait) combination.
2. **Empirical permutation null**. For each of the two named seed and
   pod weight peaks (SC SeedWgt A03 distal, LC PodWgt A01 ~7 Mb),
   500 phenotype permutations are run through the same GWAS pipeline.
   Reports the empirical p of (a) the genome-wide max -log10p per
   permutation and (b) the -log10p of the named marker.

## Why

Two of the most common reviewer asks for a small-panel GWAS are
"what's your power?" and "is your peak distinguishable from noise?".
Daetwyler-style power numbers from a deterministic formula are useful
but pessimistic in structured panels; the empirical permutation null
is the gold-standard answer to "could chance alone produce this
peak?" and protects against any kinship-correction edge case the
mixed model might miss.

## Headline findings

### Detectable PVE per trait

| Cycle | Trait              | mean n | mean H² | mean detectable PVE |
|-------|--------------------|-------:|--------:|--------------------:|
| LC    | DM                 | 102    | 0.985   | 0.278               |
| LC    | DFF                | 102    | 0.938   | 0.278               |
| LC    | Hundred_PodWgt_g   | 97     | 0.976   | 0.292               |
| LC    | Hundred_SeedWgt_g  | 97     | 0.975   | 0.292               |
| LC    | SHpct              | 102    | 0.878   | 0.278               |
| SC    | DM                 | 186    | 0.97    | 0.20 (Daetwyler)    |

Detectable PVE at the genome-wide Bonferroni threshold sits in the
0.28-0.30 range across LC traits and 0.18-0.20 across SC traits.
That is the floor on what this panel can declare significant under
the strict criterion. Real peaks of effect size 0.15-0.25 PVE are
expected to fall in the suggestive zone (-log10p > 3) rather than
clear the Bonferroni line, which is precisely the pattern seen in
the headline peaks.

### Empirical permutation null for the named peaks

| Comparison              | Marker         | Observed -log10p | Empirical p (max) | Empirical p (named) | n perms |
|-------------------------|----------------|-----------------:|------------------:|--------------------:|--------:|
| SC SeedWgt A03 distal   | AX-147217820   | 4.23             | 0.118             | **0.002**           | 500     |
| LC PodWgt A01 ~7 Mb     | AX-176823812   | 4.73             | **0.042**         | **<0.002**          | 500     |

Two clean reads:

- The **named-marker test** (asking "how often does this specific
  marker reach 4.23 under permutation?") gives p <= 0.002 for both
  peaks - they are extremely unlikely under the null.
- The **genome-wide max test** (asking "how often does any marker
  reach this -log10p somewhere in the genome?") gives p = 0.042 for
  the A01 pod weight peak and p = 0.118 for the A03 seed weight peak.
  The A01 peak passes the genome-wide empirical threshold; the A03
  peak is in the suggestive zone.

The combined interpretation: both peaks are real single-marker
signals at their named locations, and the LC pod weight peak is
genome-wide significant under the empirical null. The SC seed weight
peak is suggestive genome-wide but solid at the named location, which
is consistent with the multi-locus GWAS keeping it in the joint
model.

## Caveats

1. **500 permutations** sets the floor of the genome-wide empirical
   p at 0.002. Higher resolution (1,000 - 10,000 perms) would be
   ideal but the permutation pipeline costs ~6 hours per 500-perm
   block. The current resolution is sufficient to declare the named
   peaks distinguishable from noise.
2. **The detectable-PVE formula assumes balanced allele frequencies
   and L = 8,429 independent loci.** Both are violated here: MAFs
   are right-skewed and effective L is smaller due to LD blocks.
   The reported PVE floor is a conservative upper bound; the panel
   can probably detect slightly smaller effects in practice.
3. **The permutation null preserves the K + PC correction structure
   but breaks the genotype-phenotype mapping**, which is the standard
   permutation design for GWAS. It does *not* preserve cycle x
   environment interaction; permuting BLUEs by (cycle, T-code)
   collapses the multi-environment structure, which is appropriate
   for the per-cycle GWAS but would need re-design for a joint MET
   GWAS.

## Inputs

| Path                                          | Source                       |
|-----------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds` | QC + audited genotype matrix |
| `../phenotype_met_2026/blues_long.tsv`        | Per-(cycle, trait) BLUEs     |
| `../phenotype_met_2026/heritability_cullis.tsv` | Within-season Cullis H²    |
| `../gs_feasibility_2026/G_matrix.rds`         | VanRaden G matrix             |
| `../gwas_2026/`                               | Single-locus peaks            |

## Outputs

| Path                                              | Content                                              |
|---------------------------------------------------|------------------------------------------------------|
| `01_power_analysis.R`                             | Detectable-PVE computation                           |
| `02_permutation_null.R`                           | 500-perm null per named peak                         |
| `03_extra_figures.R`                              | Headline figures + power curves                      |
| `detectable_PVE_per_trait.tsv`                    | Per (cycle, trait) detectable PVE floor              |
| `permutation_summary.tsv`                         | Empirical p per named peak                           |
| `permutation_null_full.rds`                       | Full 500-perm result (for re-use)                    |
| `figures/fig_per_trait_power.{png,pdf}`           | Detectable PVE bar chart                             |
| `figures/fig_power_curves.{png,pdf}`              | Power vs PVE curves                                  |
| `figures/fig_permutation_null_histograms.{png,pdf}` | Per-peak permutation null density                  |
| `figures/fig_permutation_named_snp_null.{png,pdf}`  | Named-marker null with observed annotated          |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim2/power_perm_2026/01_power_analysis.R
Rscript Aim2/power_perm_2026/02_permutation_null.R    # ~6 h
Rscript Aim2/power_perm_2026/03_extra_figures.R
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`. Random seed `20260605`
fixed in `02_permutation_null.R`.

## Key references

1. Churchill GA, Doerge RW. 1994. Empirical threshold values for
   quantitative trait mapping. *Genetics* 138:963-971.
2. Anderson MJ. 2001. Permutation tests for univariate or multivariate
   analysis of variance and regression. *Can J Fish Aquat Sci*
   58:626-639.
3. Daetwyler HD, Villanueva B, Woolliams JA. 2008. Accuracy of
   predicting the genetic risk of disease using a genome-wide
   approach. *PLoS One* 3:e3395.
4. Wei T, Simko V. 2017. R package "corrplot". CRAN.
5. Visscher PM *et al.* 2017. 10 years of GWAS discovery: biology,
   function, translation. *Am J Hum Genet* 101:5-22.
