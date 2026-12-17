# Aim 2, sub-sections 1c + 3c (disease AUDPC + disease GWAS)

Author: Benjamin Narh-Madey
Date: 2026-06-08

Position in the project: Aim 2 sub-section 1c (AUDPC progression curves
from raw disease scores feed into Aim 2 sub-section 3c, the disease GWAS
on AUDPC-based BLUEs). Consumes raw disease scores from
`../phenotype_met_2026/long_disease.tsv`, the K = 3 cluster labels from
`../../Aim1/structure_2026/Q_K3.tsv`, and the marker matrix + map from
`../../Aim1/reproducibility_2026/` and `../gwas_2026/marker_map.tsv`.

## What this step does

1. AUDPC (Shaner-Finney 1977; Madden et al. 2007) progression-curve
   integration from plot-level disease scores at three timepoints (F =
   first flowering, S = mid-season, E = harvest) for three diseases
   (ELS = early leaf spot, LLS = late leaf spot, RS = rust) and two
   metrics (SV = severity 1-5 scale, INC = incidence %).
2. Alpha-lattice mixed model BLUEs on the AUDPC integral per (env,
   disease, metric); Cullis H<sup>2</sup>; across-season repeatability.
3. rrBLUP::GWAS K + 5 PC mixed-model GWAS on each disease BLUE per
   cycle.
4. Curve-based replacement for the original heritability heatmap:
   per-cluster mean disease progression with +/- 1 SE ribbon, per-
   accession LLS spaghetti with cluster-mean overlay, AUDPC distribution
   density curves, and H<sup>2</sup>-across-environment curves.

## Why

Disease tolerance is one of the most decision-relevant phenotypes in
sub-Saharan groundnut production (LLS and rust drive much of the late-
season yield loss). The AUDPC integral consolidates three time-point
scores into a single per-accession statistic that is comparable across
trials. GWAS on AUDPC-based BLUEs then asks whether tolerance is
controlled by a small number of resistance alleles or sits on a
polygenic background. The progression-curve visualisations replace the
heritability heatmap so the reader sees the disease dynamic that the
AUDPC integrates over, not just the heritability summary that emerges
from it.

## Headline findings

- Disease-trait heritability is high in 2 of 4 environments. Cullis
  H<sup>2</sup> medians: S1_SC 0.74, S1_LC 0.69, S2_SC 0.80, S2_LC 0.85.
  The S1_LC and S2_SC dips are concentrated in the incidence-metric
  traits where 0 / 1 scoring at first flowering creates a zero-floor
  effect that bottoms out the across-block variance.
- Disease progression curves by cluster show C3 with consistently
  higher mean LLS severity at harvest (mean S 1.7, mean E 4.2) than
  C1 (mean E 2.8) and C2 (mean E 3.3) - the Senegal-isolated lineage
  carries the weakest LLS-tolerance allele set. ELS and rust do *not*
  separate cluster means.
- Disease GWAS max -log10p per (cycle, disease, metric):
  - SC ELS_INC 5.6, SC LLS_INC 5.4, SC RS_SV 5.5 (suggestive in SC)
  - LC ELS_INC 11.7, LC LLS_INC 11.7, LC RS_SV 11.7 (Bonferroni in LC)
  - The LC panels exhibit the same shared-top-marker pattern that the
    panel-wide agronomic LC GWAS does - the same handful of markers
    (mostly on Aradu.A09 and Araip.B02) reappear across uncorrelated
    diseases within the same (cycle, n). This is the structure-
    confounding signature; the within-cluster scan is the appropriate
    follow-up.
- Across-season repeatability (Pearson r per S1 vs S2 BLUE):
  median r ~ 0.16 across the 6 disease x metric panels - low.
  Disease BLUEs aggregate within-season biological signal cleanly
  (Cullis H<sup>2</sup> 0.7 - 0.9) but the trait identity is not stable
  across seasons; the disease pressure environment changes
  substantially S1 to S2.

## Caveats

1. **AUDPC is computed with the trapezoidal rule across only three
   time-points (F / S / E).** A denser scoring schedule would tighten
   the AUDPC point estimate. The current three-point integral is the
   project standard but should be read as an order-of-magnitude index,
   not a precise area.
2. **The structure-confounding LC pattern documented for agronomic
   traits also applies to the disease GWAS panels.** The LC Bonferroni
   hits at -log10p = 11.7 are *not* 6 independent disease-resistance
   loci; they are correlated structure-confounded markers. The within-
   cluster disease GWAS is not in this folder; it can be added as
   `within_cluster_gwas_2026` already runs the within-cluster sweep on
   agronomic traits. A future iteration extends that sweep to the
   disease panel.
3. **C3 carries the weakest LLS-tolerance allele set** in the cluster
   means, but the C3 n in the SC trial is essentially zero (the
   APGCORSET trial used C1 + C2 - dominant lines). The C3-LLS reading
   is therefore based on the few admixed accessions with non-trivial
   Q_3, not on a clean C3-only sample.
4. **The progression-curve facets mix SV (1-5 severity) and INC (%)
   on the same panel with free y-axes.** Comparing magnitudes across
   metrics requires reading the y-axis labels carefully; the figure
   prioritises curve shape and cluster ordering over absolute scale
   comparison.

## Inputs

| Path                                                  | Source                                  |
|-------------------------------------------------------|-----------------------------------------|
| `../phenotype_met_2026/long_disease.tsv`              | Raw plot-level disease scores            |
| `../gwas_2026/marker_map.tsv`                         | chr / pos per marker                    |
| `../../Aim1/structure_2026/Q_K3.tsv`                          | K = 3 cluster labels                    |
| `../gs_feasibility_2026/G_matrix.rds`                 | VanRaden G + accession list             |
| `../gs_feasibility_2026/accession_bridge.tsv`         | (cycle, T-code) -> geno_name harmonisation |

## Outputs

| Path                                              | Content                                                       |
|---------------------------------------------------|---------------------------------------------------------------|
| `01_disease_audpc_blues.R`                        | AUDPC integral + alpha-lattice BLUEs + Cullis H<sup>2</sup>   |
| `02_disease_gwas_sweep.R`                         | rrBLUP::GWAS on AUDPC BLUEs                                   |
| `03_figures.R`                                    | Original summary heatmaps (heritability heatmap replaced)      |
| `04_progression_curves.R`                         | Original per-cluster + tolerant-vs-susceptible curves         |
| `05_audpc_curves.R`                               | Canonical AUDPC curve panel (replaces the H<sup>2</sup> heatmap) |
| `disease_blues.tsv`                               | Per (env, trait, T-code) BLUE                                  |
| `disease_heritability.tsv`                        | Per (env, trait) Cullis H<sup>2</sup>                          |
| `disease_across_season_r.tsv`                     | Per-cycle S1-vs-S2 Pearson r per disease x metric              |
| `disease_gwas_all.tsv`                            | Per-marker -log10p, MAF, n per (cycle, disease, metric)        |
| `disease_gwas_per_trait.tsv`                      | Per-(cycle, disease, metric) max -log10p + sig counts          |
| `disease_gwas_suggestive.tsv`                     | -log10p >= 4                                                  |
| `figures/fig_disease_across_season_r.{png,pdf}`   | Across-season r bar                                           |
| `figures/fig_disease_gwas_max_nlogp.{png,pdf}`    | Per-trait max -log10p bar                                     |
| `figures/fig_disease_progression_by_cluster.{png,pdf}` | Cluster-mean curves                                       |
| `figures/fig_disease_progression_tolerant_vs_susceptible.{png,pdf}` | Top tolerant vs susceptible per cycle           |
| `figures/fig_audpc_curves_per_disease.{png,pdf}`  | Per-disease cluster curves with SE ribbon                     |
| `figures/fig_audpc_spaghetti_LLS_SV.{png,pdf}`    | Per-accession LLS severity progression + cluster mean overlay |
| `figures/fig_audpc_distribution_curves.{png,pdf}` | AUDPC density per (cluster, env)                              |
| `figures/fig_disease_heritability_curves.{png,pdf}` | H<sup>2</sup> across env curves (replaces the heatmap)       |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript disease_gwas_2026/01_disease_audpc_blues.R    # ~3 min
Rscript disease_gwas_2026/02_disease_gwas_sweep.R     # ~6 min
Rscript disease_gwas_2026/03_figures.R                # ~5 s
Rscript disease_gwas_2026/04_progression_curves.R     # ~10 s
Rscript disease_gwas_2026/05_audpc_curves.R           # ~12 s
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`, `patchwork`, `agricolae`
(for AUDPC reference). Random seed 20260604 fixed.

## Key references

1. Shaner G, Finney RE. 1977. The effect of nitrogen fertilization on the
   expression of slow-mildewing resistance in Knox wheat. *Phytopathology*
   67:1051-1056.
2. Madden LV, Hughes G, van den Bosch F. 2007. *The Study of Plant Disease
   Epidemics.* APS Press.
3. Endelman JB. 2011. Ridge regression and other kernels for genomic
   selection with R package rrBLUP. *Plant Genome* 4:250-255.
4. Holbrook CC *et al.* 2013. Recent advances in peanut breeding and
   genetics. *Plant Breed Rev* 30:299-355.
5. Cullis BR, Smith AB, Coombes NE. 2006. On the design of early generation
   variety trials with correlated data. *J Agric Biol Environ Stat*
   11:381-393.


## Re-run on cleaned field data (26–27 Nov 2026)

All outputs in this folder were regenerated after the plot-level cleaning in `Aim2/phenotype_met_2026/01b_clean_long.R` (2,067 values changed; rules A1–A3, D1–D2 in that README). Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/<this folder>/`. Driver: `Aim2/_rerun_stage1.sh` / `_rerun_stage2.sh`; per-script logs `run_rerun_*.log`. Software as in `sessionInfo*.txt` (R 4.4.2).

- Only `01_disease_audpc_blues.R` was re-run (it supplies `disease_blues.tsv` to `analysis_inputs_20261126`). The old scan outputs `disease_gwas_all.tsv`, `disease_gwas_per_trait.tsv`, `disease_gwas_suggestive.tsv` were NOT re-run and are superseded by `gwas_pooled_20261126` and `disease_gwas_2026_fixed_20261126`. Do not cite them.
