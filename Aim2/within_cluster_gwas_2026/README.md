# Aim 2, sub-section 3b (within-cluster GWAS) - C1 and C2 GWAS without admixture LD

Author: Benjamin Narh-Madey
Date: 2026-06-07

Position in the project: Aim 2 sub-section 3, "b" half (the panel-wide
GWAS in `../gwas_2026/` is sub-section 3a). Consumes the K = 3 cluster
labels from `../../Aim1/structure_2026/Q_K3.tsv`, the per-cluster BLUEs from
`../phenotype_met_2026/blues_long.tsv`, and the VanRaden G matrix from
`../gs_feasibility_2026/G_matrix.rds`. Re-runs the agronomic-trait GWAS
on the C1 (East African) and C2 (West / Southern African) subsets
separately so that the between-cluster admixture LD - which inflates
the panel-wide LC GWAS - is removed.

## What this step does

For each (cluster in {C1, C2}, cycle in {SC, LC}, trait in 18-trait set):
- Subsets the genotype + phenotype to that cluster x cycle.
- Runs `rrBLUP::GWAS` (Endelman 2011) with the cluster's own G as the
  kinship K, plus 3 within-cluster PCs as additional covariates.
- Records per-marker -log10p, MAF, and the (cluster, cycle, trait, n) panel
  identifier.
- Aggregates per-panel summaries: max -log10p, marker counts above
  -log10p = 4 (suggestive) and above the Bonferroni threshold.

The second script (`03_manhattan_qq.R`) builds the canonical GWAS QC
panel: Manhattan grid for the top-9 panels by max -log10p with labelled
significant SNPs (marker ID, chr : pos in Mb, -log10p), QQ-plot grid
with lambda_GC stamped on each strip, and a lambda_GC summary jitter
plot.

## Why

The panel-wide LC GWAS in `../gwas_2026/` showed a pattern where the
same top markers reappear as the maximum hit across uncorrelated traits
within the same (cycle, n) combination - the classic structure-
confounding signature. The within-cluster scan asks: do those top hits
replicate within a *single* sub-population, where the between-cluster
admixture LD does not exist? If yes, the hits are biologically real
within that pool. If no, the hits were panel-wide LD artefacts that the
K + PC correction in `rrBLUP::GWAS` did not fully absorb.

Within-cluster GWAS is also the cleanest available power-corrected
read on the seed-weight-anchor traits (Hundred_SeedWgt_g and
Hundred_PodWgt_g), since the C2 SC subset (n = 162 - 165) is the largest
single-pool sample in the panel.

## Headline findings

- C2 SC (n = 162 - 165) is the cleanest within-pool GWAS substrate.
  Max -log10p across the 18 traits sits around 4.0; no trait reaches
  Bonferroni. This is interpretable: within a structurally homogeneous
  pool of about 165 lines, the power to detect single-SNP effects on
  agronomic traits is limited and most signals do not survive.
- C1 LC (n = 76 - 81) shows the same correlated-top-hit pattern as the
  panel-wide LC sweep - max -log10p is 11.3 - 11.6 across 9 of the 18
  traits, all driven by the same handful of markers. The Manhattan
  grid shows the labelled top markers (AX-176815025, AX-179038213 and
  similar) sitting at the same positions across uncorrelated traits
  (days to first peg, plant pod weight, plant seed weight). This is
  *not* 9 independent biological hits; it is the structure-confounding
  signature persisting *within* C1, almost certainly because C1 itself
  carries fine-scale Ugandan-East-African substructure that the
  cluster-blocked CV in Aim 2 sub-section 4 also flagged.
- lambda_GC values across all panels sit below 1 (0.22 - 0.31), which
  reflects `rrBLUP`'s K-corrected LRT shrinking the bulk null below the
  standard chi-squared expectation. The upper-tail spike on the QQ
  plots is what matters; the bulk null sitting below the diagonal is
  the LRT's K-correction, not selection or inflation.
- C1 SC and C2 LC are dropped (n < 30) - the panel design does not
  cross all (cluster, cycle) cells with sufficient phenotyping depth.

## Caveats

1. **The C1 LC panel (n = 76 - 81) is too small for single-trait GWAS.**
   The shared-top-marker pattern reflects rare-variant LD plus
   structure, not biology. The Manhattan grid documents this
   transparently; the message for downstream analyses is: trust the
   C2 SC GWAS as a within-pool benchmark, treat C1 LC hits as
   structure-confounded.
2. **PCs included = 3, not 5 as in the panel-wide scan.** Three PCs
   are adequate within a single sub-population (most between-cluster
   variance is removed by the cluster subsetting itself). Increasing
   to 5 over-corrects and shrinks real signal further.
3. **rrBLUP's GWAS returns -log10p from the K-corrected LRT, not from
   a chi-squared on the score statistic.** Converting back to p with
   p = 10^(-neglog10p) and then computing lambda_GC produces lambda
   < 1; this is a statistic-form artefact, not deflation. The QQ-plot
   diagonal interpretation is the appropriate read.
4. **The within-cluster G is built from the cluster's own genotypes,
   not from the panel-wide G subsetted.** This is the correct
   construction for a pool-specific GBLUP, but it does mean each
   within-cluster GWAS uses a slightly different relatedness model.
5. **C3 (Senegal-isolated, n = 111) is dropped from this scan** because
   only 0 - 1 C3 accessions are present in the SC trial and 0 in the
   LC trial. The Senegal pool is not phenotyped in the APGCORSET
   programme.

## Inputs

| Path                                                  | Source                                  |
|-------------------------------------------------------|-----------------------------------------|
| `../gs_feasibility_2026/G_matrix.rds`                 | VanRaden G + accession list             |
| `../../Aim1/reproducibility_2026/genotfinal.rds`              | QC-clean genotype matrix                 |
| `../gwas_2026/marker_map.tsv`                         | chr / pos per marker                    |
| `../../Aim1/structure_2026/Q_K3.tsv`                          | K = 3 cluster labels                    |
| `../phenotype_met_2026/blues_long.tsv`                | Per-trait BLUEs                          |
| `../gs_feasibility_2026/accession_bridge.tsv`         | (cycle, T-code) -> geno_name harmonisation |

## Outputs

| Path                                                       | Content                                                   |
|------------------------------------------------------------|-----------------------------------------------------------|
| `01_within_cluster_gwas.R`                                 | rrBLUP GWAS sweep across (cluster, cycle, trait)          |
| `02_figures.R`                                             | Original summary heatmap + sig-count bar (legacy)         |
| `03_manhattan_qq.R`                                        | Canonical Manhattan grid + QQ grid + lambda_GC jitter      |
| `within_cluster_gwas_all.tsv`                              | Per-marker GWAS table                                     |
| `within_cluster_suggestive_hits.tsv`                       | -log10p >= 4                                              |
| `within_cluster_per_trait_summary.tsv`                     | Per-panel max -log10p + sig counts                        |
| `within_cluster_lambda_gc.tsv`                             | Per-panel lambda_GC + max -log10p                          |
| `figures/fig_within_cluster_maxnlogp.{png,pdf}`            | Per-trait max -log10p heatmap (legacy)                    |
| `figures/fig_within_cluster_sig_counts.{png,pdf}`          | Per-cluster sig-count bar (legacy)                        |
| `figures/fig_within_cluster_manhattan_top9.{png,pdf}`      | 3 x 3 Manhattan with labelled top SNPs per panel           |
| `figures/fig_within_cluster_qq_grid.{png,pdf}`             | 3 x 3 QQ grid with lambda_GC stamped                       |
| `figures/fig_within_cluster_lambda_summary.{png,pdf}`      | lambda_GC jitter per (cluster, cycle)                      |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript within_cluster_gwas_2026/01_within_cluster_gwas.R   # ~6 min
Rscript within_cluster_gwas_2026/02_figures.R               # ~10 s
Rscript within_cluster_gwas_2026/03_manhattan_qq.R          # ~25 s
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`, `patchwork`, `ggrepel`.

## Key references

1. Endelman JB. 2011. Ridge regression and other kernels for genomic
   selection with R package rrBLUP. *Plant Genome* 4:250-255.
2. Yu J *et al.* 2006. A unified mixed-model method for association mapping
   that accounts for multiple levels of relatedness. *Nat Genet* 38:203-208.
3. Devlin B, Roeder K. 1999. Genomic control for association studies.
   *Biometrics* 55:997-1004.
4. Yang J *et al.* 2014. Advantages and pitfalls in the application of
   mixed-model association methods. *Nat Genet* 46:100-106.
5. Power C, Visscher PM. 2010. Population structure and quantitative-trait
   GWAS. *Nat Rev Genet* 11:459-463.

## within_cluster_gwas_all.tsv is not in this repository

The full per-marker result table (24 MB) is in the Zenodo archive for this study. It is written by the numbered script in this folder and read only by the Manhattan and QQ script beside it, so running this folder in order regenerates it.
