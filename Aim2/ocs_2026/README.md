# Aim 2, sub-section 5 (OCS + cross usefulness) - Optimal contribution selection on the panel

Author: Benjamin Narh-Madey
Date: 2026-06-08

Position in the project: Aim 2 sub-section 5 (2025-cycle mating design;
see `../AIMS.md`). Consumes the K = 3 cluster labels from Aim 1
(`../../Aim1/structure_2026/Q_K3.tsv`), the VanRaden G matrix from
`../gs_feasibility_2026/G_matrix.rds`, the S2 seed-weight BLUEs from
`../phenotype_met_2026/blues_long.tsv`, and the predicted cross-progeny
variances from `../heterotic_test_2026/predicted_progeny_variance.tsv`.
The OCS contribution recommendations + the Schnell / Allier usefulness
ranking are the breeder-facing endpoint of the paper.

## What this step does

1. Solves the Meuwissen 1997 OCS problem on the C1 + C2 phenotyped
   candidate pool (n = 272):
       maximise c' g
       subject to (1/2) c' G c <= Delta_F
                  sum(c) = 1
                  c_i >= 0
   via Lagrangian relaxation with a dense lambda sweep using
   `quadprog::solve.QP`. Each lambda traces one point on the
   gain-vs-inbreeding Pareto frontier (Akdemir-Sanchez 2016 style).
2. Selects representative operating points at Delta_F = 0.45, 0.30,
   0.20, 0.10, 0.05 by matching realised inbreeding to those targets.
3. Computes the Schnell 1982 / Bonk 2016 / Allier 2019 usefulness
   criterion U = midparent + i * sigma_ms with i = 1.755 (top 10 %
   selection intensity), using the cross-progeny SD predicted in
   `../heterotic_test_2026/`.

## Why

OCS is the recommendation step that turns the genomic-prediction +
heterotic-test results into actionable 2025-season mating decisions.
Without an inbreeding-cap-aware contribution allocation, breeders default
to the top-k-GEBV strategy, which concentrates contribution on a few
related parents and drives Delta_F upward across cycles. OCS produces an
explicit Pareto frontier between gain and inbreeding rate so Dr. Danso
can choose an operating point that respects the programme's long-run
diversity needs while extracting near-maximal genetic gain.

Cross-usefulness extends the ranking from per-parent contribution to
per-cross choice: two parents that share favourable alleles produce a
narrow progeny distribution (low sigma_ms), while complementary parents
(typically C1 x C2 heterotic crosses) produce a wide distribution
(high sigma_ms). Usefulness U = midparent + i * sigma_ms captures both,
selecting crosses whose top-10 % progeny tail is expected to outperform.

## Headline findings

- Pareto frontier (80 operating points across lambda = 1e-2 to 1e4)
  is dense and smooth. At Delta_F = 0.50 the OCS picks 7 contributing
  parents and gain = 5.85; at Delta_F = 0.05 it picks 17 parents and
  gain = 4.31. Each unit of relaxed inbreeding cap returns roughly
  +0.4 gain unit.
- The working recommendation is Delta_F = 0.10 (7 contributing parents,
  gain = 4.85), which sits at the curvature elbow of the Pareto.
- Top contributor at every Delta_F target is *Sn-12_Sen-Turquie2* (C1,
  GEBV = 7.20). Three other Senegalese / Ugandan C1 lines and three
  C2 lines (Zambian, Togolese, Mozambican) round out the seven-parent
  recommendation.
- Cluster contribution share across the sweep moves from ~ 65 % C1 at
  Delta_F = 0.50 down to ~ 38 % C1 at Delta_F = 0.05 - tighter
  inbreeding caps draw more parents in from C2 (the larger pool).
- The Schnell / Allier usefulness ranking puts 11 of the top 12 crosses
  in the C1 x C2 (heterotic) bracket, with *Sn-12_Sen-Turquie2* present
  as one parent in 9 of them. The C1 x C1 and C2 x C2 brackets sit
  below the Pareto front of the (midparent, sigma_ms) plane.

## Caveats

1. **The G matrix used here is built from the gs_feasibility 272-line
   pool** (the C1 + C2 phenotyped subset). Extending OCS to the full
   1,049-line panel needs a full-panel G + GEBV (predicted, not BLUE)
   from a Bayesian alphabet model. The current OCS therefore
   recommends among phenotyped candidates only.
2. **Sigma_ms in the usefulness criterion is the predicted Mendelian-
   sampling SD under random mating from the heterotic test.** If the
   actual mating design moves toward selfing or biparental crosses with
   strong linkage, the realised sigma will differ. The current value
   should be read as a rank-order signal, not an absolute prediction.
3. **The GEBV index used is the standardised sum of the two seed-weight
   BLUEs** (Hundred_SeedWgt_g + Hundred_PodWgt_g, both z-scored per
   environment). A multi-trait index that weights for shelling %,
   maturity, and disease tolerance would shift the contribution
   ranking; the current ranking optimises seed-weight gain only.
4. **The 7-parent operating points cluster around lambda = 1 to 10.**
   Below lambda = 0.1 the OCS collapses to single-parent allocation
   (gain dominates); above lambda = 1000 it approaches uniform
   contribution (the minimum-coancestry point). The Pareto density
   between those extremes is what makes the frontier informative.
5. **The cross-usefulness scatter shows zero C1 x C1 crosses above
   sigma_ms = 1.5.** That is a real biological signal (C1 is the
   smaller, less diverse pool) but it means the top-12 usefulness
   list is dominated by C1 x C2 crosses by construction. A constraint
   that forced one of the top picks to be C1 x C1 (for pool
   maintenance) would change the table.

## Inputs

| Path                                                | Source                                       |
|-----------------------------------------------------|----------------------------------------------|
| `../gs_feasibility_2026/G_matrix.rds`               | VanRaden G + accession list                   |
| `../phenotype_met_2026/blues_long.tsv`              | S2 seed-weight BLUEs per (cycle, T-code)      |
| `../gs_feasibility_2026/accession_bridge.tsv`       | (cycle, T-code) -> geno_name harmonisation    |
| `../../Aim1/structure_2026/Q_K3.tsv`                        | K = 3 cluster labels                         |
| `../heterotic_test_2026/predicted_progeny_variance.tsv` | Predicted cross sigma_ms per parent pair  |

## Outputs

| Path                                              | Content                                                       |
|---------------------------------------------------|---------------------------------------------------------------|
| `01_ocs_optimization.R`                           | OCS solver (quadprog + dense lambda sweep, 80 operating pts)  |
| `02_ocs_figures.R`                                | Pareto frontier, contribution rank, cluster shares, cross matrix |
| `03_usefulness_scatter.R`                         | Schnell / Allier usefulness scatter + top-12 table             |
| `ocs_frontier.tsv`                                | 80-point Pareto (lambda, inbreeding, gain, n_contributing)    |
| `ocs_contributions_DeltaF_{0.050,0.100,0.200,0.300,0.450}.tsv` | Per-parent contribution at each labelled Delta_F  |
| `ocs_sweep.rds`                                   | Full N x lambda contribution matrix + metadata                |
| `cross_usefulness_table.tsv`                      | (parent1, parent2, midparent_gebv, sigma_ms, U) for all candidate crosses |
| `top12_usefulness_crosses.tsv`                    | Top 12 crosses by usefulness with cluster_pair                 |
| `figures/fig_ocs_pareto_frontier.{png,pdf}`        | Gain vs Delta_F with labelled operating points                |
| `figures/fig_ocs_contribution_rank.{png,pdf}`      | Bar chart per Delta_F, parents sorted by contribution         |
| `figures/fig_ocs_cluster_shares.{png,pdf}`         | Area chart of cluster contribution share across the sweep     |
| `figures/fig_ocs_top_crosses.{png,pdf}`            | Cross-frequency matrix heatmap at Delta_F = 0.10              |
| `figures/fig_ocs_usefulness_scatter.{png,pdf}`     | Usefulness scatter with top-12 labelled                       |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript ocs_2026/01_ocs_optimization.R       # ~30 s
Rscript ocs_2026/02_ocs_figures.R            # ~10 s
Rscript ocs_2026/03_usefulness_scatter.R     # ~5 s
```

R 4.4.2 with `data.table`, `quadprog`, `ggplot2`, `patchwork`, `ggrepel`,
`scales`. Random seed 20260608 fixed for figure jitter / repel positions.

## Key references

1. Meuwissen THE. 1997. Maximising genetic response in breeding schemes
   of dairy cattle with constraints on variance of response.
   *J Anim Sci* 75:934-940.
2. Woolliams JA *et al.* 2015. Genetic contributions and their applications.
   *J Anim Breed Genet* 132:89-99.
3. Akdemir D, Sanchez-Moreno JI. 2016. Efficient breeding by genomic
   mating. *Front Genet* 7:210.
4. Schnell FW. 1982. A synoptic study of the methods and categories of
   plant breeding. *Z Pflanzenzuchtung* 89:1-18.
5. Bonk S *et al.* 2016. Mendelian sampling variability in genomic
   selection. *Genetics* 202:1217-1231.
6. Allier A *et al.* 2019. Usefulness criterion and post-selection
   parental contributions in multi-parental crosses. *G3* 9:1469-1479.
7. Lehermeier C, Teyssèdre S, Schön C-C. 2017. Genetic gain increases
   by applying the usefulness criterion with improved variance prediction
   in selection of crosses from a biparental wheat population.
   *Genetics* 207:1651-1661.
