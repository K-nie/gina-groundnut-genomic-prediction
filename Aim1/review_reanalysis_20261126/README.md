# Audit-triggered re-analyses (2026-11-26)

Author: Benjamin Narh-Madey

## Why

The November 2026 audit of the GINA manuscript found five places where the October draft's numbers could not be traced to a correct analysis. `01_review_reanalysis.R` recomputes each one from the archived inputs:

1. **PCA.** Variance explained, and which K = 3 cluster each PC separates. The draft had the PC1 and PC2 roles reversed.
2. **Market types.** Market-type composition of the K = 3 clusters, re-estimated after removing the Precol interspecific lines.
3. **Climate RDA.** Partial RDA of genotype on climate, conditioned on K = 3 ancestry, on all 1,049 accessions, with the country as the unit of replication.
4. **Heritability.** A first correction to the Cullis H² formula. It is **superseded** by the exact Cullis H² in `Aim2/phenotype_twostage_20261126`. Do not cite the values from this folder.
5. **LOCO CIs.** 95% intervals for the old leave-one-cluster-out (LOCO) accuracies.

## Inputs

- `Aim1/reproducibility_2026/genotfinal.rds`: 1,049 accessions × 8,429 SNPs, coded 0/1/2.
- `Aim1/structure_2026/Q_K3.tsv`: sNMF K = 3 ancestry. `Aim1/structure_2026_no_interspecific/Q_K3.tsv`: K = 3 without Precol.
- `indiv_information.txt`: country code per accession (the `Country` column).
- `Coresets.xlsx`, sheet `Coresets`: market type for the 300-accession set.
- `Aim2/phenotype_met_2026/heritability_cullis.tsv`: the old H² (item 4).
- `Aim2/gs_feasibility_2026/loco_cv_results.tsv`: the old LOCO accuracies (item 5).

## Command

```bash
cd "Aim1/review_reanalysis_20261126"
Rscript 01_review_reanalysis.R > run.log 2>&1    # ~3.5 h, almost all of it the 999-permutation RDA loop
```

Seed 20261126. R 4.4.2 with data.table 1.18.2.1, vegan 2.7.3 and openxlsx (`sessionInfo.txt`). Missing genotypes are mean-imputed and monomorphic columns dropped before PCA and RDA.

The first run failed on a data.table scoping bug: a vector named `country` was masked by the column `country` inside `clim[...]`. The vector was renamed `acc_country`, and the re-run completed with exit code 0.

## Results

**(1) PCA** (`pca_variance_explained.tsv`, `pca_cluster_means.tsv`; markers centred and scaled).

- PC1 explains 36.09% of the variance, PC2 8.07% and PC3 6.22%.
- PC1 separates C1 (hypogaea, mean score −82.2) from C2 (fastigiata, +34.6). C3 (Precol) sits between them at +15.9.
- PC2 isolates C3 (Precol, +63.6) from C1 (−2.7) and C2 (−9.7).
- So the subspecies split is the main axis, and Precol forms the second axis. The draft stated the reverse.

**(2) Market type without the Precol lines** (`noC3_K3_by_markettype_300set.tsv`). The counts are raw passport labels. The blank-label rows are accessions with no recorded market type: 60, 48 and 83 in clusters 1–3.

| Market type (non-blank) | k1 | k2 | k3 |
|---|---|---|---|
| Virginia | 28 | 2 | 2 |
| Spanish | 11 | 16 | 34 |
| Valencia | 1 | 4 | 0 |
| Confectionery / oil (all spellings) | 9 | 0 | 2 |

Without Precol, K = 3 splits Virginia from Spanish, and Spanish types fall into two clusters (k2, k3). Most accessions in the 300-set have no market label, so this table is descriptive only.

**(3) Partial RDA, climate | ancestry** (`rda_all1049_country_permutation.tsv`, `rda_all1049_marginal.tsv`).

- **Design.** The response is a random subset of 2,000 SNPs (all 1,049 accessions). There are three explanatory variables (rainfall, mean temperature and latitude, each standardised), conditioned on the K = 3 Q matrix.
- **Variance explained.** Climate explains 1.79% of the genotypic variance after ancestry.
- **Accession-level test.** The naive permutation (vegan `anova`, 999 permutations) gives F = 12.13, p = 0.001.
- **Country-level test.** Climate takes only nine distinct values, one per country. So the correct test permutes the nine country climate rows among countries, with 999 draws. This gives **p = 0.13**.
- **Reading.** The naive p-value treats 1,049 accessions as independent replicates of nine climates, which is pseudoreplication. At the correct unit there is no evidence for a climate effect beyond ancestry.
- **Use in the paper.** One-line null result in the Supplement.
- **Earlier run.** It used 811 accessions because a name-prefix parser dropped all 238 Ghanaian and Malian accessions. Here, country comes from `indiv_information.txt` and no accession is missing (`country NA: 0` in `run.log`).

**(4) Corrected H²: superseded.** The earlier code divided by 2σ²g where the correct formula uses σ²g, which amounts to H²old = (1 + H²true)/2. The correction applied here, H² = 2·H²old − 1, gives median H² of 0.88 (SC) and 0.72 (LC) over 24 trial × trait combinations each (range 0.26–0.98). The exact Cullis H², computed from the inverse of the MME coefficient matrix in `Aim2/phenotype_twostage_20261126`, replaces these values.

**(5) Old LOCO accuracies with Fisher-z 95% CIs** (`loco_accuracy_ci.tsv`).

| Cycle | Trait | Held-out cluster | n_train / n_test | r (95% CI) |
|---|---|---|---|---|
| LC | 100-pod weight | C1 | 21 / 77 | −0.20 (−0.40 to 0.03) |
| LC | 100-pod weight | C2 | 77 / 21 | −0.21 (−0.59 to 0.24) |
| LC | 100-seed weight | C1 | 21 / 77 | 0.00 (−0.22 to 0.22) |
| LC | 100-seed weight | C2 | 77 / 21 | 0.09 (−0.36 to 0.50) |
| SC | 100-pod weight | C1 | 166 / 16 | 0.55 (0.08 to 0.82) |
| SC | 100-seed weight | C1 | 166 / 16 | 0.44 (−0.07 to 0.77) |

The old LOCO design confounds training size with subspecies (21 vs 166 training lines). It also ran on the pre-correction bridge, and its CIs are wide. The paired, size-matched design in `Aim2/gs_structure_aware_20261126` replaces it. These values are kept only to document why the old LOCO headline was dropped.

## Caveats

- **Climate values.** The country climate rows are single national values typed into the script: annual rainfall (mm), mean temperature (°C) and absolute latitude (°; the sign is dropped for southern-hemisphere Malawi, Mozambique and Zambia). Their source is not recorded in the archive, so they must be re-sourced and cited before any climate number appears in print. With only nine countries, the RDA has very little power whatever values are used.
- **SNP subset.** The RDA uses 2,000 randomly chosen SNPs to keep the 999 country-level refits tractable.
