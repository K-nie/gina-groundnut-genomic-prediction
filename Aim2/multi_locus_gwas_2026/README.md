# Aim 2, sub-section 2 (multi-locus GWAS) - mrMLM cross-check on the seed-weight peaks

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 2 (trait mapping; see
`../../AIMS.md`). Sits between the single-locus GWAS (`../gwas_2026/`)
and the empirical-permutation step (`../power_perm_2026/`). Consumes the
SC + LC BLUEs from `../phenotype_met_2026/blues_long.tsv` and the
genotype matrix from `../../Aim1/reproducibility_2026/genotfinal.rds`.
Outputs feed the candidate-gene annotation step
(`../../Aim1/candidate_gene_annotation_2026/`) by reporting which of the
single-locus GWAS peaks survive a multi-locus mixed model.
Date: 2026-06-05

## What this step does

Re-runs the seed and pod weight GWAS using mrMLM-family multi-locus
mixed-linear models (FASTmrMLM logic re-implemented in R with stepwise
forward selection on the residual after K + PC correction). Reports the
peaks that pass an LOD = 3 threshold (equivalent to -log10(p) >= 3
after the multi-locus correction).

## Why

Single-locus GWAS scans one marker at a time conditional on K + PCs and
tends to inflate the test statistic when multiple causal variants sit
inside the same LD block (Wang et al. 2016, Tamba & Zhang 2018). The
multi-locus framework fits all candidate markers jointly, which (i)
strips the inflation from linked markers and (ii) lets a sub-threshold
single-locus hit re-emerge once another marker's effect is conditioned
out. The question for Dr. Danso's seed-weight selection is whether the
single-locus peaks on chromosome A01 (LC pod weight) and A03 (SC seed
weight) survive joint modelling.

## Headline findings

| Cycle | Trait              | Single-locus peak (-log10p) | Multi-locus n_loci | Multi-locus marker |
|-------|--------------------|----------------------------:|--------------------:|-------------------|
| SC    | Hundred_PodWgt_g   | 4.23 (A03, AX-147217820)    | 0                   | —                 |
| SC    | Hundred_SeedWgt_g  | 4.23 (A03, AX-147217820)    | 1                   | AX-147217820      |
| LC    | Hundred_PodWgt_g   | 4.73 (A01, AX-176823812)    | 1                   | AX-176823812      |
| LC    | Hundred_SeedWgt_g  | sub-threshold               | 0                   | —                 |

Two peaks pass the multi-locus filter; both are the named Aim 2 peaks
that anchor the candidate-gene annotation. The other two
(cycle, trait) combinations drop because the joint model treats the
single-locus signal as redundant with neighbouring linked markers or
with the kinship term.

## Caveats

1. **The implementation is an mrMLM-equivalent forward selection, not
   the official `mrMLM` package.** rJava install failures on macOS
   arm64 made the official package unusable; the R implementation here
   follows the same logic (FASTmrMLM step in Wen et al. 2018) but is
   slightly more conservative because it does not refit shrinkage at
   each step.
2. **The pre-screen uses single-locus p <= 1e-3 to nominate candidates
   for the joint fit.** Markers below the pre-screen never enter the
   multi-locus pool. Genuine small-effect markers in tight LD with the
   peak therefore cannot re-emerge here; they are recoverable from the
   permutation null in `../power_perm_2026/`.
3. **Only the four pod / seed weight (cycle, trait) combinations were
   tested.** Architecture (PHM_cm), phenology (DFF, DM), and shelling
   percentage are not re-scanned. The within-cluster GWAS
   (`../within_cluster_gwas_2026/`) covers those traits.

## Inputs

| Path                                                  | Source                       |
|-------------------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds`      | QC + audited genotype matrix |
| `../phenotype_met_2026/blues_long.tsv`                | Per-(cycle, trait) BLUEs     |
| `../gs_feasibility_2026/accession_bridge.tsv`         | Pheno/geno name harmonisation |
| `../../Aim1/structure_2026/Q_K3.tsv`                  | K = 3 sNMF Q matrix           |

## Outputs

| Path                                       | Content                                              |
|--------------------------------------------|------------------------------------------------------|
| `01_fastmrMLM.R`                           | Multi-locus mixed model + forward selection          |
| `02_figures.R`                             | Headline figures                                     |
| `multi_locus_summary.tsv`                  | Per (cycle, trait) hit count + named markers         |
| `figures/fig_multilocus_n_loci.{png,pdf}`  | Bar chart, multi-locus loci per trait                |
| `figures/fig_multilocus_on_manhattan.{png,pdf}` | Manhattan overlay - single vs multi-locus       |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim2/multi_locus_gwas_2026/01_fastmrMLM.R
Rscript Aim2/multi_locus_gwas_2026/02_figures.R
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`. Each (cycle, trait) fit
runs in about 90 s; total wall time approximately 6 minutes.

## Key references

1. Wang SB *et al.* 2016. Improving power and accuracy of GWAS through
   mrMLM. *Sci Rep* 6:19444.
2. Tamba CL, Zhang YM. 2018. A fast mrMLM algorithm. *bioRxiv* 341784.
3. Wen YJ *et al.* 2018. Methodological implementation of mixed linear
   models in multi-locus GWAS. *Brief Bioinform* 19:700-712.
4. Zhang YM *et al.* 2020. mrMLM v4.0: an R platform for multi-locus
   GWAS. *Genomics Proteomics Bioinformatics* 18:481-487.
5. Yu J *et al.* 2006. A unified mixed-model method for association
   mapping. *Nat Genet* 38:203-208.
