# Aim 1, sub-section 5 (Senegal demographic history) - Cluster 3 N_e and admixture test

Author: Benjamin Narh-Madey
Date: 2026-06-07

Position in the project: closing sub-section of Aim 1 (population
genomics of the panel; see `../AIMS.md`). Consumes the K = 3 cluster
labels from `../structure_2026/Q_K3.tsv`, the per-cluster LD decay table
from `../ld_decay_2026/per_chr_decay_within_vs_global.tsv`, and the
genotype matrix from `../reproducibility_2026/genotfinal.rds`. Closes the
biological story by asking: does the Senegal-isolated lineage (C3,
n = 111, all Senegalese) carry a coalescent signature consistent with
the closed-pool ISRA Senegal breeding programme documented in the
peanut-breeding literature?

## What this step does

1. Effective population size N_e from LD decay (Sved 1971; Hayes et al.
   2003):
       E[r^2] = 1 / (1 + 4 N_e c) + 1 / n
   so N_e = ( 1 / (r^2 - 1/n) - 1 ) / (4c)
   where c is genetic distance in Morgans and 1/n is the sample-size
   correction. Recent generations are estimated from short-distance LD;
   ancient generations from long-distance LD. Recombination rate
   assumed 1 cM / Mb (Bertioli et al. 2019 reports overall genome
   length 2.8 Gb with about 1900 cM total).
2. The f3 statistic (Patterson et al. 2012) tests whether a target
   cluster is a recent admixture of two source clusters:
       f3(C3; C1, C2) = E[(p_C3 - p_C1)(p_C3 - p_C2)]
   A negative f3 indicates admixture; a positive f3 indicates the
   target is *not* admixed from the two sources.
3. Weighted block-jackknife on the f3 statistic for its standard error
   and Z (`01b_f3_block_jackknife.R`). Markers are ordered by
   chromosome then physical position and split into 100 contiguous
   blocks; each block is dropped in turn and f3 recomputed on the
   remainder, then combined with the Busing et al. (1999) delete-m
   weighted-jackknife formula. This is the SE of record. The
   per-marker bootstrap in `01_c3_demography.R` (B = 1000) is retained
   only for provenance: resampling single SNPs treats linked markers as
   independent and collapses the SE (bootstrap SE = 0.0016, Z = 59.6),
   which is why f3/f4 statistics are standardly assessed by block
   jackknife, not marker bootstrap (Patterson et al. 2012).

## Why

The structure step (`../structure_2026/`) showed that all 111 C3
accessions are Senegalese and that no other country contributes to C3.
That is consistent with what the literature reports for the ISRA
Senegal programme: a closed gene pool with limited material exchange,
heavily based on a small founder set (Fleur 11, 73-33, 55-437 and
crosses thereof). The structure result is descriptive; this aim tests
whether the *molecular* signature - small effective population size in
recent generations, no admixture footprint from the East African (C1)
or West / Southern African (C2) pools - matches the historical record.
A positive answer turns "C3 is Senegalese" (descriptive) into "C3 is a
closed and bottlenecked breeding pool" (mechanistic).

## Headline findings

| Cluster | Recent N_e (median, generations < 1000) | Ancient N_e (generations > 500) | n bins |
|---------|----------------------------------------:|--------------------------------:|-------:|
| C1      | 99                                      | 356                             | 6      |
| C2      | 149                                     | 671                             | 6      |
| **C3**  | **39**                                  | **283**                         | 6      |

- C3 sits at the smallest recent N_e (39 vs C1's 99 and C2's 149) -
  consistent with the Senegal-closed-pool history.
- The ancient (long-distance LD) N_e ranks the same way (C3 < C1 < C2),
  so the bottleneck is consistent across time horizons.
- f3 statistics:

  | Test               | f3 value | Block-jackknife SE | Z      | Interpretation                    |
  |--------------------|---------:|-------------------:|-------:|-----------------------------------|
  | f3(C3; C1, C2)     | +0.094   | 0.0046             | 20.3   | C3 *not* admixed from C1 + C2     |
  | f3(C1; C2, C3)     | +0.265   |                    |        | C1 *not* admixed from C2 + C3     |
  | f3(C2; C1, C3)     | +0.070   |                    |        | C2 *not* admixed from C1 + C3     |

  SE and Z are the 100-block weighted jackknife on f3(C3; C1, C2) from
  `01b_f3_block_jackknife.R` (`f3_jackknife.tsv`). SE scales with block
  count (0.0056 at 50 blocks, 0.0046 at 100, 0.0038 at 200); 100 blocks
  is the design of record. The point estimate is decisively positive
  under any block count, so the "C3 is not a C1 x C2 admixture"
  conclusion does not depend on the SE choice.

- All three f3 statistics are positive, so no cluster shows a classical
  admixture signature against the other two. The K = 3 split is not a
  recent admixture artefact: each cluster is its own ancestry.
- Combined with the structure result (C3 country-of-origin = Senegal,
  exclusively) and the selection-scan result (C3 has the lowest
  per-marker pi - see `../selection_scans_2026/fig_pi_density_per_cluster`),
  the demographic-history evidence supports the literature-documented
  ISRA-closed-pool interpretation.

## Caveats

1. **Recombination rate is assumed 1 cM/Mb genome-wide.** Bertioli et
   al. 2019 reports overall ~ 0.7 cM/Mb but with strong heterochromatic
   suppression near centromeres. The N_e estimate is therefore an
   order-of-magnitude reading, not a precise number. The cluster
   *ranking* is robust to this assumption because the same scaling is
   applied to all three clusters.
2. **r^2 from genotype dosage is biased downward by a factor of
   approximately (1 - 1/2n) for n diploid individuals.** The Hayes
   correction is applied (subtract 1/n from r^2), but for the small C3
   pool (n = 111) the residual bias is non-negligible. The numerical
   N_e values are best read as relative comparisons across clusters.
3. **C3 has only 111 accessions vs C1's 293 and C2's 645.** The
   smaller sample inflates the sampling component of r^2 in C3, which
   pushes the N_e estimate downward independently of the true Senegal
   bottleneck. The Hayes correction handles this partially, but the
   raw r^2 difference is still partly sample-size-driven. The lowest
   ancient N_e (283 vs C1's 356 and C2's 671) suggests a genuine
   long-term smaller population in C3, but the recent / ancient gap
   should not be over-quantified.
4. **The f3 statistic uses sample allele frequencies, not the
   expected-allele-frequency form used in the original Patterson 2012
   construction.** For three clusters of similar size with strong
   F<sub>ST</sub>, the difference is negligible; for very small clusters
   (n < 50) it can matter. Our C3 (n = 111) is large enough that this
   is not a leading concern.
5. **The closed-pool interpretation is a historical hypothesis, not a
   molecular one.** The molecular result is: C3 has lower recent N_e
   than C1 / C2 and is not admixed from them. The mechanistic
   attribution (ISRA breeding programme, Fleur 11 founder cohort) is
   based on the literature reading. A future iteration could
   cross-reference C3 accessions against the ISRA pedigree files if
   they become available through Peanutbase or ICRISAT.

## Inputs

| Path                                                                | Source                            |
|---------------------------------------------------------------------|-----------------------------------|
| `../reproducibility_2026/genotfinal.rds`                            | QC-clean 1,049 x 8,429 matrix     |
| `../structure_2026/Q_K3.tsv`                                        | K = 3 sNMF Q matrix               |
| `../../Aim2/gwas_2026/marker_map.tsv`                                       | chr / pos per marker              |
| `../ld_decay_2026/per_chr_decay_within_vs_global.tsv`               | Per-cluster LD decay summary      |

## Outputs

| Path                                  | Content                                                       |
|---------------------------------------|---------------------------------------------------------------|
| `01_c3_demography.R`                  | N_e + f3 point estimates + marker bootstrap (provenance only)  |
| `01b_f3_block_jackknife.R`            | 100-block weighted jackknife SE for f3(C3; C1, C2)             |
| `02_figures.R`                        | Ne_over_time + f3 + Ne_per_epoch figures                       |
| `Ne_per_distance_bin.tsv`             | Per-cluster N_e at each log-spaced distance bin               |
| `Ne_headline.tsv`                     | Per-cluster median N_e recent + ancient + n_bins              |
| `f3_statistics.tsv`                   | All three f3 tests + interpretation column                    |
| `figures/fig_Ne_over_time.{png,pdf}`  | Per-cluster N_e vs generations BP (log-log)                   |
| `figures/fig_Ne_per_epoch.{png,pdf}`  | Per-cluster N_e by epoch bin                                  |
| `figures/fig_f3_statistic.{png,pdf}`  | f3 values with bootstrap SE                                   |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript c3_demography_2026/01_c3_demography.R    # ~3 min
Rscript c3_demography_2026/02_figures.R          # ~10 s
```

R 4.4.2 with `data.table`, `ggplot2`. Random seed 20260604 fixed for
the bootstrap of f3.

## Key references

1. Sved JA. 1971. Linkage disequilibrium and homozygosity of chromosome
   segments in finite populations. *Theor Popul Biol* 2:125-141.
2. Hayes BJ, Visscher PM, McPartlan HC, Goddard ME. 2003. Novel multilocus
   measure of linkage disequilibrium. *Genome Res* 13:635-643.
3. Patterson N *et al.* 2012. Ancient admixture in human history.
   *Genetics* 192:1065-1093.
4. Bertioli DJ *et al.* 2019. The genome sequence of segmental
   allotetraploid peanut *Arachis hypogaea*. *Nat Genet* 51:877-884.
5. Pandey MK *et al.* 2020. Translational genomics for achieving higher
   genetic gains in groundnut. *Theor Appl Genet* 133:1679-1702.
6. Sved JA, Cameron EC, Gilchrist AS. 2013. Estimating effective
   population size from linkage disequilibrium between unlinked loci.
   *PLoS One* 8:e69078.
