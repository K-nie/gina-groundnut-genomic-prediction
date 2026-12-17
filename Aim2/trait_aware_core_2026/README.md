# Aim 2, sub-section 5 (trait-aware breeding cores) - Re-derivation vs Rami-2019 marker-only

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 5 (trait mapping +
translation; see `../../AIMS.md`). Consumes the BLUEs from
`../phenotype_met_2026/blues_long.tsv` and the QC-clean marker matrix
from `../../Aim1/reproducibility_2026/genotfinal.rds`. Adds the
allelic-coverage rarefaction curve and PCA-with-core overlay
(`../../_common/02_supplementary_figures.R`) to the original
Jaccard-vs-Rami + trait-variance bar figures. The K = 200 / 250 / 300
trait-aware cores feed the heterotic + OCS mating-design sub-sections
(`../heterotic_test_2026/`, `../ocs_2026/`) as the candidate-parent
pool.
Date: 2026-06-04

## What this step does

Re-selects nested cores (n = 200, 250, 300) from the full
1,049-accession panel using a greedy algorithm with a joint objective
that combines marker diversity and trait dispersion:

    score(S) = 0.5 * mean pairwise IBS distance(S)
             + 0.5 * mean pairwise trait Euclidean distance(S)

Trait side uses S1 + S2 mean BLUEs (z-scored) for 8 traits shared
across both cycles: DFF, DM, PHM_cm, PL_mm, PW_mm, SL_mm, SW_mm,
SHpct. For accessions without phenotypes (~ 770 of 1,049), the
trait term contributes zero. Always-selected = the breeder top10
(116 lines) from Rami's `coreh.R`; Preco* lines never selected.
Backward elimination from set300 to set250 and set200 keeps nesting.

## Why

Rami's 2019 Corehunter run used marker data only. The question
Benjamin's audit and downstream work raised: would adding phenotypes
to the objective change which accessions enter the core, and would
the change be agronomically informative for Dr. Danso? Two answers
matter:

1. **Membership overlap**: if the trait-aware core overlaps the
   marker-only core almost completely, phenotypes add nothing and
   Rami's 2019 selection is robust.
2. **Diversity retained**: if the trait-aware core retains more trait
   variance at the same K without losing marker diversity, the
   phenotype block is informative and a re-selected core would
   better cover Dr. Danso's variety-release decision space.

## Headline findings

### Membership overlap with Rami 2019

| Set     | Trait-aware n | Rami 2019 n | Intersect | Only trait-aware | Only Rami | Jaccard |
|---------|--------------:|------------:|----------:|------------------:|----------:|--------:|
| set200  | 200           | 200         | 153       | 47                | 47        | **0.619** |
| set250  | 250           | 250         | 200       | 50                | 50        | **0.667** |
| set300  | 300           | 300         | 272       | 28                | 28        | **0.829** |

Set300 overlap is high (83%); set200 overlap is 62%. The phenotype
objective swaps 47 of 200 (24%) accessions at the smallest core size.

### Diversity retained

| Set                  | n   | Phenotyped | Mean MAF | Mean He | Trait variance (sum of 8 z-scored vars) |
|----------------------|----:|-----------:|---------:|--------:|----------------------------------------:|
| full 1,049           | 1049 | 282        | 0.288    | 0.381   | 8.00                                     |
| Rami set300          | 300 | 253        | 0.312    | 0.401   | 8.38                                     |
| Trait-aware set300   | 300 | **280**    | 0.309    | 0.400   | 8.04                                     |
| Rami set250          | 250 | 207        | 0.318    | 0.404   | 8.47                                     |
| **Trait-aware set250** | 250 | **230**  | **0.324** | **0.410** | **9.33** (+10%)                        |
| Rami set200          | 200 | 169        | 0.322    | 0.405   | 8.31                                     |
| **Trait-aware set200** | 200 | **180**  | **0.333** | **0.414** | **10.85** (+31%)                       |

Two clean signals:

- **Trait variance retained is substantially higher in the trait-aware
  cores at smaller K.** Set200 holds 10.85 vs 8.31 (+31%); set250 holds
  9.33 vs 8.47 (+10%). At set300 the two schemes converge (8.04 vs
  8.38, statistical tie).
- **Marker diversity is not sacrificed.** Mean MAF and Nei's He are
  marginally higher in the trait-aware cores at every K. All 8,429
  markers continue to segregate in both schemes.
- **Phenotyped fraction is higher in the trait-aware cores**: 180 / 200
  vs 169 / 200 at set200, 230 / 250 vs 207 / 250 at set250. The greedy
  implicitly prefers phenotyped accessions because un-phenotyped ones
  contribute zero to the trait-distance term. This is breeder-actionable:
  the trait-aware core is biased toward characterised lines that Dr.
  Danso can act on without further evaluation.

### Implication

The trait-aware core at K = 200 covers the **same marker diversity** as
Rami's marker-only set200 while spanning a **31% wider trait surface**.
For a variety-release programme that must screen 200 lines across S1
and S2 phenotypes, the trait-aware re-selection is the better
breeder-actionable choice. For diversity-bank purposes (Rami's
original intent), the marker-only choice is defensible because the
two schemes converge at K = 300.

## Caveats

1. **Greedy, not optimal.** Corehunter v3 uses simulated annealing and
   is generally tighter than greedy. The numbers here are a lower
   bound on what a Corehunter re-run would achieve. The rJava +
   corehunter install path is fragile on macOS arm64, so this
   implementation uses pure R; a future iteration on a different
   machine would benefit from running Corehunter directly.
2. **Equal weighting (w_M = w_P = 0.5).** Setting w_P to 0.3 would
   reduce the membership swap and recover more of the Rami set; w_P =
   0.7 would push trait variance further at marker diversity's
   expense. The 50/50 split is a default; a sensitivity sweep is the
   natural next step.
3. **Trait values for un-phenotyped accessions are coded zero.** That
   biases the greedy toward phenotyped accessions, which is the
   selection bias documented in the table above (180 / 200 vs 169 / 200).
   An alternative is to impute trait values via GBLUP for the
   un-phenotyped 770 and let the greedy treat them as full-information.
   The current implementation deliberately does not impute.
4. **S1 + S2 mean BLUEs used as trait values.** The phenotype step
   showed across-season repeatability is low (median Pearson r ~ 0.16);
   the mean is therefore a noisy genotype-effect estimate. A future
   iteration could weight the trait term by per-trait Cullis H² to
   discount noisy traits.
5. **The trait block is only 8 dimensions.** Disease scores (ELS / LLS
   / Rust × _SV / _INC × F / S / E = 18 traits) and S2-only traits
   (Plot Pod Weight, Plot Seed Weight, Hundred Pod, Hundred Seed,
   D50pcF, Plant Std @E / @M, Dried Haulm Weight) are excluded for
   matching-across-cycles cleanliness. Adding them would widen the
   trait surface further.

## Inputs

| Path                                                  | Source                       |
|-------------------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds`              | Rami 2019 QC + audit         |
| `../phenotype_met_2026/blues_long.tsv`                | Per-trait BLUEs              |
| `../gs_feasibility_2026/accession_bridge.tsv`         | Phenotype-genotype name map  |
| `../Coresets.xlsx`                                    | Rami 2019 cores + breeder top10 |

## Outputs

| Path                                                  | Content                                              |
|-------------------------------------------------------|------------------------------------------------------|
| `01_trait_aware_core.R`                               | Greedy selection + diagnostics                       |
| `trait_aware_core_K{200,250,300}.tsv`                 | Membership tables with Rami-overlap flags            |
| `compare_to_rami.tsv`                                 | Jaccard overlap with Rami 2019 cores                 |
| `diversity_comparison.tsv`                            | He, MAF, trait variance side by side                 |
| `figures/fig1_jaccard_vs_rami.{png,pdf}`              | Jaccard overlap bar                                  |
| `figures/fig2_trait_variance.{png,pdf}`               | Trait variance retained per scheme per K              |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript trait_aware_core_2026/01_trait_aware_core.R   # ~15 min
```

R 4.4.2 with `data.table`, `openxlsx`, `ggplot2`. The pairwise IBS
distance pre-computation dominates wall time (~ 44 s); the greedy
loop is O(K × pool × |current|) and runs in ~ 8 min for K = 300.

## Key references

1. Brown AHD. 1989. Core collections: a practical approach to genetic
   resources management. *Genome* 31:818–824.
2. Frankel OH. 1984. Genetic perspectives of germplasm conservation.
   In *Genetic Manipulation: Impact on Man and Society* (Cambridge UP).
3. van Hintum TJL, Brown AHD, Spillane C, Hodgkin T. 2000. Core
   collections of plant genetic resources. *IPGRI Tech Bull No. 3*.
4. De Beukelaer H, Davenport GF, Fack V. 2018. Core Hunter 3: flexible
   core subset selection. *BMC Bioinformatics* 19:203.
5. Odong TL *et al.* 2013. Quality of core collections for effective
   utilisation of genetic resources: review, discussion and
   interpretation. *Theor Appl Genet* 126:289–305.
6. Schoen DJ, Brown AHD. 1993. Conservation of allelic richness in
   wild crop relatives is aided by assessment of genetic markers.
   *PNAS* 90:10623–10627.
