# Our sNMF clusters vs the published Condé et al. (2023) groups

Author: Benjamin Narh-Madey · Run: 27 Nov 2026

## Question (analysis 9)
Does our population structure for the 1,049 GINA accessions match the groups Condé et al. (2023, *G3* 14: jkad244) published for the same material? Fonceka's comment 4 asked for any difference to be explained.

## Constraint
Condé et al. do not publish per-accession group assignments. Their only supplementary file (`jkad244_supplementary_data.zip`) is described as breeder-supplied variety information. The comparison is therefore against their written description of STRUCTURE K = 5:
1. hypogaea / Virginia
2. fastigiata Spanish
3. fastigiata Valencia
4. Precol lines from interspecific crosses
5. a closely related set of mostly ICRISAT lines from Mali, related to JL-24 (Spanish by DAPC)

An exact per-accession concordance (e.g. an adjusted Rand index) needs their assignment table from the corresponding author.

## Inputs and method
- `Aim1/structure_2026/Q_K5.tsv`: sNMF K = 5, best of 5 replicates (cross-entropy 0.325), seed 20260604. Argmax cluster per accession; admixed = max Q < 0.7.
- K = 3 clusters, country (`indiv_information.txt`), market type (300-set only, `Coresets.xlsx`), and name patterns (Preco, ICGV-IS, JL-24, 12CS).

## Results (`k5_cluster_profile.tsv`, `k5_by_country.tsv`)
| Our K = 5 cluster | n | Key composition | Corresponds to Condé group |
|---|---|---|---|
| k3 | 302 | 291 in K = 3 C1; market type 29 Virginia / 10 Spanish / 1 Valencia; Uganda 109, Gh1 36, Sn 35 | 1. hypogaea / Virginia |
| k5 | 470 | all K = 3 C2; 43 Spanish / 2 Virginia; spread over all programmes (Ng 93, Mz 73, Tg 68, Ug 57) | 2. Spanish |
| k1 | 86 | K = 3 C2; 4 Valencia / 2 Spanish; Uganda 31, Malawi 17, Zambia 12 | 3. Valencia (Condé: Valencia mostly from East and Southern programmes) |
| k4 | 113 | 111 Precol + 2 others; all K = 3 C3; Senegal 111 | 4. Precol |
| k2 | 78 | K = 3 C2; 48 ICGV-IS lines; Mali 48 | 5. ICRISAT lines from Mali |

- **Each of our K = 5 clusters matches one of Condé's K = 5 groups by its defining composition.** Our K = 3 is the coarser view of the same structure: C1 = their hypogaea group; C2 = their Spanish + Valencia + Mali ICRISAT groups; C3 = their Precol group.
- **Admixture is concentrated in the large Spanish cluster.** 270 of 470 lines have max Q < 0.7, in line with Condé's report that most DAPC-unassigned lines were admixed.
- **Market-type labels exist for only the 300-set** (and are missing for many of those). The Valencia call for k1 rests on 4 of 6 typed lines and on its East/Southern African country make-up.

## Reproduce
```sh
Rscript Aim1/structure_vs_conde_20261127/01_k5_vs_conde_groups.R
```
