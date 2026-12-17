# AMOVA and neighbour-joining tree of the GINA collection

Run on 2026-12-15.

## Question

The manuscript asserts that genomic prediction loses accuracy across the subspecies
boundary, and explains part of that loss by population structure. It had no statistic
putting a size on that structure. Two questions:

1. How is marker variance partitioned between the K = 3 clusters, between the breeding
   programmes nested inside them, and within programmes?
2. Does a distance-based tree recover the same three groups that sNMF assigns?

The answers feed manuscript §3.1, Supplementary Table S18 and Supplementary Figure S2,
and the structural argument in §4.2.

## Inputs

| File | What it holds |
|---|---|
| `../reproducibility_2026/genotfinal.rds` | 1,049 × 8,429 genotype matrix, coded 0/1/2 |
| `../structure_2026/Q_K3.tsv` | sNMF K = 3 ancestry coefficients per accession |
| `../structure_2026/pairwise_fst_distance.tsv` | Pairwise Hudson F_ST between clusters (computed earlier by `structure_2026/06_pop_tree_residuals.R`, not recomputed here) |

Cluster membership is the column of largest ancestry. The three columns are mapped to
the manuscript labels by cluster size — 293 → C1 (*hypogaea*), 645 → C2 (*fastigiata*),
111 → C3 (Precol) — and the script asserts that mapping succeeds rather than assuming
the column order. Programme is the accession-name prefix before the first `-` or `_`.

## Method

Genotypes are divided by 2 to put them on the allele-frequency scale, missing calls are
mean-imputed per marker, and the distance is the Euclidean distance between accessions.
AMOVA is `pegas::amova` with 999 permutations, seed 20261215.

Four models are fitted: clusters with programmes nested inside them, and clusters
alone, each for all 1,049 accessions and for the 938 accessions of C1 and C2 only. The
cluster-only models are a cross-check on the nested ones — the among-cluster share
should be close in both, and it is (57.1% against 55.7%; 58.3% against 57.6%).

## The coding fix that this script exists for

The first attempt (`01_amova_nj.R`) fitted `amova(d ~ clu/prg)` and returned **NaN** for
both upper variance components. The cause is the coding, not the data. Programme codes
recur across clusters — Ugandan accessions appear in both C1 and C2 — so `prg` is
crossed with `clu`, not nested within it, and pegas cannot form the nested sums of
squares. `02_amova_nested_fix.R` codes the lower factor as
`interaction(clu, prg, drop = TRUE)`, which makes each programme-within-cluster level
belong to exactly one cluster, the strict nesting a hierarchical model requires.

The script asserts `!anyNA(res$pct)` before writing, so a silent return to NaN cannot
reach the manuscript.

`01_amova_nj.R` is kept for the record. Its only usable output was the single-level
programme model (15.9% among programmes). **Do not read its nested rows.**

## The tree plotting fix

`01_amova_nj.R` drew the tree with ggtree and failed:
`<ggtree> object properties are invalid: @mapping must be <ggplot2::mapping>, not
S3<data.frame>`. ggtree 3.14.0 is incompatible with the installed ggplot2 4.0.3.
`02_` draws the tree with `ape::plot.phylo` in fan layout, ape's own reference routine
for a `phylo` object, which removes the dependency. The newick file from the first run
was unaffected and is rewritten identically.

The tree is rooted on an arbitrary *hypogaea* tip because the cultivated collection
holds no outgroup. The root position carries no evolutionary meaning, and the figure
legend says so.

## Reproduce

```
cd Aim1/amova_tree_20261215
Rscript 02_amova_nested_fix.R
```

Runtime about 20 minutes, almost all of it the 999 permutations over four models.

## Outputs

| File | Contents |
|---|---|
| `amova_results.tsv` | 10 rows. Model, source of variation, variance component, % of total, permutation p, n |
| `accession_cluster_programme.tsv` | 1,049 rows mapping accession to cluster and programme (written by `01_`) |
| `nj_tree_1049.nwk` | Neighbour-joining tree in newick |
| `figures/FigS2.pdf`, `figures/FigS2.png` | Supplementary Figure S2, 183 mm square, 600 dpi raster |
| `run_02.log`, `sessionInfo.txt` | Console output and package versions |

`amova_results.tsv` is reformatted into
`Manuscript/rewrite_20261126/supplementary/Supplementary_Table_S18.tsv`, where the
permutation p of 0 is reported as "< 0.001" — with 999 permutations the smallest
attainable value is 1/1000.

## Results

| Partition | All 1,049 | C1 + C2 only |
|---|---|---|
| Among clusters | 55.7% | 57.6% |
| Among programmes within clusters | 5.5% | 4.8% |
| Within programmes | 38.8% | 37.6% |

Both upper terms have p < 0.001. Pairwise F_ST is 0.58 (C1–C2), 0.69 (C1–C3) and
0.51 (C2–C3).

The subspecies split carries about ten times the variance of the programmes nested
inside it (55.7 / 5.5 = 10.2). This is the quantitative support for the manuscript's
claim that a model crossing the subspecies boundary moves further in marker space than
one crossing between breeding programmes. The neighbour-joining tree recovers the same
three groups independently of sNMF, with the Precol lines in a single clade.

## Caveat

Clusters here are sNMF assignments by largest ancestry, not independent populations.
Admixed accessions are assigned to one cluster regardless of how mixed they are, which
sharpens the among-cluster term. The AMOVA therefore describes how the collection
partitions under the labelling used throughout the paper, and is not an estimate of
divergence between biologically closed populations.

## Software

R 4.4.2 (2024-10-31), pegas 1.4, ape 5.8.1. Full output in `sessionInfo.txt`.
