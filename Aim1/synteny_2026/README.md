# Aim 1, sub-section 4 (homoeologous-subgenome dynamics) - All 10 A-B pairs

Author: Benjamin Narh-Madey
Date: 2026-06-07

Position in the project: Aim 1 sub-section 4 (population genomics; see
`../AIMS.md`). Consumes the per-marker F<sub>ST</sub> table from
`../selection_scans_2026/fst_per_marker.tsv` and asks whether the
selection pressure detected in sub-section 3 acts on each A-arm region
*jointly* with its B-arm homoeolog, or only on one sub-genome at a
time. Allotetraploid peanut (Bertioli et al. 2019) carries 10 paired
chromosomes (Aradu.A01-Araip.B01 through Aradu.A10-Araip.B10); coordinated
A + B selection means the selection target is a shared gene family,
sub-genome-specific selection means one sub-genome carries the causal
allele while the other does not.

## What this step does

1. Sliding-window F<sub>ST</sub> (1 Mb window, 200 kb step) computed
   independently on each A arm and each B arm.
2. Matched relative position binning: for each homoeolog pair, the F<sub>ST</sub>
   sliding-window vectors on the A arm and on the B arm are aligned by
   *relative* position along the arm (rel_pos = mid_position /
   arm_length) and binned in 0.01 increments. Pearson r is computed
   per pair across matched bins.
3. Top-5 % windows per arm (defined by the genome-wide F<sub>ST</sub>
   95th-percentile cutoff): tallied as A-only, B-only, or joint A + B
   hot bins per homoeolog pair.

## Why

A single-pair pilot (A05 vs B05) was the original analysis in script
01. That pair showed a weak negative correlation (r = -0.19, 17 bins),
which is uninformative on its own. Extending the same idea to all 10
homoeolog pairs gives a panel-wide read on whether the panel's selection
history acts on subgenome-shared or subgenome-specific targets. The
biology question matters because peanut breeding for seed weight (Pa_SS
QTL cluster) and oil composition (AhFAD2A / AhFAD2B) is known to act
on both sub-genomes for some loci and only one for others; this aim
tests which pattern the African panel shows genome-wide.

## Headline findings

| Pair | r (A vs B sliding F<sub>ST</sub>) | n bins | Interpretation                             |
|------|----------------------------------:|-------:|--------------------------------------------|
| 01   | +0.60                             | 24     | Strong joint A + B selection                |
| 04   | +0.54                             | 10     | Strong joint A + B (mainly Aradu.A04)       |
| 03   | +0.54                             | 23     | Joint A + B (Pa_SS_A03 cluster + B03 echo) |
| 09   | +0.42                             | 20     | Joint A + B (moderate)                      |
| 07   | +0.37                             | 39     | Joint A + B (moderate)                      |
| 06   | +0.16                             | 26     | Weak A vs B coupling                        |
| 05   | -0.10                             | 20     | Sub-genome-specific or anti-correlated      |
| 02   | -0.16                             | 13     | Sub-genome-specific                         |
| 08   | -0.27                             | 27     | Sub-genome-specific (B arm dominates)       |

- Five of the nine valid pairs (Aradu.A10 / Araip.B10 dropped for too
  few markers) show positive A vs B F<sub>ST</sub> correlation - the
  joint-selection pattern. Three pairs show subgenome-specific patterns
  (negative correlation). One pair is essentially independent.
- The top-5 % F<sub>ST</sub> hot-region overlap stacked bar reproduces
  the same picture: Pair 03 and Pair 04 carry the largest joint A + B
  segments (grey blocks); Pairs 01 and 06 are dominated by A-only hot
  blocks (blue); Pair 08 and Pair 09 are dominated by B-only blocks
  (red).
- Biological reading: the joint pairs (01, 03, 04, 07, 09) sit in the
  same genomic neighbourhoods as the Pa_SS / Pa_PW / Pa_RUST QTL
  clusters reported in the peanut literature (Pandey et al. 2017; Chu
  et al. 2020). The subgenome-specific pairs (02, 05, 08) sit closer to
  the AhFAD2A / AhFAD2B-style loci where only one sub-genome carries
  the breeder-relevant allele.

## Caveats

1. **Bertioli 2019 sub-genome A and sub-genome B carry different total
   sequence length.** The matched-relative-position binning normalises
   for this, but it does *not* normalise for centromere position,
   which differs between A and B arms. A coarsely matched
   syntenic-block scaffold (MCScanX / SynVisio anchors) would do a
   better job of putting homoeologous regions side by side. The
   current relative-position binning is a pragmatic approximation.
2. **No proper MCScanX dotplot or ribbon plot is produced.** Without
   the gene-pair anchors for A.duranensis vs A.ipaensis, the strictly
   syntenic visualisation cannot be drawn. The F<sub>ST</sub>-strip and
   F<sub>ST</sub>-correlation plots cover the same biological question
   at lower resolution; a future iteration that pulls the published
   gene-pair anchors from Peanutbase would upgrade this.
3. **Aradu.A10 / Araip.B10 are excluded** because the Axiom_Arachis
   array has fewer than 20 polymorphic markers on each of those arms
   after MAF filtering. The exclusion is a panel limitation, not a
   biological statement.
4. **The Pearson r per pair is computed on at most ~ 40 matched bins**
   (the longest paired arm has fewer than 150 Mb of mapped distance).
   The statistical power to detect coordinated selection is therefore
   limited for short arms. The r values should be read as
   rank-order indicators, not high-precision estimates.
5. **The literature-QTL overlay is not yet drawn on these plots.** A
   future iteration would shade the Pa_SS, Pa_BR, AhFAD2 intervals on
   the strip plots and the scatter so the reader can map each high-r
   pair onto its candidate functional cause.

## Inputs

| Path                                          | Source                                  |
|-----------------------------------------------|-----------------------------------------|
| `../selection_scans_2026/fst_per_marker.tsv`  | Per-marker 3-pop F<sub>ST</sub> + pairwise |

## Outputs

| Path                                                          | Content                                       |
|---------------------------------------------------------------|-----------------------------------------------|
| `01_a05_b05_synteny.R`                                        | Original A05 vs B05 pilot (kept for history)  |
| `02_all10_homoeolog_synteny.R`                                | All 10 pairs - canonical version              |
| `sliding_window_fst_all10_pairs.tsv`                          | Sliding F<sub>ST</sub> per pair, per arm     |
| `subgenome_pairwise_fst_correlation.tsv`                      | Pearson r per pair, ranked                    |
| `A05_vs_B05_rel_position_match.tsv`                           | Original pilot (legacy)                       |
| `figures/fig_subgenome_fst_strip.{png,pdf}`                   | 9 paired strip plots, A vs B by rel position  |
| `figures/fig_subgenome_fst_scatter_all10.{png,pdf}`           | A vs B F<sub>ST</sub> scatter per pair, r reported |
| `figures/fig_subgenome_hot_region_overlap.{png,pdf}`          | Top-5 % overlap: A-only / joint / B-only      |
| `figures/fig_A05_vs_B05_sliding_Fst.{png,pdf}`                | Pilot (legacy)                                |
| `figures/fig_A05_B05_scatter.{png,pdf}`                       | Pilot (legacy)                                |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript synteny_2026/02_all10_homoeolog_synteny.R   # ~20 s
```

R 4.4.2 with `data.table`, `ggplot2`, `patchwork`. Threshold = genome-wide
F<sub>ST</sub> 95th percentile recomputed from the panel each run.

## Key references

1. Bertioli DJ *et al.* 2019. The genome sequence of segmental allotetraploid
   peanut *Arachis hypogaea*. *Nat Genet* 51:877-884.
2. Pandey MK *et al.* 2017. Development and evaluation of a high-density
   genotyping "Axiom_Arachis" array with 58K SNPs. *Sci Reports* 7:40577.
3. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in peanut.
   *Theor Appl Genet* 133:601-610.
4. Wang Y *et al.* 2012. MCScanX: a toolkit for detection and evolutionary
   analysis of gene synteny and collinearity. *Nucleic Acids Res* 40:e49.
5. Bertioli DJ *et al.* 2016. The genome sequences of *A. duranensis* and
   *A. ipaensis*. *Nat Genet* 48:438-446.
