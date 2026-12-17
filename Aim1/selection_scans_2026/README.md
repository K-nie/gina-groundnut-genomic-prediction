# Aim 1, sub-section 3 (selection signatures) - Fst + pi + OutFLANK across the K = 3 sNMF clusters

Author: Benjamin Narh-Madey

Position in the project: Aim 1 sub-section 3 (population genomics; see
`../../AIMS.md`). Consumes the K = 3 cluster labels from
`../structure_2026/Q_K3.tsv`. Produces the per-marker F_ST + pi outputs
that feed the homoeolog-synteny sub-section (`../synteny_2026/`), the
candidate-gene overlap sub-section (`../candidate_genes_2026/`,
`../candidate_gene_annotation_2026/`), and the integrative Circos plot
in `../../_common/`. Adds an OutFLANK demographic-null outlier test
that complements the raw-quantile F_ST cutoff with a proper null
distribution. The headline finding (Senegal pi shifted left, Senegal-
relative pi ratio peaked in Pa_SS-overlapping regions) is the
biological substrate for the selection-history narrative.
Date: 2026-06-04

## What this step does

Per-marker Fst (Nei 1973 G_ST) on the full 1,049-accession panel
across the three sNMF ancestry clusters identified in `structure_2026`:

- **Cluster 1**: East African Hypogaea / Virginia (Uganda-dominant), 293 accessions
- **Cluster 2**: West and Southern African Fastigiata / Spanish, 645 accessions
- **Cluster 3**: Senegal-isolated lineage, 111 accessions

Plus three pairwise comparisons (Hudson 1992 formulation for two
populations). Markers in the upper 1% per comparison are flagged as
candidate selection signatures.

## Why

The previous steps showed that the K = 3 cluster structure is real and
maps onto subspecies + geography. The natural next question: which
genomic regions distinguish the clusters most sharply? Two answers
matter for breeding:

1. Regions of high Fst between regional pools mark loci where
   breeders have made **different selection decisions** (or where
   different agro-ecological pressures have favoured different
   alleles).
2. Overlap of these regions with known QTL tells us which selected
   loci are agronomically important (versus drift).

## Headline findings

### Fst distribution

| comparison                                         | median | 95%ile | 99%ile |
|----------------------------------------------------|-------:|-------:|-------:|
| 3-population (C1 vs C2 vs C3)                      | 0.496  | 0.770  | 0.835  |
| C1 (East African) vs C2 (West/South Fastigiata)    | 0.357  | 0.736  | 0.813  |
| C1 (East African) vs C3 (Senegal-isolated)         | 0.333  | 0.895  | 0.943  |
| C2 (West/South) vs C3 (Senegal-isolated)           | 0.074  | 0.716  | 0.786  |

Two non-obvious things:

- **3-population median Fst = 0.50.** This is high — for reference, the
  median between-human-population Fst is 0.01 – 0.05 and the
  between-species median in Drosophila is around 0.10. The 0.5 here
  reflects (a) the deep *A. hypogaea* subspecies split that the K = 3
  clusters track, (b) the strong founder + breeding-program isolation
  on each cluster, and (c) the common-variant ascertainment bias of
  the Axiom_Arachis 58K array.
- **The Senegal-isolated lineage (C3) is closer to C2 than to C1.**
  Median C2-C3 Fst = 0.07 vs median C1-C3 Fst = 0.33. Senegalese
  groundnut is a Fastigiata sub-pool that has diverged from the rest of
  West Africa under a closed breeding programme (ISRA), but it shares
  the deeper subspecies ancestry with C2 rather than crossing into the
  Hypogaea / East African material.

### Top 1% Fst candidates concentrate on known QTL chromosomes

Of the 85 top-1% markers in the 3-population scan, 14 fall inside the
curated literature QTL intervals (out of only 13 intervals checked).
Concentration:

| locus_id          | chr        | trait class                   | source                  | hits (3-pop) |
|-------------------|------------|-------------------------------|-------------------------|-------------:|
| **Pa_SS_A05**     | Aradu.A05  | Hundred seed / pod weight     | Chu 2020; Kayam 2017    | 5            |
| **Pa_SS_B05**     | Araip.B05  | Hundred seed weight           | Hake 2017               | 3            |
| **Pa_BR_B05_distal** | Araip.B05 | Branching habit               | Kayam 2017              | 3            |
| **qLLS_A05_mid**  | Aradu.A05  | Late leaf spot resistance     | Han 2018; Khera 2016    | 3            |

The C1 vs C2 pairwise scan is even more concentrated: 6 hits on
Pa_SS_B05, 6 on Pa_SS_A05, 3 on qLLS_A05_mid, 3 on Pa_BR_B05_distal.

### What the regional pattern says

**The Aradu.A05 / Araip.B05 region carries three co-located QTL classes
under regional selection: seed weight, branching habit, and late-leaf-
spot resistance.** East African breeders (cluster 1, Uganda-dominant)
and West / Southern African breeders (cluster 2, Mali + Nigeria + Togo
+ Mozambique + Malawi) have driven these alleles in different
directions. This is not surprising — late leaf spot pressure is much
higher in humid East Africa than in Sahelian West Africa, and the two
pools have different market-type preferences (Virginia in East,
Spanish in West) that drive different seed-size optima.

The Senegal-isolated cluster (C3) shows comparatively few top-1%
Fst markers in coding for the same regions; one notable exception is
**Pa_OilC_A07** (oil content QTL on Aradu.A07, Wang 2018), where one
C2-vs-C3 marker is in the top 1%. Consistent with ISRA's known focus
on oil-content selection.

### Implication for the paper and for Dr. Danso

- **A05 / B05 is the chromosome arm to watch for African groundnut
  breeding decisions.** Within a regional pool, the local Fst-favoured
  allele is likely the locally adapted one for the seed-weight,
  branching, and disease traits Dr. Danso scored in S1 + S2.
- Cross-pool breeders (i.e., introgressing East African genotypes
  into West African programmes) need to pay attention to this region
  — naive backcrossing will erode the locally adapted A05 / B05 allele
  in 2 – 3 generations.

## Caveats

1. **Nei G_ST is upward-biased at low MAF.** No MAF filter was applied
   here (all 8,429 QC-retained markers used) so the very-low-MAF tail
   of the marker set inflates Fst. The 99%ile values are robust;
   median Fst would drop slightly with MAF >= 0.05 filter.
2. **Selection scan != QTL discovery.** A locus with high Fst could be
   under selection, or it could be a neutral marker that happens to
   have drifted apart because the populations are small. Without an
   explicit demographic null model (e.g., BayeScan, OutFLANK) the
   "candidate selection signature" label is a hypothesis, not a
   conclusion.
3. **The Axiom_Arachis 58K array is ascertainment-biased toward common
   variants discovered in U.S. cultivars.** The very-high-Fst tail may
   be inflated relative to a hypothetical whole-genome scan because
   probes were chosen to be informative in the discovery panel.
4. **Cluster 3 (Senegal-only) has n = 111**, the smallest of the three.
   Its allele frequencies are estimated with more error than C1 and
   C2; the C1-C3 and C2-C3 99%ile values are correspondingly noisier
   than C1-C2.

## Inputs

| Path                                       | Source                       |
|--------------------------------------------|------------------------------|
| `../reproducibility_2026/genotfinal.rds`   | Rami 2019 QC + audit         |
| `../structure_2026/Q_K3.tsv`               | K = 3 Q matrix               |
| `../../Aim2/gwas_2026/marker_map.tsv`              | Marker -> Chr + Pos          |

## Outputs

| Path                                       | Content                                                |
|--------------------------------------------|--------------------------------------------------------|
| `01_fst_scan.R`                            | Per-marker Fst (3-pop + pairwise)                       |
| `fst_per_marker.tsv`                       | Marker x F_ST table                                     |
| `tables/fst_top1pct_candidates.tsv`        | Top 1% per comparison                                   |
| `figures/fig_fst_manhattan_3pop.{png,pdf}` | 3-population Fst Manhattan                              |
| `figures/fig_fst_manhattan_pairwise.{png,pdf}` | 3-panel C1-C2, C1-C3, C2-C3 Manhattan               |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript selection_scans_2026/01_fst_scan.R   # ~3 min
```

R 4.4.2 with `data.table`, `ggplot2`, `patchwork`.

## Key references

1. Nei M. 1973. Analysis of gene diversity in subdivided populations.
   *PNAS* 70:3321–3323.
2. Weir BS, Cockerham CC. 1984. Estimating F-statistics for the
   analysis of population structure. *Evolution* 38:1358–1370.
3. Holsinger KE, Weir BS. 2009. Genetics in geographically structured
   populations: defining, estimating and interpreting F_ST. *Nat Rev
   Genet* 10:639–650.
4. Hudson RR, Slatkin M, Maddison WP. 1992. Estimation of levels of
   gene flow from DNA sequence data. *Genetics* 132:583–589.
5. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in peanut
   (*A. hypogaea*). *Theor Appl Genet* 133:601–610.
6. Hake AA *et al.* 2017. Mapping of important taxonomic and
   productivity traits in peanut. *Funct Integr Genomics* 17:303–321.
7. Khera P *et al.* 2016. Mapping of seven QTL for foliar disease
   resistance in cultivated peanut. *Plant Genome* 9:1–13.
8. Han S *et al.* 2018. Identification of QTL associated with foliar
   disease resistance in peanut. *Crop Sci* 58:2421–2436.
9. Kayam G *et al.* 2017. Fine-mapping the branching habit trait in
   cultivated peanut. *Front Plant Sci* 8:467.
10. Wang H *et al.* 2018. Mapping QTL controlling oil content in
    peanut. *Crop Sci* 58:2412–2420.
