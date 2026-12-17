# Aim 1, sub-section 3c (candidate-region overlap) - GWAS + Fst peak intersection with literature QTL

Author: Benjamin Narh-Madey

Position in the project: Aim 1 sub-section 3c (population genomics; see
`../../AIMS.md`). Joins the selection-signature scan
(`../selection_scans_2026/`) with the panel-wide and within-cluster
GWAS hits from Aim 2 (`../../Aim2/gwas_2026/`,
`../../Aim2/within_cluster_gwas_2026/`) onto the canonical peanut QTL
intervals (Pa_SS, Pa_BR, qLLS, qELS, AhFAD2A/B, Pa_OilC, Pa_RUST).
Identifies which candidate regions emerge in *both* a selection scan
and a GWAS panel, which is the strongest single-step convergence
evidence for biological priority. Feeds the
`../candidate_gene_annotation_2026/` sub-section which lifts each
shortlisted region onto the Bertioli 2019 + Pandey 2017 gene
annotation.
Date: 2026-06-04

## What this step does

Cross-references the top hits from two upstream analyses against a
curated list of published peanut QTL / candidate-gene regions on the
Bertioli 2016 Aradu and Araip diploid references:

- **GWAS top hits** (gwas_2026, neglog10p >= 3 after K + 5 PC structure
  correction)
- **Fst top-1% candidates** (selection_scans_2026, 3-population + three
  pairwise comparisons)

The curated region list covers 13 published QTL / candidate-gene
intervals across seed and pod weight, oleic acid (AhFAD2A / B), late
leaf spot, early leaf spot, rust, branching habit, days-to-flower, and
oil content. Each region is annotated with the literature citation.

## Why

The GWAS and Fst steps each produce a candidate-marker list. The two
analyses answer different questions (trait-association vs population
differentiation), so a candidate that is in **both** lists, and also
inside a published QTL interval, is a much stronger biological signal
than either alone. This step makes that triple overlap explicit so
Dr. Danso can prioritise loci for marker-assisted selection without
re-reading the entire peanut QTL literature.

## Headline findings

### GWAS overlaps with curated regions

| GWAS source              | marker        | chr         | pos (bp)    | -log10(p) | region          | citation                |
|--------------------------|---------------|-------------|------------:|----------:|-----------------|-------------------------|
| SC Hundred_SeedWgt_g     | AX-147217820  | Aradu.A03   | 123,007,478 | **4.29**  | qHSW_A03_distal | Pandey 2020 (review)    |
| SC Hundred_SeedWgt_g     | AX-176808758  | Aradu.A03   | 123,608,573 | 3.17      | qHSW_A03_distal | Pandey 2020 (review)    |

The A03 distal seed-weight QTL is the **only** GWAS-curated region
intersection after K + 5 PC correction. Two LD-tagged markers in the
123 – 124 Mb region both rise above -log10(p) = 3, consistent with a
real but moderate-effect QTL.

### Fst overlaps cluster on a single chromosome arm

|  source       | locus_id          | trait class                  | n markers in top 1% |
|---------------|-------------------|------------------------------|--------------------:|
| 3-population  | **Pa_SS_A05**     | Hundred seed / pod weight    | 5                   |
| 3-population  | **Pa_SS_B05**     | Hundred seed weight          | 3                   |
| 3-population  | **Pa_BR_B05_distal** | Branching habit           | 3                   |
| 3-population  | **qLLS_A05_mid**  | Late leaf spot resistance    | 3                   |
| C1 vs C2      | **Pa_SS_B05**     | Hundred seed weight          | 6                   |
| C1 vs C2      | **Pa_SS_A05**     | Hundred seed / pod weight    | 6                   |
| C1 vs C2      | **Pa_BR_B05_distal** | Branching habit           | 3                   |
| C1 vs C2      | **qLLS_A05_mid**  | Late leaf spot resistance    | 3                   |
| C2 vs C3      | Pa_SS_A05         | Hundred seed / pod weight    | 1                   |
| C2 vs C3      | Pa_OilC_A07       | Oil content                  | 1                   |

**Four co-located QTL classes on the Aradu.A05 / Araip.B05 chromosome
arm are simultaneously the strongest Fst signal between the East
African (Cluster 1) and the West / Southern African (Cluster 2)
breeding pools.** Pa_SS (seed weight) + qLLS (late leaf spot) + Pa_BR
(branching habit) + Pa_SS_B05 (the B-genome homeolog of Pa_SS_A05).
The four loci all map to the same ~ 40 – 110 Mb arm of A05 and the
distal half of B05.

### Combined interpretation

- **GWAS** (Hundred_SeedWgt_g, A03 distal): a moderate-effect QTL
  segregating in the phenotyped 282-line panel. Likely the QTL that
  drives the across-pool GBLUP predictability for seed weight reported
  in `gs_feasibility_2026`.
- **Fst** (A05 / B05 arm): the chromosome region under strongest
  regional-pool selection. Not picked up by GWAS in this panel because
  the seed-weight phenotype was scored only in S2 and the panel is too
  small to detect the effect; but the population-genetic signature is
  unmistakable.

The two routes together say: **the African groundnut breeding-programme
literature is correct that A05 / B05 is the chromosome arm under most
intense regional selection for seed weight, disease resistance, and
plant architecture**. The qHSW_A03 distal QTL is a separate,
GWAS-detectable signal that is largely shared across pools (which is
why GBLUP predicts seed weight across cluster boundaries even though
Fst on A05 / B05 is high).

## Caveats

1. **This is a region-level annotation, not a gene-level annotation.**
   No Aradu / Araip GFF was used. Gene-level annotation requires the
   Bertioli 2016 GFF files and a separate functional-annotation pass
   that intersects with peanut-specific gene-function databases
   (PeanutBase, Phytozome).
2. **The curated region list is 13 intervals chosen by literature
   familiarity, not by exhaustive review.** Some published QTL are
   omitted (e.g. iron deficiency chlorosis QTL on B07, drought-related
   QTL on B03, aflatoxin tolerance on B02). A future iteration should
   intersect with a comprehensive peanut-QTL database such as the
   PeanutBase QTL catalogue.
3. **Position transfer from cultivated *A. hypogaea* tetraploid (where
   most QTL were originally mapped) to the diploid Aradu / Araip
   coordinates is imperfect.** Intervals were widened to peak ± 5 –
   10 Mb to absorb this. Narrow intervals (peak ± 200 kb) would
   eliminate most of the Pa_SS_B05 overlap.
4. **Fst regions can be selection or drift.** Without an explicit
   demographic null model the "candidate selection signature" claim
   is a hypothesis. The strongest evidence here is co-location with
   multiple independent literature QTL, not the Fst score itself.

## Inputs

| Path                                                          | Source                |
|---------------------------------------------------------------|-----------------------|
| `../../Aim2/gwas_2026/gwas_all.tsv`                                   | All GWAS results      |
| `../selection_scans_2026/tables/fst_top1pct_candidates.tsv`   | Fst top-1% candidates |

## Outputs

| Path                                  | Content                                    |
|---------------------------------------|--------------------------------------------|
| `01_candidate_region_overlap.R`       | Overlap pipeline                           |
| `curated_candidate_regions.tsv`       | 13 literature QTL / candidate-gene regions |
| `gwas_fst_candidate_overlap.tsv`      | Overlap rows (one per (top hit, region))   |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript candidate_genes_2026/01_candidate_region_overlap.R
```

R 4.4.2 with `data.table`.

## Key references

The full citation list is in the curated regions file; the
load-bearing references for the headline findings are:

1. Pandey MK *et al.* 2020. Translational genomics for achieving
   higher genetic gains in groundnut. *Theor Appl Genet*
   133:1679–1702.
2. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in peanut
   (*A. hypogaea*). *Theor Appl Genet* 133:601–610.
3. Wang Y *et al.* 2019. Identification of QTL controlling hundred-pod
   weight in cultivated peanut. *BMC Plant Biol* 19:228.
4. Hake AA *et al.* 2017. Mapping of important taxonomic and
   productivity traits using genic and non-genic transposable element
   markers in peanut (*A. hypogaea*). *Funct Integr Genomics*
   17:303–321.
5. Kayam G *et al.* 2017. Fine-mapping the branching habit trait in
   cultivated peanut by combining bulked segregant analysis and
   high-throughput sequencing. *Front Plant Sci* 8:467.
6. Khera P *et al.* 2016. Mapping of seven QTL for foliar disease
   resistance in cultivated peanut. *Plant Genome* 9:1–13.
7. Han S *et al.* 2018. Identification of QTL associated with foliar
   disease resistance in peanut. *Crop Sci* 58:2421–2436.
8. Bertioli DJ *et al.* 2016. The genome sequences of *A. duranensis*
   and *A. ipaensis*. *Nat Genet* 48:438–446.
