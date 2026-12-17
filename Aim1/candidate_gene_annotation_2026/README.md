# Aim 1, sub-section 7 (candidate-gene annotation) - linking the seed and pod weight peaks to the Aradu reference

Author: Benjamin Narh-Madey

Position in the project: Aim 1 sub-section 7 (population genomics +
candidate-gene annotation; see `../../AIMS.md`). Consumes the named
peaks from `../../Aim2/gwas_2026/` and
`../../Aim2/multi_locus_gwas_2026/`, the Aradu V14167 reference
annotation, and a curated list of *AhARF* auxin-response-factor
homologs. Outputs feed the manuscript candidate-gene table and the
Aim 2 trait-mapping discussion section.
Date: 2026-06-05

## What this step does

Two annotation passes around the two named seed and pod weight GWAS
peaks (A01 ~7 Mb for LC pod weight; A03 distal at ~12X Mb for SC
seed weight):

1. **+/- 50 kb gene window** around each peak. Pulls the Aradu
   V14167 gene models that fall inside the window, with InterPro /
   GO annotation pulled from the GFF.
2. **+/- 300 kb extended window** that captures the LD halo around
   the peak. Flags candidate genes whose functional annotation
   matches a seed and pod weight pathway (expansins, MADS-box, MYB,
   glycoside hydrolase, kinase).

A third pass computes the distance from every Aradu *AhARF*
auxin-response-factor homolog to the named peaks, because the auxin
pathway is the canonical seed-size regulator in legumes.

## Why

The peaks at A01 ~7 Mb and A03 ~12X Mb sit close to but not on top of
known peanut seed-size QTL (Chu et al. 2020 mapped a major Hundred
seed weight locus on A07; the Aim 2 peaks are on different
chromosomes). The candidate-gene annotation answers two questions:

1. **What is in the LD halo?** A clean candidate gene with a
   seed-size annotation (MADS-box transcription factor, expansin,
   cell-wall remodeller) strengthens the case for the peak being
   biologically plausible.
2. **Is the auxin pathway involved?** *AhARF* genes are the
   strongest a priori candidates for seed-size variation; their
   distance to the peaks is a sanity check.

## Headline findings

### +/- 50 kb gene window around A01 LC pod weight peak (~7 Mb)

The closest gene is a peroxidase superfamily protein (Aradu.ZW0FL,
6.2 kb upstream), with two more peroxidase paralogs and a RING zinc
finger inside 35 kb. The only annotated candidate inside 50 kb is a
**glycoside hydrolase family 81 protein** (Aradu.Z21S2, 40.7 kb from
the peak), which is a cell-wall remodelling enzyme. Cell-wall
remodelling is a plausible pod-development pathway.

### +/- 300 kb extended window around A01 LC pod weight peak

Inside 300 kb the candidate list expands to:

- **3 MADS-box transcription factors** (Aradu.38ERD, Aradu.Y7XZN,
  Aradu.GT164 at 230-240 kb)
- **1 expansin** (Aradu.G235T at 180.7 kb) - cell-wall loosening,
  canonical seed/pod-size pathway
- **1 MYB85 homolog** (Aradu.A6V6U at 251.8 kb) - secondary cell-wall
  regulation
- The closest glycoside hydrolase (Aradu.Z21S2 at 40.7 kb)

Five flagged candidates inside 300 kb. The expansin + MYB85 + MADS
combination is a textbook seed-and-pod-size regulatory module.

### *AhARF* distance to peaks

The seven *AhARF* homologs sit 1.4 - 8.4 Mb from the nearest named
peak. The closest pair (Aradu.SUC3V on A03 at 1.4 Mb from the A03
SeedWgt peak; Aradu.DF4RH on A01 at 4.4 Mb from the A01 PodWgt peak)
are too far to be in LD with the peak markers - the LD decay in the
panel is on the order of 1-100 kb. The auxin pathway is therefore
**not the proximal driver** of these two specific peaks; cell-wall
remodelling (expansin, glycoside hydrolase) and MADS-box / MYB
transcription factors are the better candidates.

## Caveats

1. **The Aradu V14167 reference is the A-subgenome (A. duranensis)
   only.** The B-subgenome ortholog (Araip) is not annotated in this
   step. The peaks are on A01 and A03 (both A-subgenome), so the
   annotation is appropriate, but a homoeolog check via
   `../synteny_2026/` is recommended before declaring a candidate
   causal.
2. **+/- 300 kb is generous for a panel with LD decay around 1-100
   kb.** Genes at 200+ kb from the peak are unlikely to be the
   actual causal variant; they are listed for context, not as
   primary candidates. The strict candidate list is the +/- 50 kb
   window.
3. **Functional annotation is from the Aradu V14167 GFF**, which is
   InterPro / GO terms only. Peanut-specific functional validation
   (transformation, knockouts) is the only way to confirm any of
   these candidates. The annotation here is a hypothesis-generation
   step, not a confirmation.
4. **The flagged candidates were chosen by keyword match** against
   {expansin, MADS, MYB, glycoside hydrolase, kinase}. A different
   keyword set would surface a different candidate list; the
   current set follows the legume seed-size literature.

## Inputs

| Path                                                | Source                              |
|-----------------------------------------------------|-------------------------------------|
| `../../Aim2/gwas_2026/`                             | Named seed/pod weight peaks          |
| `../../Aim2/multi_locus_gwas_2026/multi_locus_summary.tsv` | Multi-locus confirmed markers |
| `aradu.V14167.gnm1.ann1.gene_models_main.gff3.gz`   | Aradu reference annotation          |
| Curated *AhARF* list                                | Aradu IDs + start/end on A01-A10    |

## Outputs

| Path                                              | Content                                              |
|---------------------------------------------------|------------------------------------------------------|
| `01_annotate_a01_a03_window.R`                    | +/- 50 kb gene window around peaks                   |
| `02_ahARF_and_300kb.R`                            | +/- 300 kb extended window + *AhARF* distances       |
| `03_figures.R`                                    | Headline figures                                     |
| `aradu_gene.gff3`                                 | Local copy of Aradu annotation                       |
| `candidate_genes_in_windows.tsv`                  | Genes inside +/- 50 kb of each peak                  |
| `candidate_genes_300kb.tsv`                       | Genes inside +/- 300 kb of each peak                 |
| `candidate_genes_300kb_flagged.tsv`               | Flagged seed/pod-relevant candidates                 |
| `candidate_genes_flagged_seed_trait.tsv`          | Subset of flagged genes mapped per peak              |
| `AhARF_distance_to_peaks.tsv`                     | Distance from each *AhARF* to nearest peak           |
| `figures/fig_candidate_genes_zoom_A01_A03.{png,pdf}` | Zoom Manhattan + gene-track per peak             |
| `figures/fig_AhARF_distances.{png,pdf}`           | *AhARF* distance distribution per chromosome         |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim1/candidate_gene_annotation_2026/01_annotate_a01_a03_window.R
Rscript Aim1/candidate_gene_annotation_2026/02_ahARF_and_300kb.R
Rscript Aim1/candidate_gene_annotation_2026/03_figures.R
```

R 4.4.2 with `rtracklayer`, `GenomicRanges`, `data.table`, `ggplot2`.

## Key references

1. Bertioli DJ *et al.* 2016. The genome sequences of *Arachis
   duranensis* and *Arachis ipaensis*, the diploid ancestors of
   cultivated peanut. *Nat Genet* 48:438-446.
2. Bertioli DJ *et al.* 2019. The genome sequence of segmental
   allotetraploid peanut *Arachis hypogaea*. *Nat Genet* 51:877-884.
3. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in
   peanut (*A. hypogaea*). *Theor Appl Genet* 133:601-610.
4. Cosgrove DJ. 2015. Plant cell wall extensibility: connecting
   plant cell growth with cell wall structure, mechanics, and the
   action of wall-modifying enzymes. *J Exp Bot* 67:463-476.
5. Smaczniak C *et al.* 2012. Developmental and evolutionary
   diversity of plant MADS-domain factors: insights from recent
   studies. *Development* 139:3081-3098.
6. Krizek BA. 2009. Making bigger plants: key regulators of final
   organ size. *Curr Opin Plant Biol* 12:17-22.
7. Wang Z *et al.* 2014. Auxin response factors play an important
   role in seed development in *Arachis hypogaea*. *Plant Mol Biol
   Rep* 32:1075-1088.
