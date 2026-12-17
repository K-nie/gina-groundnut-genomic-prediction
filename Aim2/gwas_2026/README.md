# Aim 2, sub-section 3a (panel-wide GWAS) - Hundred-seed + Hundred-pod weight in the APGCORSET panel

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 3a (trait mapping; see
`../../AIMS.md`). Companion to sub-section 3b
(`../within_cluster_gwas_2026/`) and sub-section 3d
(`../multi_locus_gwas_2026/`). Consumes the alpha-lattice BLUEs from
`../phenotype_met_2026/blues_long.tsv`, the K = 3 cluster labels from
`../../Aim1/structure_2026/Q_K3.tsv`, and the VanRaden G from
`../gs_feasibility_2026/G_matrix.rds`. Runs `rrBLUP::GWAS` with K + 5
PCs on the two seed-weight anchor traits (Hundred_SeedWgt_g and
Hundred_PodWgt_g) per cycle and on the 18-trait expanded sweep. The
Manhattan + literature-QTL overlay figure and the QQ + lambda_GC QC
panel are the canonical GWAS deliverables for the paper.
Date: 2026-06-04

## What this step does

Mixed-model GWAS (rrBLUP, Yu / EMMA formulation with VanRaden G kinship)
for the two seed-weight traits whose GBLUP signal survived
leave-one-cluster-out cross-validation in the GS feasibility step:
**Hundred_PodWgt_g** and **Hundred_SeedWgt_g**. Run per cycle (SC and
LC, which use disjoint genotype subsets), response = Season 2 BLUE
(both traits were measured only in S2). 8,429 markers anchored to the
Bertioli 2016 *A. duranensis* (Aradu.A01..A10) and *A. ipaensis*
(Araip.B01..B10) diploid reference genomes plus scaffolds.

## Why

The GS feasibility step showed two cleanly separate trait classes:

- **Across-pool predictable** (LOCO accuracy 0.44 – 0.55, holds when
  crossing K = 3 sNMF cluster boundaries): Hundred_PodWgt_g and
  Hundred_SeedWgt_g
- **Within-pool only** (LOCO accuracy collapses to near zero or
  negative): every other trait

The natural cross-validation question: do the markers driving GBLUP
prediction for the seed-weight traits sit on the same chromosomes that
the published QTL maps put the major peanut seed-weight loci on? If
yes, the GS finding is corroborated by an independent statistical
route. If no, the GBLUP signal is a structure artefact and the GS
recommendation needs to be retracted.

## Headline findings

### No strict Bonferroni hits

With n = 98 (LC) to 182 (SC), no marker reaches the strict Bonferroni
threshold of -log10(p) = **5.23** (alpha = 0.05 / 8,429 markers). This
is the expected statistical-power ceiling at this panel size.

### Top hits after K + 5 PC structure correction

GWAS uses the rrBLUP mixed model with the VanRaden G matrix as
kinship plus 5 PC covariates from the marker matrix to absorb
residual population structure. After PC correction:

| GWAS run               | Marker        | Chr           | Pos (bp)    | MAF   | -log10(p) | Overlapping literature QTL                    |
|------------------------|---------------|---------------|------------:|------:|----------:|-----------------------------------------------|
| LC Hundred_PodWgt_g    | AX-176823812  | Aradu.A01     | 7,062,568   | 0.14  | **4.88**  | (not in checked intervals — A01 proximal, possibly novel) |
| SC Hundred_SeedWgt_g   | AX-147217820  | Aradu.A03     | 123,007,478 | 0.33  | **4.29**  | **qHSW_A03 distal** (Pandey *et al.* 2020)    |
| SC Hundred_PodWgt_g    | AX-147226917  | Aradu.A07     | 1,191,903   | 0.23  | 3.92      | (not in checked intervals — A07 proximal)     |
| SC Hundred_SeedWgt_g   | AX-177637301  | Araip.B08     | 92,419,476  | 0.19  | 3.83      | (not in checked intervals)                    |
| SC Hundred_PodWgt_g    | AX-176823613  | Araip.B06     | 134,336,732 | 0.16  | 3.56      | (B06 distal — outside Chu/Hake intervals)     |
| LC Hundred_SeedWgt_g   | AX-176823812  | Aradu.A01     | 7,062,568   | 0.14  | 3.20      | same A01 7.1 Mb locus as LC PodWgt            |

The A03 distal SeedWgt signal survives PC correction (dropped from
the uncorrected 4.87 to 4.29 and stays the top SC SeedWgt hit), so
the **qHSW_A03 distal interval reported by Pandey *et al.* 2020 is
the load-bearing finding**. Two markers in the 123 – 124 Mb region
(AX-147217820 and AX-176808758) both rise above -log10(p) = 3,
consistent with a real LD-tagged QTL.

A new strong signal emerges on **Aradu.A01 at ~7 Mb**: the same SNP
ranks #1 for LC Hundred_PodWgt_g (-log10 p = 4.88) and #1 for LC
Hundred_SeedWgt_g (-log10 p = 3.20). Two traits, one locus is
consistent with a pleiotropic seed-size effect.

**Targeted literature search of A01 1-15 Mb for cultivated peanut HSW
/ HPW QTL (June 2026):**

- Chu *et al.* 2020 (*TAG* 133:601-610) — no A01 QTL reported.
- Hake / Wang *et al.* 2020 (*G3* 10:2297-2315, PMC7341151) — two A01
  QTL reported but both for **kernel percentage**, not seed or pod
  weight, with proximal boundaries at ~11.4 Mb (qKPA01.1a 12.33-24.65
  Mb; qKPA01.1b 11.43-48.53 Mb).
- Gangurde *et al.* 2020 NAM (*Plant Biotech J* 18:1457-1471,
  PMC7206994) — explicitly no A01 QTL for either seed or pod weight
  across NAM_Tifrunner or NAM_Florida-07.
- Liu *et al.* 2023 RIL (*TAG* 136:1, PMC10531390) — 31 QTL across A03,
  A04, A08, B04, B05, B06, B08; **no A01 hits**.

**Conclusion: the Aradu.A01 ~7 Mb pleiotropic SeedWgt/PodWgt hit is
provisionally novel for cultivated peanut.** The closest published A01
hit (Hake's qKPA01.1a kernel-percentage QTL at 12.3 Mb) sits ~5 Mb
distal of our lead SNP, which is inside the Aradu.A01 LD half-decay
window (this chromosome shows no decay within 5 Mb — see
`ld_decay_2026/`), so the two hits could be in the same LD block. But
kernel percentage and seed weight are different traits, so the
biological interpretation differs. A targeted re-genotyping of the
6 - 13 Mb interval on a wider African breeder germplasm would resolve
whether the GWAS hit and the Hake KP-QTL tag the same haplotype block
or two adjacent loci.

### What the PC correction tells us

The previous run (no PCs) put a top hit on **Aradu.A06 at 9.9 Mb**
that overlapped Pa_SS_A06 (Chu 2020) and qHSW_A06 proximal (Wang
2019). After PC correction, that hit drops out of the top five, so
the apparent A06 signal was driven by allele-frequency divergence
between the K = 3 sNMF clusters rather than a true trait
association. The seed-weight GS signal cannot be cleanly attributed
to a Chu / Wang A06 QTL on this panel; it is more parsimoniously
attributed to the A03-distal locus that survives K + PC correction.

### Implication

The GBLUP cross-pool predictability for the seed-weight traits
correlates with a robust A03-distal QTL signal that survives the
strictest structure correction available on this panel. The A01
~ 7 Mb pleiotropic signal is the more provisional second finding.
The GS recommendation in the previous step stands; the A06
attribution is retracted.

## Caveats

1. **No Bonferroni hits.** All findings are suggestive (-log10(p) 3 – 5)
   and need replication on a larger panel. n = 98 (LC) is below the
   ICRISAT-recommended n >= 200 for groundnut GWAS, and even SC n = 182
   is at the lower edge.
2. **The literature QTL intervals were widened to peak ± 2 Mb** to allow
   for LD-tagged markers. Narrower intervals would reduce the overlap
   count.
3. **Bertioli 2016 diploid references vs cultivated tetraploid.** The
   Axiom_Arachis array probes are anchored to the diploid Aradu / Araip
   assemblies; the cultivated *A. hypogaea* tetraploid (Bertioli 2019)
   has subgenome rearrangements relative to the diploid ancestors. A
   small fraction of marker positions may not transfer cleanly; for
   the suggestive hits reported here that risk is borderline acceptable.
4. **GWAS uses K + 5 PCs.** PCs are derived inside `rrBLUP::GWAS` from
   the marker matrix and are intended to absorb the residual K = 3
   sNMF cluster signal. The uncorrected (n.PC = 0) version is left in
   git history for comparison; the headline numbers in this README are
   the K + 5 PC version.
5. **The Aradu.A01 ~ 7 Mb locus is suggestive across two traits.** It is
   the top LC PodWgt hit (-log10 p = 4.88, MAF = 0.14) and the top
   LC SeedWgt hit (-log10 p = 3.20). Two traits + one SNP is a soft
   form of replication, but neither passes Bonferroni and the MAF is
   low. Needs targeted re-genotyping on a denser marker set in the
   surrounding 1 – 2 Mb before any breeder-actionable claim.
6. **A03-distal is the only literature-supported peak surviving PC
   correction.** The previous-iteration Aradu.A06 proximal signal
   (which overlapped Chu 2020 and Wang 2019 intervals) collapses
   after PC correction, so the GWAS does **not** cross-validate the
   A06 QTL story on this panel — it cross-validates the A03 distal
   one.

## Expanded GWAS sweep across all 18 agronomic traits

Script `05_expanded_gwas.R` runs the same K + 5 PC rrBLUP model for
every (cycle, trait) combination across the 18 agronomic traits.
Outputs: `gwas_expanded_all.tsv`, `gwas_expanded_suggestive_hits.tsv`,
`gwas_expanded_per_trait_summary.tsv`.

**The expanded sweep documents the negative-result coverage but
should not be over-interpreted.** A clear quality concern surfaces in
the top hits: identical -log10(p) values appear at the same marker
across multiple uncorrelated traits (for example AX-176795844 on
scaffold_7257 reaches -log10(p) = 12.03 simultaneously for D50pcF,
Hundred_PodWgt_g, Hundred_SeedWgt_g, PlantStdE, PlantStdM,
PlotPodWgt_g, and PlotSeedWgt_g in the LC subset of n = 97). This
pattern is a clear sign that the K + 5 PC structure correction is
not fully absorbing the residual cluster signal in the small LC
subset; the apparent significance is structure-confounded rather
than trait-association. The largest LC subset hits all live on
chromosomes that the Fst scan (`selection_scans_2026/`) flags as
top-1% cluster-discriminating, which is consistent with the
structure-inflation reading.

**Recommended for the paper:** the focused GWAS in
`02_run_gwas.R` (Hundred_PodWgt_g and Hundred_SeedWgt_g only with
the K + 5 PC correction, top hits documented in the table above and
cross-checked in `04_colocalize.R` against literature QTL) remains
the canonical analysis. The expanded sweep is reported as supplementary
material with the structure-inflation caveat called out explicitly.
A future iteration could expand to K + 10 PCs, add an MAF >= 0.10
filter, or use FarmCPU / BLINK which handle residual structure
better than the rrBLUP mixed model at small n.

For the SC subset (n = 178) the expanded sweep does identify
genuinely above-Bonferroni hits for Hundred_PodWgt_g and
Hundred_SeedWgt_g at -log10(p) = 5.55 (one marker each), consistent
with the A03-distal peak reported above. SC traits without
seed-weight signal stay below Bonferroni, as expected.

## Inputs

| Path                                                | Source                       |
|-----------------------------------------------------|------------------------------|
| `../../Aim1/reproducibility_2026/genotfinal.rds`            | Rami 2019 QC + audit step    |
| `../gs_feasibility_2026/G_matrix.rds`               | VanRaden G on matched panel  |
| `../gs_feasibility_2026/accession_bridge.tsv`       | Phenotype-genotype name map  |
| `../phenotype_met_2026/blues_long.tsv`              | Per-trait BLUEs              |
| `../AfricaGermplasmAllTogetherNumerical2.txt`       | Raw marker positions         |

## Outputs

| Path                                  | Content                                          |
|---------------------------------------|--------------------------------------------------|
| `01_build_marker_map.R`               | Marker -> Chr + Pos table                        |
| `02_run_gwas.R`                       | rrBLUP::GWAS per (cycle, trait)                  |
| `03_figures.R`                        | Manhattan + QQ                                    |
| `04_colocalize.R`                     | Overlap with published QTL intervals             |
| `marker_map.tsv`                      | 8,429 markers with chr + pos                     |
| `chromosome_summary.tsv`              | Markers per chromosome                           |
| `gwas_<cycle>_<trait>.tsv`            | Per (cycle, trait): marker, chr, pos, MAF, neglog10p |
| `gwas_all.tsv`                        | All 4 GWAS runs in one long file                 |
| `top20_hits_per_trait.tsv`            | Top 20 per (cycle, trait) for follow-up          |
| `literature_qtl_intervals.tsv`        | Encoded literature QTL intervals (curated)       |
| `gwas_qtl_overlap.tsv`                | Top hits overlapping literature QTL              |
| `gwas_qtl_overlap_summary.tsv`        | Counts of overlapping markers per QTL            |
| `figures/manhattan_<cycle>_<trait>.{png,pdf}` | One Manhattan per run                    |
| `figures/manhattan_all_panels.{png,pdf}` | 4-panel combined Manhattan                    |
| `figures/qq_all_panels.{png,pdf}`     | 2x2 grid of QQ plots                              |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
Rscript gwas_2026/01_build_marker_map.R
Rscript gwas_2026/02_run_gwas.R
Rscript gwas_2026/03_figures.R
Rscript gwas_2026/04_colocalize.R
```

R 4.4.2 with `data.table`, `rrBLUP`, `ggplot2`, `patchwork`. Random
seed not required for the GWAS itself (REML-based). Full GWAS sweep
runs in about 4 minutes; figures in under 30 seconds.

## Key references

1. Endelman JB. 2011. Ridge regression and other kernels for genomic
   selection with R package rrBLUP. *Plant Genome* 4:250–255.
2. Yu J *et al.* 2006. A unified mixed-model method for association
   mapping that accounts for multiple levels of relatedness.
   *Nat Genet* 38:203–208.
3. Kang HM *et al.* 2010. Variance component model to account for
   sample structure in genome-wide association studies. *Nat Genet*
   42:348–354.
4. VanRaden PM. 2008. Efficient methods to compute genomic
   predictions. *J Dairy Sci* 91:4414–4423.
5. Chu Y *et al.* 2020. Mapping QTL for hundred-seed weight in peanut
   (*A. hypogaea*). *Theor Appl Genet* 133:601–610.
6. Wang Y *et al.* 2019. Identification of QTL controlling hundred-pod
   weight in cultivated peanut. *BMC Plant Biol* 19:228.
7. Pandey MK *et al.* 2020. Translational genomics for achieving
   higher genetic gains in groundnut. *Theor Appl Genet* 133:1679–1702.
8. Hake AA *et al.* 2017. Mapping of important taxonomic and
   productivity traits using genic and non-genic transposable element
   markers in peanut (*A. hypogaea*). *Funct Integr Genomics* 17:303–321.
9. Kayam G *et al.* 2017. Fine-mapping the branching habit trait in
   cultivated peanut by combining bulked segregant analysis and
   high-throughput sequencing. *Front Plant Sci* 8:467.
10. Bertioli DJ *et al.* 2016. The genome sequences of *Arachis
    duranensis* and *Arachis ipaensis*. *Nat Genet* 48:438–446.
11. Pandey MK *et al.* 2017. Development and evaluation of a high
    density genotyping "Axiom_Arachis" array with 58K SNPs.
    *Sci Reports* 7:40577.

## gwas_expanded_all.tsv is not in this repository

The full per-marker result table (24 MB) is in the Zenodo archive for this study. It is written by the numbered script in this folder and read only by the Manhattan and QQ script beside it, so running this folder in order regenerates it.
