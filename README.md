# Subspecies structure guides genomic prediction and cross choice in an African groundnut breeding collection

Analysis code and derived tables for the study of genomic prediction across the two
*Arachis hypogaea* subspecies in the Groundnut Improvement Network for Africa (GINA)
collection.

Benjamin Aboagye Danso, Benjamin Narh-Madey, Daniel Fonceka

## What this deposit contains

Every script that produced a figure, table or statistic in the paper, the derived
tables those scripts read and write, and a provenance README for each analysis giving
its inputs, commands, parameters, thresholds and software versions.

```
Aim1/                  population structure, phylogeny, LD decay, selection scans,
                       candidate genes, climate association
Aim2/                  phenotype models, genomic prediction, GWAS, simulation,
                       learning curves, progeny variance
manuscript_build/      the scripts that build the figures, the five main tables and
                       the supplementary tables from the analysis outputs
supplementary_tables/  Supplementary Tables S1-S21 as tab-separated text
environment/           R session records for the figure, table and supplementary builds
```

## Running the scripts

Each script resolves the project root from the `GINA_ROOT` environment variable and
falls back to the working directory, so running from the repository root works with no
configuration:

```bash
Rscript Aim2/gs_structure_aware_20261126/01_structure_aware_gs.R
```

To run from elsewhere, set the root explicitly:

```bash
GINA_ROOT=/path/to/this/repository Rscript Aim2/gs_structure_aware_20261126/01_structure_aware_gs.R
```

Scripts are numbered in execution order within each analysis folder. Each folder's
README states which inputs it needs and which outputs it writes, so an analysis can be
reproduced without running the whole project.

## Software

R 4.4.2 on macOS, with data.table 1.18.2.1, ggplot2 4.0.3 and patchwork 1.3.2 for the
figure and table builds. Python 3 with openpyxl 3.1.5 and python-docx 1.2.0 for the
workbook and document builds. Per-analysis package versions, including the mixed-model,
genomic-prediction and population-genetic packages, are pinned in each analysis folder's
README and in `environment/`. External tools are named with their versions where they
were used, including IQ-TREE 3.0.1 for the maximum-likelihood tree and GAPIT 4.1.0 for
the multi-locus scans.

## Data sources

Genotypes for the 1,049 GINA accessions are distributed through the Gigwa system on
PeanutBase under the `African_Lines_1049` project, <https://www.peanutbase.org/gigwa/>,
and are described by Condé et al. (2023). Daily weather for the trial site came from the
NASA Langley Research Center POWER Project. The *Arachis duranensis* V14167 and
*A. ipaensis* K30076 annotations used for gene context are public at PeanutBase and are
not redistributed here.

## This repository and the Zenodo archive

Each release of this repository is archived on Zenodo under a persistent identifier, so
the repository and the archive hold the same content and one DOI covers the whole
deposit. Cite the concept DOI, which always resolves to the latest version.

That includes the four full per-marker GWAS result tables, at 24 MB each:

```
Aim2/gwas_2026/gwas_expanded_all.tsv
Aim2/gwas_2026_fixed_20261126/gwas_expanded_all.tsv
Aim2/within_cluster_gwas_2026/within_cluster_gwas_all.tsv
Aim2/within_cluster_gwas_2026_fixed_20261126/within_cluster_gwas_all.tsv
```

Each is written by the numbered script in its folder and read by the Manhattan and QQ
script beside it. They are the unfiltered per-marker output behind the summaries the
paper reports, kept here so a reader can check any reported number against the full
scan rather than regenerating it.

## What is deliberately not included

The manuscript and its figures, which belong with the journal rather than in the code
repository. Raw field records and the unfiltered genotype calls, which are the
collection's data rather than this study's. The 105 MB *A. duranensis* gene annotation,
which is public and versioned at its source. Superseded analysis folders, kept in the
working project as a record of what each re-run replaced. Run logs and binary
intermediates.

## Licence

The code in this deposit is released under the MIT Licence, in `LICENSE`. The derived
tables are released under CC BY 4.0. Genotype data remain under the terms of their
distribution through PeanutBase.
