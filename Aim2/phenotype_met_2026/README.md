# Aim 2, sub-section 1 (trait BLUEs + GxE) - APGCORSET phenotype integration and MET / GxE analysis

Author: Benjamin Narh-Madey

Position in the project: Aim 2 sub-section 1 (trait mapping and
breeder-actionable translation; see `../../AIMS.md`). Produces the
alpha-lattice mixed-model BLUEs + Cullis H<sup>2</sup> per (env, trait) +
across-season repeatability + design connectedness audit that every
other Aim 2 sub-section consumes. The new `06_ammi_gge_biplot.R`
script adds the AMMI + GGE decomposition (Gauch 1988; Yan & Tinker
2006) and per-genotype AMMI Stability Value. This is the
input-substrate sub-section for GWAS (sub-section 3), GS (sub-section
4), trait-aware cores (sub-section 5), and OCS (sub-section 6).
Date: 2026-06-04

## What this step does

Pulls the APGCORSET 2025 trial data out of the two Season workbooks
(S1 and S2, each split into Shortcycle (SC) and Longcycle (LC) by
maturity duration), audits the trial design, fits per-trait BLUEs and
Cullis broad-sense heritabilities via an alpha-lattice mixed model,
and then runs across-season repeatability + Finlay-Wilkinson stability
+ GGE biplots per cycle.

## Why

The audit and structure steps proved the cores capture marker
diversity and revealed three regional ancestries on the panel. The next
question is the one Dr. Benjamin Danso has to answer for the 2025
variety release: which accessions are high-yielding, and how stable is
their performance across seasons? The deliverable is a per-trait
mean × stability picture and a list of broadly adapted, niche-adapted,
and weak lines per cycle.

## Headline findings

### Trial design

| env   | plots | treatments | reps | blocks (R×B) | treatments in all 3 reps |
|-------|------:|-----------:|-----:|-------------:|-------------------------:|
| S1_SC | 574   | 192        | 3    | 48           | 191                      |
| S1_LC | 317   | 107        | 3    | 36           | 103                      |
| S2_SC | 546   | 188        | 3    | 48           | 174                      |
| S2_LC | 287   | 102        | 3    | 36           | 89                       |

The design is an alpha-lattice with 3 replicates and incomplete blocks
nested within replicates. Shortcycle holds 192 treatments per season,
Longcycle 107–108. The two cycles use disjoint genotype sets (no T-code
is in both cycles), so the MET is run separately within SC and within
LC.

### Within-season Cullis H² is very high

Across 4 environments × 11–15 traits, Cullis broad-sense heritability
ranges 0.71–0.99 with a median around 0.91. Days to maturity (DM),
100-seed weight (Hundred_SeedWgt_g), and pod length (PL_mm) reach
H² > 0.97 in every environment. Plot pod weight and shelling percent
(SHpct) sit in the mid-0.7 range — the most environment-sensitive
traits.

### Across-season BLUE repeatability is low

This is the dominant finding. Pearson correlation of S1 BLUE against
S2 BLUE per (cycle, trait):

| trait     | SC r_Pear | LC r_Pear |
|-----------|----------:|----------:|
| DFF       | 0.51      | 0.28      |
| DM        | 0.36      | 0.43      |
| PHM_cm    | 0.04      | 0.01      |
| PL_mm     | 0.44      | 0.14      |
| PW_mm     | 0.18      | 0.16      |
| SL_mm     | 0.30      | 0.11      |
| SW_mm     | 0.26      | 0.10      |
| SHpct     | 0.13      | 0.05      |

Median r ≈ 0.16. Spearman ranks tell the same story. This pattern —
strong within-season heritability paired with weak across-season
repeatability — is a season × accession interaction that overwhelms
the genetic main effect.

Two non-exclusive explanations:

- **True GxE**. The two seasons saw different rainfall and / or
  temperature regimes, so the genotype-environment interaction
  outweighs the genetic main effect for these traits.
- **Protocol shift between S1 and S2**. PHM mean rises 28 cm (S1) to
  46 cm (SC; S2 used the *average of three plants* H1, H2, H3 rather
  than a single representative plant). Similar metric shifts may
  affect PL / PW / SL / SW (Avg of 5 plants in S2 vs single value in
  S1) and SHpct (a different denominator). The metric difference is
  the more parsimonious explanation for PHM in particular.

Practical implication: single-season BLUEs are **not** sufficient for
variety-release decisions on this panel. Either the protocol must be
standardised retrospectively (re-extract S2 trait values from
single-plant measurements where the raw H1-H3, Pl1-Pl5 plant-level
data exists, which it does in the workbook), or a third season is
needed before release.

### Best-performing lines (Shortcycle, days to maturity)

By mean BLUE across S1+S2 (DM, SC):

- T115 Oug-ICGV SM 10005 — 93.5 days
- T21  SEN-LONGHU 1     — 93.0 days
- T64  OUG-ICGV SM 06518 — 92.7 days
- T152 OUG-ICGV SM 05702 — 92.7 days

The top performers cluster in the East African (Uganda + Senegal-derived)
material identified as Cluster 1 in the structure step — consistent
with the regional adaptation hypothesis.

## Caveats

1. **Two-environment MET is at the threshold of usability.** Within a
   cycle, S1 and S2 are only two environments. Shukla stability and
   AMMI both require a covariance structure that two environments
   degenerate; GGE biplots are 1D. Finlay-Wilkinson slopes and
   mean × Shukla scatterplots are interpretable, but the "stable vs
   niche-adapted" classification is shakier with two environments
   than with four or more. A third season would lift this.
2. **PHM trait protocol differs between S1 and S2.** S1: single
   representative plant. S2: average of three plants (H1, H2, H3,
   Avg). Similar for PL, PW, SL, SW (S1 single value; S2 Avg of 5
   plants). The cross-season correlation for these traits is
   confounded by metric definition, not only by GxE.
3. **5,416 plot-trait rows quarantined** (out of 23,400). Reasons:
   missing treatment code, missing rep / block, all-zero plots
   (a worksheet convention for unscored plots). Quarantined rows
   listed in `qc_quarantined_plots.tsv`.
4. **Some treatments lost reps between S1 and S2.** S2_SC has 174 of
   188 treatments with all three reps (14 short); S2_LC has 89 of 102
   (13 short). Affected treatments are usable for between-rep BLUEs
   but contribute less to across-season MET.
5. **The mean × stability classifier uses Shukla's variance.** With
   only two environments per cycle, Shukla degenerates; the
   classification therefore leans on Finlay-Wilkinson slope as the
   primary stability measure. Top-mean / most-stable / niche-adapted
   tables flag this in their `rank_class` column.

## Inputs

| Path                                       | Source       | Notes                                              |
|--------------------------------------------|--------------|----------------------------------------------------|
| `../APGCORSET SEASON 1 DATA.xlsx`          | Danso 2025   | 16-column agronomic + 23-column disease per cycle  |
| `../APGCORSET DATA Season 2.xlsx`          | Danso 2025   | 52-column agronomic (incl. plant-level H1-H3, Pl1-Pl5) + 23-column disease |
| `../Coresets.xlsx`                         | Rami 2019    | T-code → canonical accession lookup                 |
| `../indiv_information.txt`                 | Rami 2019    | Country code per accession                          |

## Outputs

| Path                                            | Content                                                              |
|-------------------------------------------------|----------------------------------------------------------------------|
| `01_extract_long_format.py`                     | Workbook → long-format TSV; handles row-2 headers, S2 Avg blocks      |
| `02_design_audit_and_blues.R`                   | Alpha-lattice mixed model; BLUEs, Cullis H², generalised H²         |
| `03_gxe_met.R`                                  | Repeatability, Finlay-Wilkinson, Shukla / Wricke / ASV via `metan`, GGE biplots, mean × stability |
| `long_agronomic.tsv` / `long_disease.tsv`       | Plot-level long-format trait values                                  |
| `design_audit.tsv` / `design_connectedness.tsv` | Per-env plot / treatment / rep / block counts                        |
| `qc_quarantined_plots.tsv`                      | 5,416 plot-trait rows excluded from the fit, with reason             |
| `blues_long.tsv`                                | env × trait × treatment BLUEs and SEs                                |
| `heritability_cullis.tsv`                       | Per (env, trait): var_g, var_e, H2_cullis, H2_std                    |
| `tables/across_season_repeatability.tsv`        | Per (cycle, trait): n_geno, Pearson r, Spearman r                    |
| `tables/stability_stats.tsv`                    | Per (cycle, trait, treatment): mean_y, FW_slope, Shukla, Wi_g, ASV   |
| `tables/top_lines_per_trait.tsv`                | Top 5 by mean, most stable, most niche-adapted per trait              |
| `tables/ammi_anova_*.tsv`                       | AMMI ANOVA per (cycle, trait)                                        |
| `figures/fig_across_season_repeatability_heatmap.{png,pdf}` | Pearson r heatmap                                                    |
| `figures/fig_gge_mean_stab_*.{png,pdf}`         | GGE mean-vs-stability biplot per (cycle, trait)                      |

## Reproducibility

```sh
cd "Groundnut Core collection molecular data"
python3 phenotype_met_2026/01_extract_long_format.py
Rscript phenotype_met_2026/02_design_audit_and_blues.R   # ~3 min
Rscript phenotype_met_2026/03_gxe_met.R                  # ~1 min
```

R 4.4.2 with `data.table`, `lme4`, `emmeans`, `metan`, `ggplot2`,
`ggrepel`, `openxlsx`. Python 3 with `openpyxl`. Seed not used (the
mixed-model fit is REML; the metan stability stats are deterministic
on a fixed input).

## Key references

1. Cullis BR, Smith AB, Coombes NE. 2006. On the design of early
   generation variety trials with correlated data. *JABES* 11:381–393.
2. Piepho HP, Möhring J. 2007. Computing heritability and selection
   response from unbalanced plant breeding trials. *Genetics*
   177:1881–1888.
3. Patterson HD, Williams ER. 1976. A new class of resolvable
   incomplete block designs. *Biometrika* 63:83–92.
4. Finlay KW, Wilkinson GN. 1963. The analysis of adaptation in a
   plant breeding programme. *Aust J Agric Res* 14:742–754.
5. Shukla GK. 1972. Some statistical aspects of partitioning
   genotype-environment components of variability. *Heredity*
   29:237–245.
6. Wricke G. 1962. Über eine Methode zur Erfassung der ökologischen
   Streubreite in Feldversuchen. *Z Pflanzenzucht* 47:92–96.
7. Eberhart SA, Russell WA. 1966. Stability parameters for comparing
   varieties. *Crop Sci* 6:36–40.
8. Gauch HG. 1992. *Statistical analysis of regional yield trials:
   AMMI analysis of factorial designs*. Elsevier.
9. Yan W, Hunt LA, Sheng Q, Szlavnics Z. 2000. Cultivar evaluation and
   mega-environment investigation based on the GGE biplot. *Crop Sci*
   40:597–605.
10. Lin CS, Binns MR. 1988. A superiority measure of cultivar
    performance for cultivar × location data. *Can J Plant Sci*
    68:193–198.
11. Olivoto T, Lúcio AD. 2020. metan: an R package for multi-environment
    trial analysis. *Methods Ecol Evol* 11:783–789.

## Plot-level data cleaning (`01b_clean_long.R`, 26 Nov 2026)

**Why.** Round-4 internal review (field-trial and crop reviewers) found impossible values in the long-format data. I verified each one against the raw files before cleaning:
- disease severity scored 0 on a 1-based scale (all-zero severity plots: S1 SC 5, S1 LC 5, S2 SC 31, S2 LC 36);
- severity entries of 30 and 70;
- zero pod/seed dimensions and shelling % on otherwise-scored plots (S1: 20 LC and 24 SC plots);
- shelling % of 117.2 and 251.7;
- pod length and width swapped on 12 S2 LC plots.

These zeros entered the BLUEs. With a baseline re-run that reproduced the published values, removing only the zero-severity plots dropped the three disease GWAS top markers from −log₁₀ p 4.32 / 4.82 / 4.65 to 1.03 / 1.83 / 1.15.

**Rules.**

| Rule | Data | Change |
|---|---|---|
| A1 | Agronomic | 0 → NA for all traits except the plant-stand counts |
| A2 | Agronomic | Shelling > 100 → NA |
| A3 | Agronomic | PW > PL on a plot → values swapped |
| D1 | Disease severity | 0 or > 9 → NA. The scale is the 1–9 groundnut scale, not 1–5 as the old comment said. |
| D2 | Disease incidence | > 100 → NA |

**Files.**
- The extracted originals are kept as `long_agronomic_raw.tsv` and `long_disease_raw.tsv`.
- The cleaned files replace `long_agronomic.tsv` and `long_disease.tsv`, which every downstream script reads.
- Every change is listed in `cleaning_log.tsv` (2,067 values).

| Rule | Values changed |
|---|---|
| A1 | 1,288 (most on plots that were all-zero and already excluded downstream) |
| A2 | 2 |
| A3 | 24 (12 plots) |
| D1 | 751 zeros + 2 out-of-range entries |

**Command.**
```
Rscript 01b_clean_long.R   # log run_01b.log, sessionInfo_01b.txt
```

**Re-run.**
- Everything downstream was re-run on the cleaned data with `Aim2/_rerun_stage1.sh` (phenotype models, disease AUDPC, analysis inputs) and `Aim2/_rerun_stage2.sh` (GS, GWAS, robustness, learning curves, exploratory scans).
- Pre-cleaning outputs are archived in `Aim2/_preclean_archive_20261126/`.
- The 283 phenotyped lines are unchanged. Three lines lose pod/seed dimension and shelling phenotypes, because their only values were zeros.

**Effect on the season (G×S) results** (`phenotype_twostage_20261126`):
- Days to flower, days to maturity and plant height are unchanged.
- r_B rose for the dimension traits:
  - SC: pod length 0.53→0.75, pod width 0.25→0.66, seed length 0.34→0.62, seed width 0.25→0.44, shelling 0.22→0.54;
  - LC: pod width 0.60→0.74.
- G×S remains significant in all 16 trait × trial tests.
- S2 LC pod-width H² rose from 0.26 to 0.91 after the swap fix.
