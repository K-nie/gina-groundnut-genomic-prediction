# RDA (GEA) correction — Niger climate + absolute latitude (2026-10-20)

## Why
Reviewer/method audit (math-stats-referee) found two faults in `07_gea_rda.R`:
1. **Niger mislabelled "Nigeria"** in `country_lookup` (Ng/Nig → "Nigeria") and in the hardcoded
   climate table, with rainfall = 890 mm. The panel is Niger (verified: Condé/GINA nine-country list;
   ICGV-IS Sahelian series; accession "EL-MARADI" = Maradi, Niger). Niger's peanut belt is far drier.
2. **Signed latitude** was passed where Methods state "absolute latitude".
Also the omnibus test used only 99 permutations (p floored at 0.01).

## What changed
- `Ng`/`Nig` → **Niger**; climate row Niger = rainfall **450 mm**, mean_temp **28 °C**, latitude **13.8 °N**
  (Sahelian peanut belt, Maradi/Niamey/Zinder region).
- Latitude entered as **absolute** values for all countries.
- Permutations **99 → 999**.
- Inputs unchanged: `genotfinal.rds`, `Q_K3.tsv` (K=3 ancestry conditioning), 2,000-marker subsample (seed 20260608).

## Result (constrained marker variance after conditioning on K=3 ancestry; 811 accessions)
| run | climate-explained var (constrained/total) | omnibus p | F |
|---|---|---|---|
| ORIGINAL reproduction (Nigeria 890 mm, signed lat, 99 perm) | 1.50 % | 0.01 (99-perm floor) | 8.42 |
| **CORRECTED (Niger 450 mm, abs lat, 999 perm)** | **1.48 % (≈1.5 %)** | **0.001** | 8.34 |

**Conclusion is robust:** correcting Niger barely moves the estimate (1.50 % → 1.48 %); the residual climate
signal is small either way. The p improves to 0.001 with 999 permutations. Manuscript updated from
"1.4 %, p = 0.01" to "1.5 %, p = 0.001"; Methods §6.7 rewritten from "WorldClim 30-arcsec raster at 811
coordinates" to the true **country-level** climate means (9 levels), absolute latitude, 999 permutations.

## Reproduce
`Rscript Aim1/structure_2026/07b_gea_rda_niger_corrected.R`
