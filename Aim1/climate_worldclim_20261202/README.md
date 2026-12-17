# Country climate from WorldClim and the partial RDA (2 Dec 2026)

## Question
Is genotype associated with the climate of the country of origin once ancestry is accounted for? This replaces the country climate values in `Aim1/review_reanalysis_20261126/01_review_reanalysis.R` (section 3), which were typed in by hand with no recorded source, with values computed from a cited dataset. Used in manuscript §2.11, §3.1 and Supplementary Note 3.

## Inputs
- WorldClim v2.1 bioclimatic variables, 10 arc-minute, 1970–2000 normals (Fick SE, Hijmans RJ 2017, Int J Climatol 37:4302–4315, doi:10.1002/joc.5086). Downloaded from geodata.ucdavis.edu as `data/wc2.1_10m_bio.zip` (md5 d89eaf0e52991b11bb65030845657b93); only `wc2.1_10m_bio_1.tif` (annual mean temperature) and `wc2.1_10m_bio_12.tif` (annual precipitation) are extracted and used.
- Country borders: Natural Earth 1:50m via `rnaturalearth::ne_countries(scale = 50)` (rnaturalearth 1.2.0, rnaturalearthdata 1.0.0).
- Genotypes: `Aim1/reproducibility_2026/genotfinal.rds` (1,049 accessions, 8,429 SNPs). Ancestry: `Aim1/structure_2026/Q_K3.tsv`. Country of origin: `indiv_information.txt` (programme codes Gh1/Gh2 → Ghana, etc.).

## Method
- Per country, the rain-fed groundnut zone is the set of grid cells inside the border with annual rainfall ≥ 400 mm (below this rain-fed groundnut is not grown; this removes the Saharan north of Mali and Niger). Rainfall, temperature and absolute latitude are cell-area-weighted means (`terra::cellSize`) over that zone. Sensitivity: whole-country means with no mask.
- Partial RDA (vegan): 2,000 random SNPs (mean-imputed, monomorphic columns dropped) ~ scaled climate + Condition(Q1, Q2, Q3); `set.seed(20261126)`, the same SNP draw as the earlier analysis. Two tests: vegan's accession-level permutation (999), which is anti-conservative here, and a country-level permutation (999 random reorderings of the nine country climate rows), the valid test because climate has only nine distinct values.
- `01_country_climate_and_rda.R` computes the climate table and runs the country permutations by refitting the full RDA each time (about 12 s per fit, so several hours).
- `02_country_perm_fast.R` computes the same country-permutation statistic in closed form (climate = country indicators × 9 × 3 table, so the constrained sum of squares reduces to 9 × 9 algebra on ancestry-residualised genotypes). It reproduces script 01's random-number stream, so its permutations are the same, and it stops unless the closed form matches vegan to 1e-8 on the observed fit and on three fixed permutations. It ran in 4 min. The manuscript numbers come from this script.

## Results
`country_climate_worldclim.tsv` (rain-fed zone): rainfall 511 mm (Niger) to 1,210 mm (Ghana); mean temperature 21.2 °C (Zambia) to 28.5 °C (Niger). Whole-country rainfall differs only for Niger (146 mm), Mali (303 mm) and Senegal (661 mm).

`rda_all1049_worldclim_fast.tsv`:

| Climate | % variance constrained | F | p (accessions) | p (countries) |
|---|---|---|---|---|
| Rain-fed zone (primary) | 1.39 | 9.35 | 0.001 | 0.536 |
| Whole country | 1.56 | 10.55 | 0.001 | 0.296 |

The earlier hand-typed values gave 1.79% and country-level p = 0.13. Conclusion unchanged: no evidence of a climate association beyond ancestry.

## Reproduce
```sh
cd "Aim1/climate_worldclim_20261202"
Rscript 01_country_climate_and_rda.R > run.log 2>&1     # climate table (+ slow RDA)
Rscript 02_country_perm_fast.R > run_02.log 2>&1        # RDA, closed-form country permutations
```

## Software
R 4.4.2; terra 1.9-27, sf 1.1-0, rnaturalearth 1.2.0, rnaturalearthdata 1.0.0, vegan 2.7-3, permute 0.9-10, data.table 1.18.2.1 (`sessionInfo.txt`, `sessionInfo_02.txt`).

## Caveats
- One climate value per country is coarse; within-country variation (e.g. Senegal's north–south rainfall gradient) is ignored, and accession collection sites are not known.
- The 400 mm cut-off is a round agronomic threshold, not fitted; the whole-country sensitivity brackets its effect.
- The country-level test has only 9! = 362,880 distinct permutations and little power with nine units.

## Cross-check (2 Dec 2026)
The slow script 01 finished (exit 0). Its `rda_all1049_worldclim.tsv` is identical to `rda_all1049_worldclim_fast.tsv` on every shared column (`all.equal` TRUE): same % constrained, F, accession-level p and country-level p (0.536 and 0.296), confirming that the closed form and the reproduced random-number stream are exact.

## Exact country-level p and the no-Precol check (14 Dec 2026, review round 8)

**Why.** The round-8 math-stats referee pointed out that the country-level p was a Monte Carlo estimate from 999 random orderings, not an exact value. With nine countries there are only 9! = 362,880 orderings, so all of them can be enumerated. Fonceka (comment 5) also asked for analyses to be repeated without the interspecific Precol lines.

**Changes.**
- `02_country_perm_fast.R` and the new `03_country_perm_no_precol.R` enumerate all 9! orderings of the country climate rows, using the same closed-form statistic, and report `p_country_exact` = share of orderings with SS ≥ observed (the identity ordering included). The 999-draw estimate is kept as `p_country_mc999`. The earlier 999-draw output is archived as `rda_all1049_worldclim_fast_mc999_20261202.tsv`.
- `03_country_perm_no_precol.R` drops every accession whose name contains "precol", case-insensitive. That removes 114 accessions, per `run_03.log`, and leaves 935. It then repeats the rain-fed-zone and whole-country tests. Paths are relative (`P <- normalizePath(file.path("..", ".."))`), and the vegan cross-check `stopifnot`s are kept.

**Commands** (from this folder):
```sh
Rscript 02_country_perm_fast.R > run_02_exact.log 2>&1
Rscript 03_country_perm_no_precol.R > run_03.log 2>&1
```

**Results.**

| Accessions | Climate | % constrained | F | p (accession perm.) | p (country, exact) | p (country, 999 draws) |
|---|---|---|---|---|---|---|
| 1,049 | rain-fed zone (≥ 400 mm) | 1.387 | 9.35 | 0.001 | 0.519 | 0.536 |
| 1,049 | whole country | 1.560 | 10.55 | 0.001 | 0.324 | 0.296 |
| 935 (no Precol) | rain-fed zone | 1.321 | 7.57 | 0.001 | 0.549 | 0.557 |
| 935 (no Precol) | whole country | 1.450 | 8.33 | 0.001 | 0.361 | 0.332 |

Outputs: `rda_all1049_worldclim_fast.tsv`, `rda_noPrecol_worldclim.tsv`, `sessionInfo_03.txt`.

**Caveats.**
- Each accession carries the climate of its nominating programme's country. That is where the line is bred or grown, not necessarily where it originated.
- With nine countries the test has little power. The referee's run put the expected constrained share of between-country variance under permutation at about 37.5%, against 37.1% observed. That figure was not re-run here. Read the null as inconclusive, not as evidence of no climate effect.
- Earlier sections of this README that call the 999-draw p "exact" are superseded by this section.
