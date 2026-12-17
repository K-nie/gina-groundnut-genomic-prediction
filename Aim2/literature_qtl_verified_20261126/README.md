# Verified literature QTL / GWAS loci: seed weight, pod weight, ELS, LLS, rust (cultivated peanut)

Compiled 2026-11-26. Purpose: a provenance-checked reference table for testing whether the Aim 2 GWAS peaks from the African panel fall on loci already published for cultivated peanut (*Arachis hypogaea*). Positional accuracy and provenance took priority over coverage. Every row records the assembly its coordinates refer to and the exact table, figure or section the value came from.

## Files

| File | Content |
|---|---|
| `literature_qtl_verified.tsv` | 165 loci, 12 columns: trait, chr, start_bp, end_bp, peak_bp, assembly, markers, population, citation, doi, where_in_paper, verification_status |
| `build_literature_qtl_table.py` | The script that writes the TSV. Every value was typed in by hand from the source text read in this session. Re-run with `python3 build_literature_qtl_table.py <out.tsv>` |

## How the sources were found and read

- Searches ran on 2026-11-26 through the Europe PMC REST search API (`/webservices/rest/search`), queried by trait keywords and by named authors (Chu, Pandey, Clevenger, Gangurde, Wang, Luo, Hake, Kayam, Zhang, Oteng-Frimpong, Achola, Condé, Ahmad), restricted to 2016-2026. Web search filled the gaps.
- Full text came as JATS XML from Europe PMC (`/webservices/rest/PMC<ID>/fullTextXML`) or from the NCBI PMC OAI-PMH endpoint (`pmc.ncbi.nlm.nih.gov/api/oai/v1/mh/?verb=GetRecord&metadataPrefix=pmc`) when Europe PMC returned HTTP 503. The XML was flattened to text (tables kept row by row), and the coordinates were read from the tables and the text.
- Citation metadata (first author, year, journal, volume, pages) was checked against Crossref (`api.crossref.org/works/<DOI>`) for every DOI in the table.
- PeanutBase QTL/GWAS pages were **not** queried in this pass.

### Read in full text (tables and text)
Pandey et al. 2017 PBJ; Shirasawa et al. 2018 FPS; Agarwal et al. 2018 PBJ; Clevenger et al. 2018 FPS; Han et al. 2018 FPS; Chu et al. 2019 FPS; Oteng-Frimpong et al. 2023 FPS; Gomis et al. 2024 FPS; Pandey et al. 2024 BMC Plant Biol; Cui et al. 2026 PCE; Zhang J et al. 2026 FPS; Shi et al. 2025 Plants; Gangurde et al. 2023 Front Genet; Gangurde et al. 2020 PBJ (NAM); Chavarro et al. 2020 G3; Luo et al. 2017 BMC Genomics; Zhou et al. 2021 FPS; Zhang S et al. 2019 BMC Plant Biol; Wang J et al. 2019 Genes; Wang Z et al. 2018 FPS (main text only); Fang et al. 2024 TAG; Alyr et al. 2020 Genes; Alyr et al. 2026 BMC Genomics (A07 context only); Hake et al. 2017 PLoS ONE; Kayam et al. 2017 FPS; Bertioli et al. 2021 PNAS (main text); Condé et al. 2023 G3 (context only, no loci).

### Abstract only (full text paywalled or not retrievable)
Chu et al. 2020 Mol Breed (DOI 10.1007/s11032-019-1082-4); Ahmad et al. 2020 3 Biotech; Gangurde et al. 2024 Phytopathology (PLLSR-1/2); Bhadragiri et al. 2026 TAG (rust; the preprints.org and Research Square copies would not load).

### Reported only second-hand (marked SECONDARY_UNVERIFIED)
Luo et al. 2018 TAG (A05 99.50-99.78 Mb, as cited by Fang et al. 2024; A07 0.06-1.54 Mb, as cited by Alyr et al. 2020); Wang Z et al. 2018 B06 119.8-128.8 Mb (as cited by Zhang S et al. 2019); "Wang et al. 2022" qSWA05.1/qSWB06.3 (Shitouqi coordinates, as cited by Fang et al. 2024).

### Found but not tabulated
Achola et al. 2023 TAG (rosette, outside the target traits); Zhao et al. 2017 FPS (SSR association, cM only); Purohit et al. 2025 BMC Genomics (MAGIC kernel grades, not extracted); Sahu et al. 2025 FPS (meta-QTL review); Wang et al. 2025 TAG (Chinese landraces, not open access); the Euphytica 2017 Hake et al. paper (exists per Crossref, 213:283, content not readable).

## verification_status codes

| Code | Meaning |
|---|---|
| VERIFIED_FULLTEXT | Position read from a table or text sentence of the full paper |
| VERIFIED_FULLTEXT_AMBIGUOUS_INTERVAL | Read from full text, but the two flanking markers sit on different chromosomes, so only one bound is usable |
| VERIFIED_FULLTEXT_OFF_TARGET | Read in full, but the trait is outside the target set (kept to settle an old citation) |
| VERIFIED_ABSTRACT_ASSEMBLY_UNVERIFIED | Position stated in the abstract; the assembly it refers to is not stated there |
| CM_ONLY / CM_ONLY_ABSTRACT | Genetic-map position only; no bp given |
| POSITION_UNVERIFIED | Locus exists, but bp positions appear only in figures or supplementary tables that were not read |
| SECONDARY_UNVERIFIED | Value taken from another paper's description; primary source not read |

## Caveats on assemblies (read before any overlap test)

1. **Coordinates were never converted between assemblies.** Rows are labelled diploid (`Aradu.Axx` / `Araip.Bxx`, V14167 / K30076, Bertioli et al. 2016), Tifrunner tetraploid (`Arahy.01-10` = A subgenome, `Arahy.11-20` = B subgenome; v1/gnm1 or gnm2 where the paper states it), Shitouqi, or cM only. Only diploid rows can be compared directly with the Aim 2 peaks.
2. Several Tifrunner-based papers cite Bertioli et al. 2019 without naming the gnm version (Chavarro 2020, Zhang S 2019, Wang J 2019, Fang 2024, Zhang J 2026). These rows say "gnm version not stated". Oteng-Frimpong 2023 names "A. hypogaea V1" for candidate-gene mining, and Shi 2025 names "Tifrunner1". Cui 2026 gives the `Tifrunner.gnm2.J5K5` path.
3. Agarwal et al. 2018: the diploid assignment rests on the marker naming (`A03_132207113`) and the Aradu/Araip gene IDs. Several of its QTL sit on a linkage group whose markers belong to another chromosome (for example the "B03" ELS QTL flanked by A03 markers). The table records the chromosome of the markers.
4. Pandey et al. 2017 aligned the bulks to a GPBD 4 pseudo-reference, built by substituting SNPs into the diploid assemblies, so the coordinates are diploid A03 coordinates.
5. Chavarro et al. 2020 LG "B06_1" carries markers with an `_A06` suffix. Their Table 3 assigns LG B06_1 to chromosome B06 (length 154.81 Mb), so these rows are labelled Arahy.16.
6. Gangurde et al. 2023 flanking markers can be tens of Mb apart (qHSW-A04.1: 33.6 vs 118.8 Mb; qHSW-A02.1: 2.0 vs 84.6 Mb). Treat those intervals as very low resolution.
7. Oteng-Frimpong et al. is dated 2023 in Crossref but sits in Front Plant Sci volume 13 (2022), article 1076744. Gomis et al. is volume 15 (2024), but Crossref dates the issue 2025.
8. Pandey 2024 A02 LLS row: the start and end are the minimum and maximum validated KASP positions, not a QTL confidence interval.

## Overlap with the Aim 2 peaks (diploid rows only; ±10 Mb scan)

| Aim 2 peak | Nearest verified same-assembly locus | Verdict |
|---|---|---|
| Seed weight Aradu.A08 ~48.3 Mb | qLLS.A08_1 44.39-48.97 Mb (Chu 2019; LLS, one season, R² 4%); qShP-A08.1 shelling % 34.85-43.24 Mb (Gangurde 2023) | No seed-weight locus. The position overlaps a minor LLS QTL only |
| Seed weight Aradu.A03 ~123.0 Mb | qELS.A03_1.1 95.28-130.98 Mb and qLLS.A03_1 95.28-131.95 Mb (Chu 2019; very wide); A. cardenasii rust/LLS block 131.6-134.66 Mb (Pandey 2017) is 8.6 Mb away | No seed-weight locus. The peak lies inside wide leaf-spot intervals and outside the cardenasii block |
| Pod weight Araip.B07 ~112.9 Mb | 100-seed-weight STA at 119,939,393 (Gangurde 2020 NAM_Tifrunner) | No overlap (7.0 Mb away) |
| Pod weight Aradu.A09 ~17.9 Mb | 100-seed-weight STA at 13,985,238 (Gangurde 2020 NAM_Florida-07) | No overlap (3.9 Mb away) |
| Pod weight Aradu.A01 ~7.06 Mb | none within 10 Mb | Novel relative to this table |
| ELS Araip.B01 ~131.2-132.1 Mb | none in diploid coordinates. Zhang J 2026 reports ELS SNPs on Arahy.11 (= B01) without bp positions; Han 2018 qLLS2016-B01 is cM only | Coordinates not comparable or not available |
| LLS Araip.B06 ~7.2 Mb | none in diploid coordinates. Cui 2026 qLLSB06-1 sits at Arahy.16 6.78-18.35 Mb (Tifrunner gnm2) | Coordinates not comparable. A liftover is needed before claiming overlap |
| LLS Araip.B08 ~124.3 Mb | none | Novel relative to this table |
| Rust Aradu.A01 ~106.4 Mb | qHSW-A01.1 100-seed weight 95.67-104.92 Mb (Gangurde 2023), 1.5 Mb short. Bhadragiri 2026 rust KASP snpAH00607 is on Ah01, position not available | No verified rust locus. The Bhadragiri marker needs its bp position (and assembly) before a comparison |

## Old hand-typed citations: verdicts

| Old entry | Finding |
|---|---|
| "Chu 2020" A05 92-105 Mb, A06 5-15 Mb seed weight | The paper exists (Mol Breed 40:6). Its population is Florida-07 × GP-NC WS 16, not Tifrunner. The abstract gives A05 **93-102 Mbp** without naming the assembly (Fang 2024 calls it A. duranensis A05). The abstract names an A06 QTL but gives no position, so "A06 5-15 Mb" is UNVERIFIED. The Tifrunner seed/pod paper is Chavarro et al. 2020 G3 (Tifrunner × NC 3033), whose A06 loci are a seed-size index (4.41-4.92 Mb) and kernel % (1.32-2.30 Mb) in tetraploid coordinates, not seed weight |
| "Pandey 2020" A03 110-135 Mb seed weight | No Pandey-led 2020 seed-weight paper was found (Europe PMC author search, 2020). Pandey's A03 locus is the rust/LLS block at 131.6-134.66 Mb (2017), and Gangurde, ..., Pandey 2020 (NAM) reports no A03 seed-weight QTL. **Wrong** |
| "Hake 2017" B05 115-130 Mb, B06 5-15 Mb | Hake et al. 2017 PLoS ONE maps test weight to LG B02 (0-54.14 cM) and pod width to A05 (cM). It reports no B05/B06 locus and no bp at all. **Not supported** (the Euphytica 2017 Hake paper exists but could not be read) |
| "Kayam 2017" A05 108-112 Mb | Kayam et al. 2017 FPS fine-maps **branching habit** to B05 145.55-146.65 Mb (diploid). It has no seed-weight locus. **Wrong** |
| "Wang 2019" A06 5-15 Mb pod weight | Wang J et al. 2019 Genes reports 100-pod-weight peaks on Arahy.07, .15, .18 and .19 only. Wang Z et al. 2018 FPS keeps its QTL positions in supplementary tables. No A06 5-15 Mb pod-weight locus was found. **Not supported** |
