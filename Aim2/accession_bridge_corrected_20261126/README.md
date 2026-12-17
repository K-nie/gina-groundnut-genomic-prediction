# Corrected trial-entry → genotype bridge

Author: Benjamin Narh-Madey · Run: 26 Nov 2026

## Why
Every phenotype–genotype analysis joins the Ghana trial entries (treatment codes T1…T192 in SC, T1…T108 in LC) to the genotyped GINA accessions through `Aim2/gs_feasibility_2026/accession_bridge.tsv`. That bridge matched on a normalised name key with a fuzzy-substring fallback.

Many shared varieties (55-437, Fleur 11, 73-30, JL-24, ICGV lines, etc.) were nominated by several programmes, and the genotyped panel holds a separate version from each programme. Condé et al. (2023) show these versions can differ genetically (e.g. three divergent versions of 55-437). The key match ignored the programme prefix, so several trial entries were joined to another programme's version, and two fuzzy matches were simply wrong.

## Rule
A match is kept only if the programme prefix of the trial entry (MAL, NIG, SEN, GHA, GHALL, OUG, MWI, MZG, ZAM, TOG) agrees with the programme of the genotyped accession (Ml, Ng, Sn, Gh1, Gh2, Ug, Mlw, Mz, Zam, Tg).
- If the panel holds the same variety from the trial entry's programme, the match is re-pointed to it.
- If it does not, the entry is left unmatched.
- Unprefixed trial names keep their original match unless shown wrong.

## Changes (`bridge_changes.tsv`)
- 25 entries re-pointed to the same-programme version. Examples: SC T128 MAL-55-437 → Ml-93 (was Ng-91); SC T79 SEN-55-437 → Sn-1 (was Ng-91); SC T144 MAL-FLEUR 11 → Ml-92 (was Sn-2).
- 3 entries unmatched because no same-programme version was genotyped: SC T109 Nig-ICGV 15046, LC T82 Sen-ICGV SM 10034, SC T36 MAL-ICGVIS 13827.
- 2 wrong fuzzy matches unmatched:
  - LC T30, an unprefixed "69-101", had been joined to Mz-101 NPP 13006. The Senegalese 69-101 is a separate trial entry (T22).
  - SC T10 "GHA-L27" had been joined to Sen-PrecoL27. This was the only Precol line in the phenotyped set; no Ghanaian L27 is genotyped.

## Result
- Matched entries: LC 103 → 101; SC 186 → 183. No two entries now map to the same genotype.
- 283 distinct genotyped lines have phenotypes (101 LC, 183 SC; one genotype is in both cycles). None is a Precol (C3) line.
- Subspecies × cycle (K = 3 sNMF): LC 81 C1 / 20 C2; SC 17 C1 / 166 C2.

## Files
`01_correct_bridge.R`, `accession_bridge_corrected.tsv` (column `geno_name_corrected`), `bridge_changes.tsv`, `run.log`.

## Reproduce
```sh
Rscript Aim2/accession_bridge_corrected_20261126/01_correct_bridge.R
```

## LC T12 added (2 Dec 2026)
- LC T12 was missing from the original bridge because its season-1 trial name has a zero in place of the letter O ("0UG-ICGV SM 10034"; season 2 "OUG-ICGV SM 10034"). Same programme (Uganda), one genotyped version: joined to `Ug-129_Oug-ICGV SM 10034` (block at the end of `01_correct_bridge.R`).
- LC T39 stays unmatched. Its name became a time value in both seasons ("3 days, 1:33:00", "73:33v"), consistent with 73-33, but the LC trial already holds the genotyped Senegalese 73-33 as T100 (`Sn-3_Sen-73-33`). Joining T39 to it would enter one genotype twice in one trial, and T39 flowered earlier than T100 in S1 (DFF mean 30.7 vs 33.7 days, `phenotype_met_2026/long_agronomic.tsv`). It is most likely another programme's ungenotyped 73-33.
- Result now: LC 102 matched entries, SC 183; 284 distinct genotyped lines (LC 82 C1 / 20 C2; SC 17 C1 / 166 C2). T12 has disease scores only (its agronomic plots were unscored).
- Pre-change outputs of every downstream folder: `Aim2/_preT12_archive_20261202/`. Driver: `Aim2/_rerun_stage3_T12.sh` (logs `run_t12_*.log`).
