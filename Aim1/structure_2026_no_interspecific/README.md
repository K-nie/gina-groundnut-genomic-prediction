# Aim 1, sub-section 1b — population structure WITHOUT the 111 interspecific Senegalese lines (n = 938)

Author: Benjamin Narh-Madey
Date: 2026-08-27 (run); README 2026-10-23

Position in the project: sensitivity re-analysis of the main structure run
(`../structure_2026/`, n = 1,049). It does not replace the main run; it tests
how robust the main K = 3 result is to one co-author-flagged set of accessions.

## What this step does and why

Co-author Daniel Fonceka (manuscript comment id = 14) asked us to discard the
111 "Precol" interspecific Senegalese breeding lines — lines derived from
biparental crosses between cultivated *A. hypogaea* and wild *Arachis* and bred
in the ISRA/Senegal programme — and re-examine population structure, "to have a
better vision of the breeding pool managed by breeders in Senegal." His specific
claim: *once that interspecific set is removed, the remaining Senegalese
germplasm folds into the broader West and East African diversity rather than
forming a Senegal-specific pool.*

In the main run those 111 lines are exactly cluster C3 at K = 3 (all 111
Senegalese, no other country contributes a member — see
`../structure_2026/` README and `cluster_by_country_K3.tsv` there). This script
removes them and re-runs sNMF (Frichot et al. 2014) ancestry inference on the
remaining 938 accessions, so we can ask (a) whether the cultivated germplasm
still carries K = 3 structure, and (b) where the 60 remaining cultivated
Senegalese accessions land.

## Inputs

| Path | Role |
|------|------|
| `../reproducibility_2026/genotfinal.rds` | QC-clean dosage matrix (1,049 accessions × 8,429 markers; `$genotfinal`, `$accessions`, `$markers`) |
| `../structure_2026/Q_K3.tsv` | main-panel K = 3 Q-matrix, used to define C3 membership (dominant cluster = 3) |
| `../../indiv_information.txt` | country code per accession (prefix map in script; `Ng` → Niger) |

Drop/keep sets written by the script:
- `dropped_C3_111.tsv` — 111 accessions, **all Senegal** (enforced by a
  `stopifnot(all(c3_country == "Senegal"))` guard; the run passed it).
- `kept_938.tsv` — the 938 retained accessions with country.

## Exact command

```sh
cd "Groundnut Core collection molecular data"
Rscript Aim1/structure_2026_no_interspecific/01_snmf_no_interspecific.R
```

Key parameters (hard-coded in the script):
- `SEED = 20260604`, `KMAX = 10` (K = 2..10), `REPS = 5` replicates per K
- `snmf(..., entropy = TRUE, alpha = 10, CPU = cores-1, seed = 20260604)`
  (`alpha = 10` = LEA default regularisation, same as the main run)
- Cross-entropy is the K-selection criterion. Two rules are reported:
  `K_min_mean_ce` (K with the lowest mean CE) and `K_elbow`, defined in-script
  as the K with the **single largest drop in mean CE from the previous K**
  (`which.min(diff(mean_ce))`). This is a largest-drop rule, not a
  curvature/kink detector — relevant to the caveat below.

Reduced panel after dropping C3: **938 accessions × 8,429 markers**. No markers
became monomorphic in the reduced panel, so all 8,429 markers were retained
(the script's monomorphic-drop branch did not fire — confirmed in `run_snmf.log`,
"reduced panel: 938 x 8429").

## Outputs (this directory)

| File | Content |
|------|---------|
| `dropped_C3_111.tsv`, `kept_938.tsv` | the 111 removed / 938 kept accessions + country |
| `snmf_input.geno`, `snmf_input.snmf/`, `snmf_input.snmfProject` | LEA project (loci × individuals; 9 = missing) |
| `crossentropy.tsv`, `bestrun_per_K.tsv` | CE per (K, rep); best rep + mean/sd CE per K |
| `chosen_K.txt` | `K_min_mean_ce = 10`, `K_elbow = 3`, seed, note |
| `Q_K2.tsv` … `Q_K7.tsv` | Q matrices at the best rep per K |
| `cluster_by_country_K2.tsv` … `K7.tsv` | dominant-cluster × country count matrices |
| `run_snmf.log` | full sNMF run log |

## Key results

**K selection — the K = 3 elbow is marginal in the cultivated-only panel.**
Mean cross-entropy per K (this run): K2 0.3933, K3 0.3671, K4 0.3421, K5 0.3251,
falling smoothly to K10 0.2650. The per-step improvements are:

| step | ΔCE (this run, n = 938) | ΔCE (main run, n = 1,049) |
|------|------------------------:|--------------------------:|
| K2 → K3 | **−0.0262** | **−0.0452** |
| K3 → K4 | −0.0250 | −0.0233 |
| K4 → K5 | −0.0170 | −0.0213 |

Removing the 111 interspecific lines roughly halves the K2 → K3 improvement
(−0.045 → −0.026) and collapses it to a near-tie with the K3 → K4 improvement
(−0.025). `K_elbow` is still returned as 3, but by a margin of only ~0.0012 CE
over K = 4 — i.e. the largest-drop rule barely distinguishes K = 3 from K = 4.
The sharp, unambiguous K = 3 elbow in the main panel was therefore substantially
driven by the divergent interspecific set. In the cultivated germplasm the
structure is weaker and more clinal: the dominant, robust axis is the **K = 2**
subspecies split; K = 3 adds a soft subdivision, not a cleanly separated third
pool. `K_min_mean_ce = 10` is a monotone-CE artefact (CE never bottoms out in
K = 2..10) and is not biologically meaningful at this panel size — same as the
main run.

**What the three clusters are (K = 3, dominant-cluster × country).**
- **Cluster 1** — Uganda 109, Ghana 1 36, Senegal 35, Malawi 26, Mozambique 25,
  Zambia 25, Togo 19, Ghana 2 14, Mali 10, Niger 2. Uganda-led, East + Southern
  African, low Sahel. Corresponds to the large-seeded subsp. *hypogaea*
  (Virginia/runner) pool — the same Cluster 1 as the main run.
- **Cluster 2** — Mali 53, Togo 46, Uganda 29, Malawi 23, Ghana 1 17,
  Ghana 2 16, Zambia 12, Niger 9, Mozambique 7, Senegal 5. West African
  (Mali/Togo-led) subsp. *fastigiata* (Spanish-type).
- **Cluster 3** — Niger 88, Mozambique 67, Uganda 61, Ghana 2 42, Malawi 32,
  Togo 34, Mali 31, Zambia 26, Ghana 1 19, Senegal 20. Niger/Sahel-led, drawn
  across many countries; reads as a second *fastigiata* subdivision
  (Valencia/Sahelian-leaning) rather than a geographically clean pool.

So after the interspecific set is removed, K = 3 is **subspecies split (hypogaea
C1 vs fastigiata) + a soft geographic subdivision within the fastigiata pool
(C2 West vs C3 Sahel)** — not the clean three-way (hypogaea / fastigiata /
Senegal-lineage) of the main panel.

**The 60 remaining cultivated Senegalese spread across all three clusters.**
Of the 60 Senegalese accessions in the kept set (Q_K3 dominant-cluster):
Cluster 1 = 35, Cluster 2 = 5, Cluster 3 = 20. No cluster is Senegal-specific;
Senegal is a minority in each. 26 of the 60 are admixed (max Q < 0.7), and the
Cluster-3-assigned Senegalese are the least confidently assigned (mean max
Q ≈ 0.67). This **supports Fonceka's claim**: with the interspecific lines
removed, the Senegal-only lineage disappears and the remaining Senegalese
accessions fold into the continental diversity — a majority (35/60, 58 %) into
the East/Southern-African large-seeded pool (Cluster 1) and the rest (25/60)
into the West/Sahel fastigiata pools (C2 + C3).

## Caveats

1. **The K = 3 elbow is marginal, not robust (see table above).** Report K = 3
   from this run as *weakly preferred*; K = 2 (the subspecies split) is the
   defensible dominant structure and K = 4 is essentially tied with K = 3 under
   the largest-drop rule. Do not present the cultivated-panel K = 3 as a sharp
   optimum.
2. **Subspecies / market-type labels are inferred from country geography here,
   not from a passport cross-tab.** This run's outputs carry only country
   (the subspecies/market cross-tabs exist only for the 300-set in the main run).
   The hypogaea / fastigiata reading of the clusters is consistent with the
   main-run 300-set cross-tab but is not independently re-derived in this folder.
3. **Senegalese assignments are frequently admixed** (26/60 with max Q < 0.7),
   especially into Cluster 3. The "folds into broader diversity" reading is
   reinforced by this (they are blended, not a tight separate group), but
   per-accession cluster labels for these 60 should be treated as soft.
4. **`alpha = 10`** (LEA default) as in the main run; a sensitivity pass at
   `alpha = 1` would tighten the Q distributions.
5. **Country coding:** `Ng` is mapped to **Niger** (not Nigeria) per the
   reviewer correction noted in the main-run RDA re-analysis; applied here too.

## Tool versions

R + `LEA` (sNMF; Frichot et al. 2014) and `data.table`. The main-run README
(`../structure_2026/README.md`) records **R 4.4.2** with `LEA` (Bioconductor)
and `data.table`; this sensitivity run used the same environment. Exact `LEA`
and R build strings are **not independently recorded in this run's log**
(`run_snmf.log` has no version banner) — treat the R 4.4.2 / LEA pin as
inherited from the sibling run, to be confirmed from `sessionInfo()` before it
is lifted into Methods.

## Key reference

Frichot E, Mathieu F, Trouillon T, Bouchard G, François O. 2014. Fast and
efficient estimation of individual ancestry coefficients. *Genetics*
196:973–983.
