# 03_build_xlsx.py
# Author: Benjamin Narh-Madey
# Supplementary Tables S1-S18 as one workbook: a Contents sheet, then one sheet per
# table, read from the .tsv files written by 01_build_supplementary_tables.R (S1-S3)
# and 04_build_supplementary_S4_S16.R (S4-S16), then checked cell for cell.
# Run from this folder: python3 03_build_xlsx.py
import csv
from openpyxl import Workbook, load_workbook
from openpyxl.styles import Font, Alignment

TITLES = {
    "S1": "Within- and cross-subspecies genomic prediction, paired and within-trial designs, corrected resampled t-test",
    "S2": "Single-trait cross/within accuracy ratios, paired design",
    "S3": "Exploratory association scans (Supplementary Note 2)",
    "S4": "Pooled versus within-subspecies training sets on matched folds",
    "S5": "Within- versus cross-subspecies prediction under BayesB, RKHS and GBLUP on non-admixed lines",
    "S6": "Linkage-disequilibrium phase consistency by distance between markers",
    "S7": "Single-trial variance components and entry-mean heritability",
    "S8": "Two-season variance components, type-B genetic correlation, interaction test and rank retention",
    "S9": "Genome-wide null thresholds under three subspecies codings",
    "S10": "Top-marker robustness checks and allele effects by subspecies",
    "S11": "Curated published QTL for seed size, pod size and foliar disease",
    "S12": "Learning curves, Daetwyler fits and break-even cycle-length ratios for seed and pod weight",
    "S13": "Reaction-norm model against the main-effect model (CV1, CV2)",
    "S14": "Multi-trait prediction of season-2 seed and pod weight",
    "S15": "Genetic correlations among foliar diseases and seed weight",
    "S16": "Trait-aware core against the published GINA core and random cores",
    "S17": "Phenotype means by trait, season and trial",
    "S18": "AMOVA of marker variance among clusters and programmes",
    "S19": "Top BLINK and FarmCPU markers per trait, with Bonferroni status and subspecies allele-frequency difference",
    "S20": "Pairwise identity-by-state distance and predicted progeny variance by cluster pair",
    "S21": "Gene context for the markers crossing the Bonferroni threshold in the multi-locus scans",
}
IDS = list(TITLES)
OUT = "Supplementary_Tables_S1-S21.xlsx"

def num(x):
    try: return int(x)
    except ValueError:
        try: return float(x)
        except ValueError: return x

def rows_of(t):
    return list(csv.reader(open(f"Supplementary_Table_{t}.tsv"), delimiter="\t"))

wb = Workbook(); ws = wb.active; ws.title = "Contents"
ws.append(["Sheet", "Title", "Rows"])
for t in IDS: ws.append([t, TITLES[t], len(rows_of(t)) - 1])
ws.append([]); ws.append(["", "C1, hypogaea; C2, fastigiata; C3, Precol (K = 3 sNMF clusters). LC, long-cycle trial; SC, short-cycle trial; S1, S2, seasons. "
                          "Column keys are given in the Supplementary Information."])
for c in ws[1]: c.font = Font(bold=True)
ws.column_dimensions["B"].width = 100
for t in IDS:
    sh = wb.create_sheet(t)
    for i, r in enumerate(rows_of(t)):
        sh.append(r if i == 0 else [num(v) for v in r])
    for c in sh[1]: c.font = Font(bold=True); c.alignment = Alignment(wrap_text=True)
    sh.freeze_panes = "A2"
wb.properties.creator = wb.properties.lastModifiedBy = "Benjamin Narh-Madey"
wb.properties.title = "Supplementary Tables S1-S18"
wb.save(OUT)

wb2 = load_workbook(OUT); bad = 0
for t in IDS:
    rows = rows_of(t)
    got = [[("" if v is None else v) for v in r] for r in wb2[t].iter_rows(values_only=True)]
    assert len(got) == len(rows), t
    for r, g in zip(rows, got):
        for a, b in zip(r, g):
            if (num(a) if a != "" else "") != b and str(num(a)) != str(b): bad += 1
    print(t, len(rows) - 1, "rows")
print("mismatches:", bad)
