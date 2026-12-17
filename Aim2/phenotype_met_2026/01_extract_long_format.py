#!/usr/bin/env python3
# 01_extract_long_format.py
# Author: Benjamin Narh-Madey
#
# Read the two APGCORSET workbooks (Season 1 + Season 2), pull plot-level
# phenotype rows out of the four sheets in each, harmonise column names,
# and write a single tidy long-format TSV per workbook.
#
# Findings from prior probe:
#   - S1 Shortcycle (578 x 16), S1 Longcycle (326 x 16): header on row 2.
#     Traits: DFF, DFPF, DM, PHM, PL, PW, SL, SW, Plt Pd wgt, Plt sd wgt, SHP%.
#   - S2 Shortcycle / Longcycle (578 / 326 x 52): header on row 2 with
#     merged "group" headers on row 1. Includes individual-plant replicates
#     (H1-H3, Pl1-Pl5, Pw1-Pw5, Sl1-Sl5, Sw1-Sw5) each with an Avg column;
#     also DFF, D50%F, DM, Plant Std @E/@M, Dried Haulm Wgt/Pl, Plot Pod Wgt,
#     Plot Sd wgt, 100 Pods Wgt, 100 Sd wgt, SH%.
#   - S1 and S2 Ds.SC / Ds.LC (577 / 325 x 23): header on row 1.
#     ELS / LLS / RS at F (first flowering), S (mid), E (end), each as _SV
#     (severity) and _INC (incidence) -> 18 trait columns + 5 ID columns.
#
# Strategy:
#   - Use the *Avg* (plant-mean) columns from S2 for plant-level traits
#     (Height, Pod length, Pod width, Seed length, Seed width) so the trait
#     metric is comparable to S1 single-value entries.
#   - Keep S2 Plot-level traits (Plot Pod Wgt, Plot Sd wgt) and 100-seed/pod
#     weights as their own traits.
#   - Disease traits stay on their own sheets; emit them in a separate file
#     so the GxE pipeline can choose to fold them into the main TSV or not.
#   - Quarantine accession-name casualties (Excel time strings like
#     "3 days, 1:33:00", "73:33v"). Flag T-codes that pair with garbage
#     names so the downstream design audit can decide what to do.

import json
import re
from pathlib import Path
import openpyxl

DATA = Path('.')
OUT  = DATA / 'phenotype_met_2026'
OUT.mkdir(exist_ok=True)

# Trait-column maps. Keys are canonical trait names; values are
# (sheet_header_in_S1, sheet_header_in_S2_or_None).
AGRONOMIC_TRAITS = [
    # canonical, S1 header,        S2 header
    ('DFF',           'DFF',           'DFF'),
    ('DFPF',          'DFPF',          None),       # S1 only
    ('D50pcF',        None,            'D50%F'),    # S2 only
    ('DM',            'DM',            'DM'),
    ('PHM_cm',        'PHM',           'Avg'),      # S2: Avg of H1-H3 in Height block
    ('PL_mm',         'PL',            'Avg'),      # S2: Avg of Pl1-Pl5 in Pod-length block
    ('PW_mm',         'PW',            'Avg'),      # S2: Avg of Pw1-Pw5 in Pod-width block
    ('SL_mm',         'SL',            'Avg'),      # S2: Avg of Sl1-Sl5 in Seed-length block
    ('SW_mm',         'SW',            'Avg'),      # S2: Avg of Sw1-Sw5 in Seed-width block
    ('PlantPodWgt',   'Plt Pd wgt',    None),       # S1 only (single value)
    ('PlantSeedWgt',  'Plt sd wgt',    None),       # S1 only
    ('PlotPodWgt_g',  None,            'Plot Pod Wgt(g)'),
    ('PlotSeedWgt_g', None,            'Plot Sd wgt(g)'),
    ('Hundred_PodWgt_g',  None,        '100 Pods Wgt(g)'),
    ('Hundred_SeedWgt_g', None,        '100 Sd wgt(g)'),
    ('SHpct',         'SHP(%)',        'SH%'),
    ('PlantStdE',     None,            'Plant Std@E'),
    ('PlantStdM',     None,            'Plant Std@M'),
    ('DriedHaulmWgt', None,            'Dried Haulm Wgt/Pl'),
]

# Header aliases across the four sheets
LC_ALIASES = {
    'Treatment':       ['Treatment', 'Treatments'],
    'Accession':       ['Accession', 'Accessions'],
    'Plot':            ['PlotNum', 'Plot'],
    'Plt Pd wgt':      ['Plt Pd wgt', 'PltPod wgt(g)'],
    'Plt sd wgt':      ['Plt sd wgt', 'Plt seed wgt(g)'],
    'Plot Pod Wgt(g)': ['Plot Pod Wgt(g)'],
    'Plot Sd wgt(g)':  ['Plot Sd wgt(g)'],
}

EXCEL_TIME_PATTERN = re.compile(r'^\d{1,3}:\d{2}', re.IGNORECASE)
DAYS_TIME_PATTERN  = re.compile(r'days?,', re.IGNORECASE)

def is_garbage_accession(value):
    if value is None:
        return True
    s = str(value).strip()
    if not s:
        return True
    if EXCEL_TIME_PATTERN.match(s) or DAYS_TIME_PATTERN.search(s):
        return True
    return False

def read_sheet(wb_path, sheet_name, header_row):
    wb = openpyxl.load_workbook(wb_path, read_only=True, data_only=True)
    ws = wb[sheet_name]
    rows = list(ws.iter_rows(values_only=True))
    if not rows:
        return [], []
    header = [str(c).strip() if c is not None else '' for c in rows[header_row - 1]]
    body = [list(r) for r in rows[header_row:]]
    return header, body

def header_to_index(header):
    # Map every header to its first occurrence index; for repeated empty
    # strings, keep the last index seen.
    idx = {}
    for i, h in enumerate(header):
        if h:
            idx.setdefault(h, i)
    return idx

def header_to_indices_with_dupes(header):
    # For sheets like S2 with multiple "Avg" columns under different blocks,
    # we need the i-th occurrence. Return a dict of header -> [i1, i2, ...].
    idx = {}
    for i, h in enumerate(header):
        if h:
            idx.setdefault(h, []).append(i)
    return idx

def extract_s1_agronomic(wb_path, sheet_name, cycle_label, season_label):
    header, body = read_sheet(wb_path, sheet_name, header_row=2)
    if not header:
        return []
    hidx = header_to_index(header)
    # Resolve aliases
    def hi(name):
        if name in hidx: return hidx[name]
        for alias in LC_ALIASES.get(name, []):
            if alias in hidx: return hidx[alias]
        return None
    cols = {
        'Treatment': hi('Treatment'),
        'Accession': hi('Accession'),
        'Rep':       hi('Rep'),
        'Block':     hi('Block'),
        'Plot':      hi('Plot') or hi('PlotNum'),
    }
    trait_cols = {}
    for canonical, s1h, _ in AGRONOMIC_TRAITS:
        if s1h is None:
            continue
        if s1h in hidx:
            trait_cols[canonical] = hidx[s1h]
        elif s1h in LC_ALIASES:
            for alias in LC_ALIASES[s1h]:
                if alias in hidx:
                    trait_cols[canonical] = hidx[alias]
                    break
    out = []
    for row in body:
        # Skip totally empty rows
        if all(c is None or str(c).strip() == '' for c in row):
            continue
        treatment = row[cols['Treatment']] if cols['Treatment'] is not None else None
        accession = row[cols['Accession']] if cols['Accession'] is not None else None
        rep       = row[cols['Rep']] if cols['Rep']       is not None else None
        block     = row[cols['Block']] if cols['Block']   is not None else None
        plot      = row[cols['Plot']] if cols['Plot']     is not None else None
        garbage   = is_garbage_accession(accession)
        for canonical, ci in trait_cols.items():
            value = row[ci]
            out.append({
                'season':       season_label,
                'cycle':        cycle_label,
                'sheet':        sheet_name,
                'treatment':    str(treatment) if treatment is not None else '',
                'accession':    '' if accession is None else str(accession).strip(),
                'accession_garbage': int(garbage),
                'rep':          rep,
                'block':        block,
                'plot':         plot,
                'trait':        canonical,
                'value':        value,
            })
    return out

def extract_s2_agronomic(wb_path, sheet_name, cycle_label, season_label):
    header, body = read_sheet(wb_path, sheet_name, header_row=2)
    if not header:
        return []
    hidx        = header_to_index(header)
    hidx_dupes  = header_to_indices_with_dupes(header)
    # The four S2 blocks with Avg columns appear in this canonical order:
    #   Height block        -> 1st 'Avg'
    #   Pod length block    -> 2nd 'Avg'
    #   Pod width block     -> 3rd 'Avg'
    #   Seed length block   -> 4th 'Avg'
    #   Seed width block    -> 5th 'Avg'
    avgs = hidx_dupes.get('Avg', [])
    avg_map = {}
    if len(avgs) >= 5:
        avg_map['PHM_cm'] = avgs[0]
        avg_map['PL_mm']  = avgs[1]
        avg_map['PW_mm']  = avgs[2]
        avg_map['SL_mm']  = avgs[3]
        avg_map['SW_mm']  = avgs[4]
    def hi(name):
        if name in hidx: return hidx[name]
        for alias in LC_ALIASES.get(name, []):
            if alias in hidx: return hidx[alias]
        return None
    cols = {
        'Treatment': hi('Treatment'),
        'Accession': hi('Accession'),
        'Rep':       hi('Rep'),
        'Block':     hi('Block'),
        'Plot':      hi('Plot'),
    }
    trait_cols = {}
    for canonical, _, s2h in AGRONOMIC_TRAITS:
        if s2h is None:
            continue
        if canonical in avg_map:
            trait_cols[canonical] = avg_map[canonical]
        elif s2h in hidx:
            trait_cols[canonical] = hidx[s2h]
    out = []
    for row in body:
        if all(c is None or str(c).strip() == '' for c in row):
            continue
        treatment = row[cols['Treatment']] if cols['Treatment'] is not None else None
        accession = row[cols['Accession']] if cols['Accession'] is not None else None
        rep       = row[cols['Rep']] if cols['Rep']       is not None else None
        block     = row[cols['Block']] if cols['Block']   is not None else None
        plot      = row[cols['Plot']] if cols['Plot']     is not None else None
        garbage   = is_garbage_accession(accession)
        for canonical, ci in trait_cols.items():
            value = row[ci]
            out.append({
                'season':       season_label,
                'cycle':        cycle_label,
                'sheet':        sheet_name,
                'treatment':    str(treatment) if treatment is not None else '',
                'accession':    '' if accession is None else str(accession).strip(),
                'accession_garbage': int(garbage),
                'rep':          rep,
                'block':        block,
                'plot':         plot,
                'trait':        canonical,
                'value':        value,
            })
    return out

def extract_disease(wb_path, sheet_name, cycle_label, season_label):
    header, body = read_sheet(wb_path, sheet_name, header_row=1)
    if not header:
        return []
    hidx = header_to_index(header)
    id_cols = ['Treatment','Accession','Rep','Block','PlotNum']
    trait_cols = [h for h in header if h and h not in id_cols and h.strip()]
    out = []
    for row in body:
        if all(c is None or str(c).strip() == '' for c in row):
            continue
        accession = row[hidx.get('Accession', -1)] if 'Accession' in hidx else None
        garbage   = is_garbage_accession(accession)
        for t in trait_cols:
            ci = hidx[t]
            value = row[ci]
            out.append({
                'season':       season_label,
                'cycle':        cycle_label,
                'sheet':        sheet_name,
                'treatment':    str(row[hidx['Treatment']]) if 'Treatment' in hidx else '',
                'accession':    '' if accession is None else str(accession).strip(),
                'accession_garbage': int(garbage),
                'rep':          row[hidx['Rep']]     if 'Rep'     in hidx else None,
                'block':        row[hidx['Block']]   if 'Block'   in hidx else None,
                'plot':         row[hidx['PlotNum']] if 'PlotNum' in hidx else None,
                'trait':        t,
                'value':        value,
            })
    return out

def write_tsv(rows, path):
    cols = ['season','cycle','sheet','treatment','accession','accession_garbage',
            'rep','block','plot','trait','value']
    with open(path, 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in rows:
            line = []
            for c in cols:
                v = r.get(c)
                if v is None:
                    line.append('')
                else:
                    line.append(str(v))
            fh.write('\t'.join(line) + '\n')

S1 = DATA / 'APGCORSET SEASON 1 DATA.xlsx'
S2 = DATA / 'APGCORSET DATA Season 2.xlsx'

agronomic = []
agronomic += extract_s1_agronomic(S1, 'Shortcycle', cycle_label='SC', season_label='S1')
agronomic += extract_s1_agronomic(S1, 'Longcycle',  cycle_label='LC', season_label='S1')
agronomic += extract_s2_agronomic(S2, 'Short cycle', cycle_label='SC', season_label='S2')
agronomic += extract_s2_agronomic(S2, 'Long cycle',  cycle_label='LC', season_label='S2')

disease = []
disease += extract_disease(S1, 'Ds.SC', cycle_label='SC', season_label='S1')
disease += extract_disease(S1, 'Ds.LC', cycle_label='LC', season_label='S1')
disease += extract_disease(S2, 'Ds.SC', cycle_label='SC', season_label='S2')
disease += extract_disease(S2, 'Ds.LC', cycle_label='LC', season_label='S2')

write_tsv(agronomic, OUT / 'long_agronomic.tsv')
write_tsv(disease,   OUT / 'long_disease.tsv')

# Summary
def summary(rows, label):
    n_rows = len(rows)
    n_garbage = sum(1 for r in rows if r['accession_garbage'])
    by_se_cy = {}
    for r in rows:
        key = (r['season'], r['cycle'])
        by_se_cy[key] = by_se_cy.get(key, 0) + 1
    traits = sorted(set(r['trait'] for r in rows))
    print(f'== {label} ==')
    print(f'  rows: {n_rows}; garbage-accession rows: {n_garbage}')
    print(f'  per season-cycle: {by_se_cy}')
    print(f'  traits: {traits}')

summary(agronomic, 'agronomic')
summary(disease,   'disease')
