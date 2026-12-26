#!/usr/bin/env python3
"""fix_table_hygiene_r3_20261224.py — P2 hygiene fixes requested by reviewer-3:
  * Table S2: strip trailing .0 from integer callable-count cells
    (qin_callable_median_n / p25 / p75)
  * Table S4: repository-relative source paths (results/...) and uppercase P
    for statistical p-values
  * Table S1: uppercase P in the Qin covariate-only note
Idempotent: running twice changes nothing.
"""
import csv
import re
from pathlib import Path

ROOT = Path('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv')
RV = ROOT / 'docs/revision_v4/tables'
SUB = ROOT / 'docs/submission/tables'


def rewrite_tsv(path, fn):
    rows = list(csv.reader(open(path, encoding='utf-8', newline=''), delimiter='\t'))
    rows2 = fn(rows)
    with open(path, 'w', encoding='utf-8', newline='') as fh:
        w = csv.writer(fh, delimiter='\t', lineterminator='\n')
        w.writerows(rows2)


def fix_s2(rows):
    hdr = rows[0]
    cols = ['qin_callable_median_n', 'qin_callable_p25', 'qin_callable_p75']
    idx = [hdr.index(c) for c in cols]
    n = 0
    for r in rows[1:]:
        for j in idx:
            if re.fullmatch(r'\d+\.0', r[j]):
                r[j] = r[j][:-2]
                n += 1
    print('S2 stripped .0 cells:', n)
    return rows


def up_p(s):
    s = s.replace('p<0.05', 'P < 0.05').replace('p<1e-3', 'P < 1e-3')
    s = s.replace('min p', 'min P')
    s = s.replace('; p=', '; P = ').replace('chi2 p', 'chi2 P')
    return s


def fix_s4(rows):
    hdr = rows[0]
    j = hdr.index('source')
    npath = npcell = 0
    for r in rows[1:]:
        src = r[j]
        if src.startswith('v3_20261223/'):
            r[j] = 'results/' + src
            npath += 1
        for k in range(len(r)):
            if k == j:
                continue
            new = up_p(r[k])
            if new != r[k]:
                r[k] = new
                npcell += 1
    print('S4 path prefix fixes:', npath, '| p-style cells:', npcell)
    return rows


def fix_s1(rows):
    hdr = rows[0]
    j = hdr.index('note')
    n = 0
    for r in rows[1:]:
        new = r[j].replace('-log10 p vs main', '-log10 P vs main')
        new = new.replace('sites at p<1e-3', 'sites at P < 1e-3').replace('min p at', 'min P at')
        if new != r[j]:
            r[j] = new
            n += 1
    print('S1 note cells fixed:', n)
    return rows


def main():
    rewrite_tsv(RV / 'Table_S2_per_species_three_cohorts_v4.tsv', fix_s2)
    rewrite_tsv(SUB / 'Table_S4_extra_analyses.tsv', fix_s4)
    rewrite_tsv(RV / 'Table_S1_site_level_summary_v4.tsv', fix_s1)


if __name__ == '__main__':
    main()
