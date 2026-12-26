#!/usr/bin/env python3
"""make_figS3_v4.py — Figure S3: species-inclusion threshold sensitivity.
Outputs docs/revision_v4/figures/figS3_threshold.{png,pdf}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v15_20261222')
OUT = os.path.join(ROOT, 'docs/revision_v4/figures')
plt.rcParams.update({'font.size': 7.4, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.dpi': 160, 'savefig.bbox': 'tight'})

s = pd.read_csv(f'{ROOT}/docs/revision_v4/tables/Table_S10_threshold_sensitivity_v4.tsv', sep='\t')
s['frac'] = s.nominal / s.n

e = s[s.cohort == 'EPoS'].iloc[::-1].reset_index(drop=True)
q = s[s.cohort.isin(['Qin', 'Qin(exploratory)'])].iloc[::-1].reset_index(drop=True)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.4, 3.7), gridspec_kw={'width_ratios': [1.08, 1.18]})
for a, d, col, ttl in [
    (a1, e, '#2e8b57', 'A  EPoS: species-inclusion thresholds'),
    (a2, q, '#3b6ea5', 'B  Qin: within-block thresholds and extended universe'),
]:
    yy = np.arange(len(d))
    a.barh(yy, d.nominal, height=0.62, color=col, alpha=0.85, lw=0)
    a.plot(d.expected, yy, '|', color='k', ms=10, mew=1.4)
    a.set_yticks(yy)
    labs = []
    for c in d.config:
        cc = c.replace(' (baseline pairs/sites)', '')
        if cc.startswith('Qin EXTENDED'):
            labs.append('extended universe (exploratory)')
        elif 'baseline' in cc:
            labs.append('baseline')
        else:
            labs.append(cc.replace('EPoS ', '').replace('Qin ', ''))
    a.set_yticklabels(labs, fontsize=6.3)
    a.set_xlabel('species with permutation $P$ < 0.05 (bar); 5% expectation (|)')
    a.set_xlim(0, max(d.nominal.max(), d.expected.max()) * 2.05)
    for i, r in d.iterrows():
        a.text(max(r.nominal, r.expected) * 1.05 + 0.2, i,
               f'n={int(r.n)}; Bonf {int(r.bonf_hits)}; min $P$={r.min_p:.2e} ({r.min_species})',
               va='center', fontsize=5.1, color='#333')
    a.set_title(ttl, loc='left', fontsize=7.8)

fig.tight_layout()
for ext in ['png', 'pdf']:
    fig.savefig(f'{OUT}/figS3_threshold.{ext}')
print('written', f'{OUT}/figS3_threshold.png')
print(s[['config', 'n', 'nominal', 'expected', 'bonf_hits', 'min_p', 'min_species']].to_string(index=False))
