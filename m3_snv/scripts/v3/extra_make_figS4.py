#!/usr/bin/env python3
"""extra_make_figS4.py — Supplementary Figure S4 (v1.5): species-inclusion threshold sensitivity.
Outputs docs/figures/figS4_threshold.{png,pdf}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v15_20261222')
OUT = os.path.join(ROOT, 'docs/figures')
plt.rcParams.update({'font.size': 7.4, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight'})

s = pd.read_csv(f'{V}/threshold_sensitivity.tsv', sep='\t')
s['frac'] = s.nominal / s.n

e = s[s.cohort == 'EPoS'].iloc[::-1].reset_index(drop=True)
q = s[s.cohort.isin(['Qin', 'Qin(exploratory)'])].iloc[::-1].reset_index(drop=True)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.0, 3.9), gridspec_kw={'width_ratios': [1.0, 1.25]})
for a, d, col, ttl in [
    (a1, e, '#2e8b57', 'A  EPoS: species-inclusion thresholds'),
    (a2, q, '#3b6ea5', 'B  Qin: within-universe thresholds (31 species)'),
]:
    yy = np.arange(len(d))
    a.barh(yy, d.nominal, height=0.62, color=col, alpha=0.85, lw=0)
    a.plot(d.expected, yy, '|', color='k', ms=10, mew=1.4)
    a.set_yticks(yy)
    labs = []
    for c in d.config:
        if c.startswith('Qin EXTENDED'):
            labs.append('extended universe (exploratory)')
        elif c.startswith('EPoS baseline') or c.startswith('Qin baseline'):
            labs.append('baseline')
        else:
            labs.append(c.replace('EPoS ', '').replace('Qin ', '').replace(' (baseline pairs/sites)', ''))
    a.set_yticklabels(labs, fontsize=6.3)
    a.set_xlabel('species with permutation p < 0.05 (bar); 5% expectation (|)')
    a.set_xlim(0, max(d.nominal.max(), d.expected.max()) * 1.62)
    for i, r in d.iterrows():
        a.text(max(r.nominal, r.expected) * 1.06 + 0.2, i,
               f'n={int(r.n)}; Bonf {int(r.bonf_hits)}; min p={r.min_p:.2e} ({r.min_species})',
               va='center', fontsize=5.5, color='#333')
    a.set_title(ttl, loc='left', fontsize=7.8)

fig.tight_layout(pad=0.9, w_pad=3.0, h_pad=2.2)
for ext in ['png', 'pdf']:
    fig.savefig(f'{OUT}/figS4_threshold.{ext}')
print('written', f'{OUT}/figS4_threshold.png')
print(s[['config', 'n', 'nominal', 'expected', 'bonf_hits', 'min_p', 'min_species']].to_string(index=False))
