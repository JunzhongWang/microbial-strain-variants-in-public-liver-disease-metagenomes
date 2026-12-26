#!/usr/bin/env python3
"""fix_figS5_incident_v4.py — re-render Figure S5 (first-run selection-bias incident)
with version-free in-figure labels (no 'v1'/'v3' tags)."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
V3 = f'{R}/v3_20261223'
OUT = os.path.join(ROOT, 'docs', 'revision_v4', 'figures')

plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight',
                     'font.sans-serif': ['Arial', 'DejaVu Sans']})

v1 = pd.read_csv(f'{R}/qin_v1/lmm/blocks_summary.tsv', sep='\t', dtype={'species': str})
sig = pd.read_csv(f'{R}/qin_v1/lmm/bonferroni_sig.tsv', sep='\t', dtype={'species': str})
fig, ax = plt.subplots(1, 3, figsize=(8.9, 3.3))
a = ax[0]
ratio = v1.n_case / v1.n_control
a.bar(range(len(v1)), ratio.sort_values().values, color='#c0392b', width=1.0)
a.axhline(1, color='k', lw=0.5)
a.set_xlabel('species block (sorted)'); a.set_ylabel('case : control carriers')
a.set_title('A  first-run carrier composition (max 28:1)', loc='left', fontsize=8)

a = ax[1]
a.scatter(v1.n, v1.n_case, s=14, color='#3b6ea5', label='first-run blocks (n=49)')
bl = pd.read_csv(f'{V3}/ec2/qin_lmm_v3_blocks_summary.tsv', sep='\t', dtype={'species': str})
a.scatter(bl.n, bl.n_case, s=14, color='#27ae60', label='breadth-stratified blocks (n=32)')
a.set_xlabel('genotyped n'); a.set_ylabel('cases')
a.legend(frameon=False, fontsize=6)
a.set_title('B  n vs case count', loc='left', fontsize=8)

a = ax[2]
a.hist(np.log10(v1.min_p), bins=15, color='#e59866', edgecolor='k', lw=0.3)
a.axvline(np.log10(0.05 / 496471), color='k', ls='--', lw=0.8)
a.axvline(np.log10(sig.p_wald.min()), color='#c0392b', ls=':', lw=1)
a.set_xlabel('log10 min $P$ per block'); a.set_ylabel('blocks')
a.set_title('C  first-run min $P$ (15 Bonferroni hits)', loc='left', fontsize=8)
fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=2.2)
fig.savefig(f'{OUT}/figS5_incident.png'); fig.savefig(f'{OUT}/figS5_incident.pdf')
print('wrote', OUT)
