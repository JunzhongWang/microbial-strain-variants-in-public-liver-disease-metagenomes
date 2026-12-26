#!/usr/bin/env python3
"""extra_make_figS2_pdist.py — 补充图 S2：p 值分布（物种级置换 p 与位点级 LMM p）
输出 docs/revision_v4/figures/figS2_pdist.{png,pdf}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
OUT = os.path.join(ROOT, 'docs', 'revision_v4', 'figures')
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight'})

sp_files = [('Qin', f'{R}/v15_20261222/canon/qin_species.tsv'),
            ('Loomba', f'{R}/qin_extra_20261222/loomba20k_summary.tsv'),
            ('EPoS', f'{R}/qin_v1/lmm/fst_probe/epos20k_summary.tsv')]
site_files = [('Qin (32 blocks)', f'{R}/v3_20261223/ec2/qin_lmm_v3_results.tsv', (44298, 1.62e-4, 1.15)),
              ('Loomba (3 blocks)', f'{R}/v18_20261224/loomba_breadth/lmm/lmm_results.tsv', (8482, 0.00126, 0.82)),
              ('EPoS', f'{R}/epos_lmm_20261222/lmm_results.tsv', (167501, 2.27e-6, 0.99))]
COL = ['#3b6ea5', '#c0392b', '#2e8b57']

fig, axes = plt.subplots(2, 3, figsize=(10.8, 5.9))
for j, (lab, fn) in enumerate(sp_files):
    p = pd.read_csv(fn, sep='\t')['perm_p'].values.astype(float)
    n = len(p)
    edges = np.linspace(0, 1, 11)
    h, _ = np.histogram(p, bins=edges)
    ax = axes[0, j]
    ax.bar(edges[:-1] + 0.05, h, width=0.1, color=COL[j], alpha=0.75, lw=0.4, edgecolor='k')
    for k in range(10):
        e = n * 0.1
        ax.plot([edges[k], edges[k + 1]], [e, e], color='#555', lw=0.8, ls='--')
    ax.axvspan(0, 0.05, color='#f2c14e', alpha=0.22, lw=0)
    nom = (p < 0.05).sum()
    ax.set_xlim(0, 1); ax.set_ylim(0, max(h.max(), n * 0.1) * 1.28)
    ax.set_xlabel('permutation $P$ (species level)')
    ax.set_ylabel('species')
    ax.set_title(f'{lab} species-level $P$\n(n = {n}; $P$<0.05: {nom} vs {0.05*n:.1f})', loc='left', fontsize=7.4)
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])

for j, (lab, fn, meta) in enumerate(site_files):
    ntot, minp, lam = meta
    p = pd.read_csv(fn, sep='\t', usecols=['p_wald'])['p_wald'].dropna().values.astype(float)
    n = len(p)
    edges = np.linspace(0, 1, 21)
    h, _ = np.histogram(p, bins=edges)
    ax = axes[1, j]
    ax.bar(edges[:-1] + 0.025, h, width=0.05, color=COL[j], alpha=0.75, lw=0, edgecolor=None)
    e = n * 0.05
    ax.plot([0, 1], [e, e], color='#555', lw=0.8, ls='--')
    band = 1.96 * np.sqrt(n * 0.05 * 0.95)
    ax.axhspan(e - band, e + band, color='#bbbbbb', alpha=0.25, lw=0)
    obs = (p < 0.05).sum()
    ax.set_xlim(0, 1)
    ax.set_ylim(0, max(h.max(), e * 1.1) * 1.28)
    ax.set_xlabel('LMM $P$ (site level)'); ax.set_ylabel('sites')
    ax.set_title(f'{lab} site-level $P$\n(n = {n:,}; $P$<0.05: {obs:,} vs {e:,.0f})', loc='left', fontsize=7.4)
    ax.text(0.02, 0.95, f'lambda = {lam:.2f}\nmin $P$ = {minp:.2g}', transform=ax.transAxes,
            fontsize=6.2, va='top', color='#333')
    ax.set_xticks([0, 0.25, 0.5, 0.75, 1.0])

fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=3.0)
fig.savefig(f'{OUT}/figS2_pdist.png'); fig.savefig(f'{OUT}/figS2_pdist.pdf')
print('saved figS2_pdist')
