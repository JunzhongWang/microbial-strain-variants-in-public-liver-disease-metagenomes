#!/usr/bin/env python3
"""make_figS4_v4.py — Figure S4: sensitivity layers, equivalence bounds, planning curve.
Panels are ordered by first citation in the Results: A layers, B within-pair ranking, C equivalence, D planning.
Outputs docs/revision_v4/figures/figS4_sensitivity.{png,pdf}
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
V18 = os.path.join(ROOT, 'results/v18_20261224')
OUT = os.environ.get('M3_FIG_OUT', os.path.join(ROOT, 'docs/revision_v4/figures'))
plt.rcParams.update({'font.size': 7.4, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight'})
COL = {'qin': '#3b6ea5', 'loomba': '#c0392b', 'epos': '#2e8b57'}
LAB = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
fig, ax = plt.subplots(2, 2, figsize=(7.8, 6.8))

# ---------------------------------------------------------------- A: planning curve (dense)
a = ax[1, 1]
lev = pd.read_csv(f'{V}/planning_dense_levels.tsv', sep='\t')
fit = json.load(open(f'{V}/planning_dense_fit.json'))
seq = np.arange(8, 430)
for co in ['qin', 'loomba', 'epos']:
    d = lev[lev.cohort == co].sort_values('pairs')
    yerr = d['d80_sd'].fillna(0).values
    a.errorbar(d['pairs'], d['d80_mean'], yerr=yerr, fmt='o', color=COL[co], ms=3.6,
               elinewidth=0.7, capsize=1.4, lw=0.7, label=LAB[co], zorder=3)
    a.plot(seq, fit[co]['c'] / np.sqrt(seq), '-', color=COL[co], lw=0.9, alpha=0.85)
    p05 = fit[co]['pairs_needed']['0.05']
    a.plot([p05], [0.05], marker='v', color=COL[co], ms=4.2, mec='k', mew=0.3, zorder=4)
# Loomba range for pairs >=20 (197-241): small horizontal segment at delta=0.05
p_lo = fit['loomba']['pairs_needed']['0.05']; p_hi = fit['loomba']['pairs_needed_ge20']['0.05']
a.plot([p_lo, p_hi], [0.05, 0.05], '-', color=COL['loomba'], lw=1.0, alpha=0.8)
a.axhline(0.05, color='#555', ls=':', lw=0.7)
a.text(330, 0.0508, 'δ = 0.05', fontsize=6.0, color='#444', va='bottom', ha='center',
       bbox=dict(boxstyle='round,pad=0.15', fc='white', ec='none', alpha=0.85))
txt = ('triangles: P needed to exclude δ = 0.05\n'
       f"(Qin {fit['qin']['pairs_needed']['0.05']:.0f}, "
       f"Loomba {fit['loomba']['pairs_needed']['0.05']:.0f}–{fit['loomba']['pairs_needed_ge20']['0.05']:.0f}, "
       f"EPoS {fit['epos']['pairs_needed']['0.05']:.0f})")
a.text(0.03, 0.02, txt, transform=a.transAxes, fontsize=5.8, color='#444',
       bbox=dict(boxstyle='round,pad=0.25', fc='white', ec='none', alpha=0.85))
a.set_xscale('log')
a.set_xlim(8.5, 430); a.set_ylim(0.035, 0.25)
a.set_xticks([10, 20, 50, 100, 200, 400]); a.set_xticklabels(['10', '20', '50', '100', '200', '400'])
a.xaxis.set_minor_locator(NullLocator())
a.set_xlabel('matched pairs available (P)')
a.set_ylabel('detectability boundary  $\\delta_{80}$')
a.set_title('D  Planning curve: $\\delta_{80} \\approx c/\\sqrt{P}$ (dense pair subsampling)', loc='left', fontsize=7.5)
a.legend(fontsize=6.0, frameon=False, loc='upper right')


# ---------------------------------------------------------------- B: nominal counts per layer
a = ax[0, 0]
layers = [('baseline', 'baseline'), ('restricted', 'pair-internal\nsign-flip'), ('thin5kb', '1 site / 5 kb'),
          ('thin1kb', '1 site / 1 kb'), ('coverage_adj', 'coverage\nresidualized')]
x = np.arange(len(layers))
w = 0.26
S1 = pd.read_csv(f'{ROOT}/docs/revision_v4/tables/Table_S2_per_species_three_cohorts_v4.tsv', sep='\t',
                 dtype={'species_id': str})
S1CO = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
for j, co in enumerate(['qin', 'loomba', 'epos']):
    d = pd.read_csv(f'{V}/{co}_sens.tsv', sep='\t', dtype={'species': str})
    d = d[d['perm_p'].notna()]
    b = S1[S1.cohort == S1CO[co]].set_index('species_id')['perm_p'].astype(float)
    vals = []
    for key, _ in layers:
        if key == 'baseline':
            p = b
        elif key == 'restricted':
            p = d['p_restricted'].dropna()
        elif key == 'thin5kb':
            p = d['p_thin5'].dropna()
        elif key == 'thin1kb':
            p = d['p_thin1'].dropna()
        else:
            p = d['p_adj'].dropna()
        vals.append(int((p.astype(float) < 0.05).sum()))
    a.bar(x + (j - 1) * w, vals, width=w * 0.92, color=COL[co], alpha=0.9, lw=0, label=LAB[co])
    for xi, v in zip(x + (j - 1) * w, vals):
        a.text(xi, v + 0.4, str(v), ha='center', fontsize=5.4, color='#333')
a.set_xticks(x); a.set_xticklabels([n for _, n in layers], fontsize=6.0)
a.set_ylabel('species with permutation $P$ < 0.05')
a.set_ylim(0, 36)
a.legend(fontsize=6.2, frameon=False, loc='upper left')
a.set_title('A  Nominal species under the sensitivity layers', loc='left', fontsize=7.5)

# ---------------------------------------------------------------- C: baseline vs restricted p
a = ax[0, 1]
for co in ['qin', 'loomba', 'epos']:
    d = pd.read_csv(f'{V}/{co}_sens.tsv', sep='\t', dtype={'species': str})
    d = d[d['p_restricted'].notna()]
    b = S1[S1.cohort == S1CO[co]].set_index('species_id')['perm_p'].astype(float)
    d = d[d['species'].isin(b.index)].copy()
    px = b.loc[d['species'].values].values
    py = d['p_restricted'].astype(float).values
    a.scatter(px, py, s=5, color=COL[co], alpha=0.6, lw=0)
    from scipy.stats import spearmanr
    rho = spearmanr(px, py).statistic
    a.scatter([], [], s=8, color=COL[co], label=f'{LAB[co]}  ρ = {rho:.3f}')
a.plot([4e-5, 1], [4e-5, 1], '--', color='#555', lw=0.7)
a.axhline(0.05, color='#999', ls=':', lw=0.6); a.axvline(0.05, color='#999', ls=':', lw=0.6)
a.set_xscale('log'); a.set_yscale('log')
a.set_xlim(4e-5, 1.15); a.set_ylim(4e-5, 1.15)
a.set_xlabel('permutation $P$, baseline (between-sample labels)')
a.set_ylabel('permutation $P$, within-pair sign-flip')
a.legend(fontsize=5.8, frameon=False, loc='upper left', handletextpad=0.3)
a.set_title('B  Pair-internal permutation preserves the ranking', loc='left', fontsize=7.5)

# ---------------------------------------------------------------- D: equivalence bounds
a = ax[1, 0]
eq = pd.read_csv(f'{V18}/equivalence_bounds.tsv', sep='\t')
for co in ['qin', 'loomba', 'epos']:
    d = eq[eq.cohort == co]
    a.scatter(d.d80, d.ci_max_abs, s=6, color=COL[co], alpha=0.65, lw=0, label=LAB[co])
a.plot([0, 0.30], [0, 0.30], '--', color='#555', lw=0.7)
a.set_xlim(0, 0.40); a.set_ylim(0, 0.30)
_ang = a.transData.transform_angles(np.array([45.0]), np.array([[0.0, 0.0]]))[0]
# label centred on the midpoint of the drawn diagonal, just above the line
a.annotate('upper 95% bound = $\\delta_{80}$', xy=(0.15, 0.15), xycoords='data',
           xytext=(0, 4.2), textcoords='offset points',
           rotation=_ang, rotation_mode='anchor', fontsize=5.6, color='#444',
           ha='center', va='bottom')
a.set_xlabel('species-specific boundary  $\\delta_{80}$')
a.set_ylabel('upper 95% bound of $|\\delta|$')
n_below = int(eq.within_bound.sum())
a.text(0.97, 0.05, f'{n_below}/{len(eq)} species below the diagonal', transform=a.transAxes,
       ha='right', fontsize=6.2, color='#222',
       bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none', alpha=0.85))
a.legend(fontsize=6.0, frameon=False, loc='upper left')
a.set_title('C  Equivalence: 95% bounds inside the boundary', loc='left', fontsize=7.5)

fig.tight_layout(pad=0.9, w_pad=2.6, h_pad=2.8)
for ext in ['png', 'pdf']:
    fig.savefig(f'{OUT}/figS4_sensitivity.{ext}')
print('written', f'{OUT}/figS4_sensitivity.png')
