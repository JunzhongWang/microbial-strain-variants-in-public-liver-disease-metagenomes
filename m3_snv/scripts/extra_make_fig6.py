#!/usr/bin/env python3
"""extra_make_fig6.py — Figure 6 (v1.5): effect-size detectability boundaries, MAF strata,
three-cohort titration and random-effects meta-analysis.
Outputs docs/figures/fig6_v15.{png,pdf}
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
V = os.path.join(R, 'v15_20261222')
X = os.path.join(R, 'qin_extra_20261222')
OUT = os.path.join(ROOT, 'docs/figures')
plt.rcParams.update({'font.size': 7.6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.dpi': 160, 'savefig.bbox': 'tight'})

COL = {'qin': '#3b6ea5', 'loomba': '#c0392b', 'epos': '#2e8b57'}
LAB = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
fig, ax = plt.subplots(2, 2, figsize=(7.6, 6.4))

# ---------------------------------------------------------------- A: delta80 boundary
a = ax[0, 0]
bound = {  # matched (canonical), full-sample
    'qin': ((0.0648, 0.0622, 0.0663), (0.0614, 0.0590, 0.0629)),
    'loomba': ((0.1536, 0.1484, 0.1565), (0.1277, 0.1230, 0.1305)),
    'epos': ((0.0725, 0.0705, 0.0737), (0.0686, 0.0665, 0.0698)),
}
xs = np.arange(3)
for j, (key, lab) in enumerate([('qin', 'Qin'), ('loomba', 'Loomba'), ('epos', 'EPoS')]):
    (m80, m50, m95), (f80, f50, f95) = bound[key]
    a.bar(j - 0.19, m80, width=0.36, color=COL[key], alpha=0.9, lw=0)
    a.errorbar(j - 0.19, m80, yerr=[[m80 - m50], [m95 - m80]], fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
    a.bar(j + 0.19, f80, width=0.36, color=COL[key], alpha=0.42, hatch='////', edgecolor=COL[key], lw=0.3)
    a.errorbar(j + 0.19, f80, yerr=[[f80 - f50], [f95 - f80]], fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
    a.text(j - 0.19, m80 + 0.004, f'{m80:.3f}', ha='center', fontsize=6.2)
    a.text(j + 0.19, f80 + 0.004, f'{f80:.3f}', ha='center', fontsize=6.2, color='#333')
a.set_xticks(xs); a.set_xticklabels([LAB[k] for k in ['qin', 'loomba', 'epos']])
a.set_ylabel('detectability boundary  $\\delta_{80}$ (allele-frequency diff.)')
a.set_ylim(0, 0.185)
a.text(0.02, 0.93, 'solid: abundance-matched pairs', transform=a.transAxes, fontsize=6.4, color='#222')
a.text(0.02, 0.86, 'hatched: all samples', transform=a.transAxes, fontsize=6.4, color='#444')
a.text(0.02, 0.79, 'whiskers: $\\delta_{50}$–$\\delta_{95}$', transform=a.transAxes,
       fontsize=6.2, color='#444')
a.set_title('A  Coherent-shift boundary ($\\delta_{80}$; 80% power, Bonferroni $\\alpha$)', loc='left', fontsize=7.8)

# ---------------------------------------------------------------- B: MAF strata
a = ax[0, 1]
maf = {
    'qin': pd.read_csv(f'{V}/qin27_102438_maf_bins.tsv', sep='\t'),
    'loomba': pd.read_csv(f'{V}/canon/loomba_102438_maf_bins.tsv', sep='\t'),
    'epos': pd.read_csv(f'{V}/canon/epos_102438_maf_bins.tsv', sep='\t'),
}
bins = ['low_0.05_0.15', 'mid_0.15_0.30', 'high_0.30_0.50']
blab = ['MAF 0.05–0.15', 'MAF 0.15–0.30', 'MAF 0.30–0.50']
w = 0.26
for j, key in enumerate(['qin', 'loomba', 'epos']):
    d = maf[key].set_index('maf_bin')
    v80 = [d.loc[b, 'd80'] for b in bins]
    v50 = [d.loc[b, 'd50'] for b in bins]
    xx = np.arange(3) + (j - 1) * w
    a.bar(xx, v80, width=w * 0.92, color=COL[key], alpha=0.88, lw=0, label=LAB[key])
    a.errorbar(xx, v80, yerr=[np.array(v80) - np.array(v50), np.zeros(3)], fmt='none', ecolor='k', elinewidth=0.6, capsize=1.6)
ns = {k: [int(maf[k].set_index('maf_bin').loc[b, 'n_sites']) for b in bins] for k in maf}
a.set_xticks(np.arange(3)); a.set_xticklabels(blab, fontsize=6.8)
a.set_ylabel('$\\delta_{80}$ (matched design)')
a.set_ylim(0, 0.225)
a.legend(fontsize=6.2, frameon=False, loc='upper right', ncol=1)
for i, b in enumerate(bins):
    a.text(i, -0.022, 'sites: ' + '/'.join(str(ns[k][i]) for k in ['qin', 'loomba', 'epos']),
           ha='center', fontsize=5.2, color='#555')
a.set_title('B  Boundary by minor-allele-frequency stratum', loc='left', fontsize=7.8)

# ---------------------------------------------------------------- C: titration
a = ax[1, 0]
tit = {
    ('qin', 'm'): f'{V}/qin_102438_titration.tsv',
    ('loomba', 'm'): f'{V}/canon/loomba_102438_titration.tsv',
    ('epos', 'm'): f'{V}/canon/epos_102438_titration.tsv',
    ('qin', 'f'): f'{X}/qin_positive_titration.tsv',
    ('loomba', 'f'): f'{V}/titfull_loomba_titration.tsv',
    ('epos', 'f'): f'{V}/titfull_epos_titration.tsv',
}
for (key, design), fn in tit.items():
    t = pd.read_csv(fn, sep='\t')
    ls = '-' if design == 'm' else '--'
    a.plot(t.n_sites_injected, t.detection_frac_p01, ls=ls, marker='o' if design == 'm' else 's',
           ms=3.0, lw=0.9, color=COL[key], alpha=0.95 if design == 'm' else 0.75,
           label=f'{LAB[key]} ' + ('matched' if design == 'm' else 'all samples'))
a.set_xscale('log', base=2)
a.set_xticks([1, 2, 4, 8, 20, 40, 80, 200, 400, 1600])
a.set_xticklabels(['1', '2', '4', '8', '20', '40', '80', '200', '400', '1,600'], fontsize=6.4)
a.xaxis.set_minor_locator(NullLocator())
a.set_xlabel('sites with an injected coherent shift (of 4,000)')
a.set_ylabel('detection rate (p < 0.01; 20 draws)')
a.set_ylim(-0.05, 1.08)
a.legend(fontsize=5.6, frameon=False, loc='lower right', ncol=1, handlelength=1.6)
a.set_title('C  Titration in species 102438 in all three cohorts', loc='left', fontsize=7.8)

# ---------------------------------------------------------------- D: meta (k=3)
a = ax[1, 1]
m = pd.read_csv(f'{V}/meta_dl_species.tsv', sep='\t', dtype={'species': str})
k3 = m[m.k == 3].sort_values('re').reset_index(drop=True)
y = np.arange(len(k3))
a.axvline(0, color='#555', lw=0.7, ls='--')
for i, r in k3.iterrows():
    col = '#c0392b' if r.species in ('101378', '102580', '103694') else '#3b6ea5'
    a.plot([r.ci_lo, r.ci_hi], [i, i], color=col, lw=1.0)
    a.plot(r.re, i, 'o', color=col, ms=3.2)
a.set_yticks(y)
a.set_yticklabels(k3.species, fontsize=5.6)
a.set_xlabel('pooled signed $\\delta$ (case $-$ control; 95% CI)')
a.set_xticks([-0.02, -0.01, 0.0, 0.01])
a.set_xticklabels(['−0.02', '−0.01', '0', '0.01'], fontsize=6.6)
a.set_ylim(-2.4, len(k3) + 2.1)
a.text(0.015, 0.015,
       'Qin candidates (filled red):\n'
       '101378: $\\delta$ = −0.0064 [−0.0131, 0.0003], p = 0.060\n'
       '103694: $\\delta$ = 0.0021 [−0.0030, 0.0071], p = 0.43',
       transform=a.transAxes, ha='left', va='bottom', fontsize=5.3, color='#7b241c',
       linespacing=1.25)
a.set_title('D  Three-cohort random-effects meta-analysis', loc='left', fontsize=7.8)

ms = json.load(open(f'{V}/meta_summary.json'))
i2 = ms['median_I2']
a.text(0.012, 0.985,
       f"{ms['n_species_shared_ge2']} species in ≥2 cohorts (14 with k=3); "
       f"{ms['n_p_re_lt05']} nominal p<0.05, {ms['n_q_re_le05']} after BH\n"
       f"median I² = {i2:.0f}; same sign {ms['n_same_sign']}/{ms['n_species_shared_ge2']}; "
       f"red: Qin candidates",
       transform=a.transAxes, ha='left', va='top', fontsize=5.7, color='#222',
       bbox=dict(boxstyle='round,pad=0.28', fc='white', ec='#bbbbbb', lw=0.4, alpha=0.95))

fig.tight_layout()
for ext in ['png', 'pdf']:
    fig.savefig(f'{OUT}/fig6_v15.{ext}')
print('written', f'{OUT}/fig6_v15.png')
