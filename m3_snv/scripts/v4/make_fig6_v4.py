#!/usr/bin/env python3
"""extra_make_fig6.py — Figure 6 (v1.5/v3): effect-size detectability boundaries, MAF strata,
three-cohort titration (vertical three-panel line plot) and random-effects meta-analysis.
Outputs docs/figures/fig6_v15.{png,pdf} (v3)
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from matplotlib.patches import Patch, Rectangle
from matplotlib.colors import to_rgb
from matplotlib.colors import to_rgb
from matplotlib.legend_handler import HandlerTuple

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
V = os.path.join(R, 'v15_20261222')
X = os.path.join(R, 'qin_extra_20261222')
V3 = os.path.join(R, 'v3_20261223')
V18 = os.path.join(R, 'v18_20261224')
OUT = os.environ.get('M3_FIG_OUT', os.path.join(ROOT, 'docs/revision_v4/figures'))
plt.rcParams.update({'hatch.linewidth': 0.8, 'font.size': 7.6, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight'})

COL = {'qin': '#3b6ea5', 'loomba': '#c0392b', 'epos': '#2e8b57'}
LAB = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
fig = plt.figure(figsize=(7.9, 7.6), layout='constrained')
fig.get_layout_engine().set(w_pad=0.10, h_pad=0.10, wspace=0.02, hspace=0.02)
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.12])
ax = np.empty((2, 2), dtype=object)
ax[0, 0] = fig.add_subplot(gs[0, 0])
ax[0, 1] = fig.add_subplot(gs[0, 1])
ax[1, 1] = fig.add_subplot(gs[1, 1])

# ---------------------------------------------------------------- A: delta80 boundary
a = ax[0, 0]
bound = {  # matched (canonical), full-sample
    'qin': ((0.0725, 0.0698, 0.0741), (0.0644, 0.0620, 0.0659)),
    'loomba': ((0.1536, 0.1484, 0.1565), (0.1277, 0.1230, 0.1305)),
    'epos': ((0.0725, 0.0705, 0.0737), (0.0686, 0.0665, 0.0698)),
}
xs = np.arange(3)
def tint(hexcol, f):
    r, g, b = to_rgb(hexcol)
    return (r + (1 - r) * f, g + (1 - g) * f, b + (1 - b) * f)


for j, (key, lab) in enumerate([('qin', 'Qin'), ('loomba', 'Loomba'), ('epos', 'EPoS')]):
    (m80, m50, m95), (f80, f50, f95) = bound[key]
    a.bar(j - 0.19, m80, width=0.36, color=COL[key], alpha=0.9, lw=0)
    a.errorbar(j - 0.19, m80, yerr=[[m80 - m50], [m95 - m80]], fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
    a.bar(j + 0.19, f80, width=0.36, facecolor=tint(COL[key], 0.72), hatch='////',
          edgecolor=COL[key], lw=0.35)
    a.errorbar(j + 0.19, f80, yerr=[[f80 - f50], [f95 - f80]], fmt='none', ecolor='k', elinewidth=0.8, capsize=2)
    a.text(j - 0.19, m80 + 0.004, f'{m80:.3f}', ha='center', fontsize=6.2)
    a.text(j + 0.19, f80 + 0.004, f'{f80:.3f}', ha='center', fontsize=6.2, color='#333')
a.set_xticks(xs); a.set_xticklabels([LAB[k] for k in ['qin', 'loomba', 'epos']])
a.set_ylabel('detectability boundary  $\\delta_{80}$ (allele-frequency diff.)')
a.set_ylim(0, 0.185)
for lab, key in zip(a.get_xticklabels(), ['qin', 'loomba', 'epos']):
    lab.set_color(COL[key])
a.legend(handles=[
    Patch(facecolor='#8a8a8a', edgecolor='#8a8a8a', label='matched pairs (solid)'),
    Patch(facecolor=tint('#555555', 0.78), edgecolor='#555555', hatch='////', lw=0.35,
          label='all samples (hatched)')],
    loc='upper left', bbox_to_anchor=(0.015, 0.985), fontsize=5.7, frameon=False,
    handlelength=1.5, handleheight=0.9, labelspacing=0.35, borderaxespad=0)
a.text(0.02, 0.79, 'whiskers: $\\delta_{50}$–$\\delta_{95}$', transform=a.transAxes,
       fontsize=6.2, color='#444')
a.text(0.02, 0.72, 'bar colour: cohort (x labels)', transform=a.transAxes, fontsize=5.7, color='#444')
a.set_title('A  Coherent-shift boundary ($\\delta_{80}$; 80% power, Bonferroni $\\alpha$)', loc='left', fontsize=7.8)

# ---------------------------------------------------------------- B: MAF strata
a = ax[0, 1]
maf = {
    'qin': pd.read_csv(f'{R}/v3_20261223/species/qin_canon_102438_maf_bins.tsv', sep='\t'),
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
a.legend(fontsize=6.2, frameon=False, loc='upper left', bbox_to_anchor=(0.0, 1.0))
for i, b in enumerate(bins):
    a.text(i, -0.022, 'sites: ' + '/'.join(str(ns[k][i]) for k in ['qin', 'loomba', 'epos']),
           ha='center', fontsize=5.2, color='#555')
a.set_title('B  Boundary by minor-allele-frequency stratum', loc='left', fontsize=7.8)

# ---------------------------------------------------------------- C: titration (vertical three-panel lines)
inner = gs[1, 0].subgridspec(3, 1, hspace=0.10)
axesC = [fig.add_subplot(inner[0])]
axesC.append(fig.add_subplot(inner[1], sharex=axesC[0], sharey=axesC[0]))
axesC.append(fig.add_subplot(inner[2], sharex=axesC[0], sharey=axesC[0]))
tit = {
    'qin': f'{R}/v3_20261223/species/qin_canon_102438_titration.tsv',
    'loomba': f'{V}/canon/loomba_102438_titration.tsv',
    'epos': f'{V}/canon/epos_102438_titration.tsv',
}
cohorts = ['qin', 'loomba', 'epos']
xticks = None
for ia, (a, k) in enumerate(zip(axesC, cohorts)):
    d = pd.read_csv(tit[k], sep='\t').sort_values('n_sites_injected')
    x = d['n_sites_injected'].astype(float).values
    y = (d['detection_frac_p01'].astype(float) * 100).values
    if xticks is None:
        xticks = [int(v) for v in x]
    a.axhline(100, color='#cccccc', lw=0.6, ls='--', zorder=0)
    a.plot(x, y, '-', color=COL[k], lw=1.25, marker='o', ms=2.7, mfc='white', mew=0.8, zorder=3)
    a.fill_between(x, 0, y, color=COL[k], alpha=0.09, lw=0, zorder=1)
    a.set_xscale('log', base=2)
    a.set_xlim(0.8, 1800)
    a.set_ylim(-6, 112)
    a.set_xticks(xticks)
    a.set_xticklabels([f'{v:,}' for v in xticks], fontsize=5.9)
    a.minorticks_off()
    a.set_yticks([0, 20, 40, 60, 80, 100])
    a.tick_params(axis='both', length=2.3, labelsize=5.9)
    a.grid(axis='y', color='#eeeeee', lw=0.5, zorder=0)
    a.text(0.018, 0.93, LAB[k], transform=a.transAxes, color=COL[k], fontsize=7.2,
           fontweight='bold', ha='left', va='top', zorder=5)
    hit = d[d['detection_frac_p01'] >= 1.0]
    if len(hit):
        xh = float(hit['n_sites_injected'].iloc[0])
        a.axvline(xh, color=COL[k], lw=0.7, ls=':', alpha=0.8, zorder=1)
        a.text(xh * 1.16, 86, f'all 20 draws from {int(xh):,} sites', color=COL[k],
               fontsize=5.6, ha='left', va='top')
    if ia < 2:
        a.tick_params(axis='x', labelbottom=False)
    if ia == 0:
        a.annotate('1/20', xy=(8, 5), xytext=(8 / 1.9, 42), fontsize=5.5, color='#333333',
                   ha='center', va='bottom',
                   arrowprops=dict(arrowstyle='->', lw=0.5, color='#777777',
                                   shrinkA=1, shrinkB=1, mutation_scale=5))
    if ia == 2:
        a.set_xlabel('sites injected with a coherent shift (of 4,000; 20 draws each)',
                     fontsize=6.8, labelpad=3)
axesC[1].set_ylabel('draws detected at $P$ < 0.01 (%)', fontsize=6.8, labelpad=2)
axesC[0].set_title('C  Titration in species 102438 (matched design)', loc='left', fontsize=7.8)
for a in axesC:
    a.spines['right'].set_visible(False)
    a.spines['top'].set_visible(False)

# ---------------------------------------------------------------- D: meta (k=3)
a = ax[1, 1]
m = pd.read_csv(f'{V18}/meta_dl_species.tsv', sep='\t', dtype={'species': str})
k3 = m[m.k == 3].sort_values('re').reset_index(drop=True)
y = np.arange(len(k3))
a.axvline(0, color='#555', lw=0.7, ls='--')
for i, r in k3.iterrows():
    col = '#c0392b' if r.species in ('102057','102580','100271','103694','102545','101378','100041','101300') else '#3b6ea5'
    a.plot([r.ci_lo, r.ci_hi], [i, i], color=col, lw=1.0)
    a.plot(r.re, i, 'o', color=col, ms=3.2)
a.set_yticks(y)
a.set_yticklabels(k3.species, fontsize=5.6)
a.set_xlabel('pooled signed $\\delta$ (case $-$ control; 95% CI)')
a.set_xticks([-0.02, -0.01, 0.0, 0.01])
a.set_xticklabels(['−0.02', '−0.01', '0', '0.01'], fontsize=6.6)
a.set_ylim(-4.0, len(k3) + 4.2)
_rows = {r.species: r for _, r in k3.iterrows()}
_lab = []
for _s, _nm in [('102545', '102545'), ('101378', '101378')]:
    if _s in _rows:
        r = _rows[_s]
        _lab.append(f'{_nm}: $\\delta$ = {r.re:.4f} [{r.ci_lo:.4f}, {r.ci_hi:.4f}], $P$ = {r.p_re:.3f}')
# v6c (2026-12-26): footnote names only what is printed; no colour reference, since four
# Qin nominal species are red in the panel (Claude AQ 14).
a.text(0.015, 0.015,
       'Values for the two Qin nominal species with pooled $P$ < 0.10:\n' + '\n'.join(_lab),
       transform=a.transAxes, ha='left', va='bottom', fontsize=5.3, color='#7b241c',
       linespacing=1.25)
a.set_title('D  Three-cohort random-effects meta-analysis', loc='left', fontsize=7.8)

ms = json.load(open(f'{V18}/meta_summary.json'))
i2 = ms['median_I2']
n_nom3 = sum(1 for x in k3.species if x in ('102057','102580','100271','103694','102545','101378','100041','101300'))
a.text(0.012, 0.985,
       f"{ms['n_species_shared_ge2']} species in ≥2 cohorts ({ms['k_counts']['3']} with k=3); "
       f"{ms['n_p_re_lt05']} nominal $P$<0.05, {ms['n_q_re_le05']} after BH\n"
       f"median I² = {i2:.0f}; same sign {ms['n_same_sign']}/{ms['n_species_shared_ge2']}\n"
       f"red: Qin nominal species (n={n_nom3} of {len(k3)}); blue: other {len(k3) - n_nom3} species",
       transform=a.transAxes, ha='left', va='top', fontsize=5.5, color='#222',
       bbox=dict(boxstyle='round,pad=0.28', fc='white', ec='#bbbbbb', lw=0.4, alpha=0.95))

for ext in ['png', 'pdf']:
    fig.savefig(f'{OUT}/fig6_v15.{ext}')
print('written', f'{OUT}/fig6_v15.png')
