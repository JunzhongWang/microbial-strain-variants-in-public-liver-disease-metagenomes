#!/usr/bin/env python3
"""make_figures_v3.py — v3.0 (237 unique Qin subjects) Figures 1-4 and S1-S2.

Outputs docs/figures/fig{1,2,3,4,S1,S2}*.{png,pdf}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.stats import chi2, spearmanr
from matplotlib.ticker import NullFormatter

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
V3 = f'{R}/v3_20261223'
OUT = os.path.join(ROOT, 'docs', 'figures')
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight',
                     'font.sans-serif': ['Arial', 'DejaVu Sans']})

FIG = dict(qin=f'{R}/v15_20261222/canon/qin_species.tsv',
           epos=f'{R}/v15_20261222/canon/epos_species.tsv',
           loomba=f'{R}/v15_20261222/canon/loomba_species.tsv',
           qblocks=f'{V3}/ec2/qin_lmm_v3_blocks_summary.tsv',
           qlmm=f'{V3}/ec2/qin_lmm_v3_results.tsv')

q = pd.read_csv(FIG['qin'], sep='\t', dtype={'species': str})
e = pd.read_csv(FIG['epos'], sep='\t', dtype={'species': str})
l = pd.read_csv(FIG['loomba'], sep='\t', dtype={'species': str})
tax = pd.read_csv(f'{R}/qin_v1/lmm/species_taxonomy_ext.tsv', sep='\t', header=None,
                  names=['genome', 'species', 'tax'], dtype=str)
NAME = {}
for _, r in tax.iterrows():
    s = r['tax'].split('s__')[-1]
    NAME[r['species']] = s if s else r['species']


def p_call(lam):
    return 1 - np.exp(-lam) * (1 + lam + lam * lam / 2)


# ---------------- Figure 1 ----------------
fig, ax = plt.subplots(2, 2, figsize=(7.5, 6.0))

# A: cohort overview (Qin: 237 unique subjects, primary run per sample)
a = ax[0, 0]
cohorts = ['Qin', 'Loomba', 'EPoS']
ncase = [123, 50, 84]
nctrl = [114, 36, 86]
depth = [4.78, 7.21, 7.4]
x = np.arange(3)
BW = 0.5
a.bar(x, ncase, width=BW, color='#3b6ea5', label='case')
a.bar(x, nctrl, bottom=ncase, width=BW, color='#a8c4dd', label='control')
for i in range(3):
    a.text(i, ncase[i] + nctrl[i] + 8, f'{ncase[i]}/{nctrl[i]}', ha='center', fontsize=7)
    a.text(i, (ncase[i] + nctrl[i]) / 2, f'{depth[i]} Gb', ha='center', va='center',
           color='white', fontsize=7, fontweight='bold')
a.set_xticks(x); a.set_xticklabels(cohorts)
a.set_ylabel('subjects genotyped'); a.set_ylim(0, 300)
a.set_title('A  Three cohorts: n versus depth', loc='left', fontsize=8)
a.legend(frameon=False, fontsize=7, loc='upper right')

# B: site callable counts (237 primary runs)
b = ax[0, 1]
h = pd.read_csv(f'{V3}/diag/site_callable_hist_primary.tsv', sep='\t')
h = h[h.n_callable_samples <= 120]
b.bar(h.n_callable_samples, h.n_sites, width=1.0, color='#8fb8d8', linewidth=0)
b.set_yscale('log')
b.axvline(7, color='#c0392b', lw=1, ls='-')
b.axvline(24, color='k', lw=1, ls=':')
b.text(8, b.get_ylim()[1] * 0.4, 'median 7/237', fontsize=6.5, color='#c0392b')
b.text(25.5, b.get_ylim()[1] * 0.1, '24: 10% of samples', fontsize=6.2)
b.set_xlabel('callable samples per site (of 237)')
b.set_ylabel('number of sites (log)')
b.set_title('B  Per-site callability in Qin (6.42 M sites)', loc='left', fontsize=8)

# C: funnel
c = ax[1, 0]
steps = ['catalog', 'detected', 'carried\n≥40', 'balanced\n≥20/group', 'blocks\n(≥50 sites)']
vals = [881, 862, 682, 305, 32]
c.bar(range(5), vals, color=['#cccccc', '#a8c4dd', '#6fa8dc', '#3b6ea5', '#c0392b'])
for i, v in enumerate(vals):
    c.text(i, v + 18, str(v), ha='center', fontsize=7)
c.set_xticks(range(5)); c.set_xticklabels(steps, fontsize=6.5)
c.set_ylabel('species (Qin, 237 subjects)'); c.set_ylim(0, 1000)
c.set_title('C  Species attrition: detection to testability', loc='left', fontsize=8)

# D: theory vs observed
d = ax[1, 1]
ps = np.logspace(-4.2, -1.5, 300)
L = 3e6
Dq = 4.78e9
for D, col, lab in [(4e9, '#c0392b', 'D = 4 Gb'), (7e9, '#2c7fb8', 'D = 7 Gb'), (20e9, '#7fbf7b', 'D = 20 Gb')]:
    d.plot(ps * 100, p_call(D * ps / L), color=col, lw=1.4, label=lab)
d.axhline(0.8, color='k', ls=':', lw=0.8)
d.text(0.007, 0.86, '80%: D ≈ 2.3·L/p', fontsize=6, ha='left')
d.set_xlim(0.006, 3)
per = pd.read_csv(f'{V3}/diag/site_callable_per_species_primary.tsv', sep='\t', dtype={'species': str})
blocks = set(pd.read_csv(FIG['qblocks'], sep='\t', dtype={'species': str}).species)
per['frac'] = per['median'] / 237.0
per = per[(per['frac'] > 0) & (per['frac'] < 1)]


def invert(f):
    try:
        return brentq(lambda lam: p_call(lam) - f, 1e-4, 500)
    except ValueError:
        return np.nan


per['lam'] = [invert(f) for f in per['frac']]
per['p_hat'] = per['lam'] * L / Dq
m = per[per.species.isin(blocks)]
o = per[~per.species.isin(blocks)]
d.scatter(o.p_hat * 100, o.frac, s=3, color='#999999', alpha=0.5, lw=0)
d.scatter(m.p_hat * 100, m.frac, s=18, color='#f39c12', edgecolor='k', lw=0.4,
          label='32 testable blocks', zorder=3)
d.set_xscale('log'); d.set_yscale('log')
d.set_xlabel('species relative abundance p (%)  [implied]')
d.set_ylabel('callable fraction of samples')
d.set_ylim(1e-3, 1.05)
d.set_title('D  Poisson ceiling vs observed callability', loc='left', fontsize=8)
d.legend(frameon=False, fontsize=5.5, loc='lower right')

fig.tight_layout(pad=0.9, w_pad=2.6, h_pad=2.8)
fig.savefig(f'{OUT}/fig1_callability.png'); fig.savefig(f'{OUT}/fig1_callability.pdf')

# ---------------- Figure 2 ----------------
fig, ax = plt.subplots(1, 3, figsize=(8.7, 3.3))
q2 = q.sort_values('perm_p').reset_index(drop=True)
q2['nlp'] = -np.log10(q2.perm_p)
a = ax[0]
a.scatter(range(1, len(q2) + 1), q2.nlp, color='#3b6ea5', s=22)
a.axhline(-np.log10(0.05 / len(q2)), color='#c0392b', ls='--', lw=1,
          label=f'Bonferroni {0.05/len(q2):.4f}')
a.axhline(-np.log10(0.05), color='k', ls=':', lw=1, label='p = 0.05')
for i, (dx, dy) in enumerate([(10.5, 3.55), (10.5, 3.05), (10.5, 2.55), (10.5, 2.05)]):
    s = q2.species[i]
    a.annotate(NAME[s], (i + 1.0, q2.nlp[i]), xytext=(dx, dy),
               textcoords='data', fontsize=5.3, va='center', ha='left', color='#222',
               arrowprops=dict(arrowstyle='-', lw=0.4, color='#666'))
a.set_xlim(0, 32); a.set_ylim(0, 4.2)
a.set_xlabel('rank'); a.set_ylabel('-log10 permutation p')
a.legend(frameon=False, fontsize=5.5, loc='lower left')
a.set_title(f'A  Qin, {len(q2)} testable species', loc='left', fontsize=8)

a = ax[1]
a.scatter(q.qbon, q.T_obs, s=18, color='#3b6ea5')
lim = max(q.qbon.max(), q.T_obs.max()) * 1.1
a.plot([0, lim], [0, lim], ls='--', color='k', lw=0.7)
_ang = a.transData.transform_angles(np.array([45.0]), np.array([[0.0, 0.0]]))[0]
a.text(lim * 0.985, lim * 0.985, 'T_obs = q_bon', rotation=_ang, rotation_mode='anchor',
       fontsize=5.4, color='#444', ha='right', va='bottom')
a.set_xlim(0, lim * 1.06); a.set_ylim(0, lim * 1.06)
a.set_xlabel('Bonferroni null threshold of T (q_bon)'); a.set_ylabel('T observed')
a.set_title('B  T against its null boundary', loc='left', fontsize=8)

a = ax[2]
a.scatter(q.median_cov, q.T_obs, s=18, color='#3b6ea5')
rho = spearmanr(q.median_cov, q.T_obs)
a.set_xscale('log')
a.set_xticks([4, 6, 8, 10]); a.set_xticklabels(['4', '6', '8', '10'])
a.xaxis.set_minor_formatter(NullFormatter())
a.set_xlabel('species median mean coverage (×)'); a.set_ylabel('T observed')
a.set_title(f'C  T vs abundance  (rho = {rho.statistic:.2f})', loc='left', fontsize=8)
fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=2.2)
fig.savefig(f'{OUT}/fig2_qin_species.png'); fig.savefig(f'{OUT}/fig2_qin_species.pdf')

# ---------------- Figure 3 ----------------
fig, ax = plt.subplots(1, 2, figsize=(6.4, 3.4))
mq = q.merge(e[['species', 'perm_p']], on='species', suffixes=('_qin', '_epos'))
a = ax[0]
a.scatter(mq.perm_p_qin, mq.perm_p_epos, s=22, color='#3b6ea5')
a.plot([1e-4, 1], [1e-4, 1], ls='--', color='k', lw=0.7)
a.set_xscale('log'); a.set_yscale('log')
r = spearmanr(mq.perm_p_qin, mq.perm_p_epos)
a.set_xlabel('Qin permutation p'); a.set_ylabel('EPoS permutation p')
a.set_title(f'A  Qin vs EPoS (n = {len(mq)}; rho = {r.statistic:.2f}; p = {r.pvalue:.2f})', loc='left', fontsize=7.5)

ml = q.merge(l[['species', 'perm_p']], on='species', suffixes=('_qin', '_loomba'))
a = ax[1]
a.scatter(ml.perm_p_qin, ml.perm_p_loomba, s=22, color='#3b6ea5')
a.plot([1e-4, 1], [1e-4, 1], ls='--', color='k', lw=0.7)
a.set_xscale('log'); a.set_yscale('log')
a.set_xlabel('Qin permutation p'); a.set_ylabel('Loomba permutation p')
r2 = spearmanr(ml.perm_p_qin, ml.perm_p_loomba)
a.set_title(f'B  Qin vs Loomba (n = {len(ml)}; rho = {r2.statistic:.2f}; p = {r2.pvalue:.2f})', loc='left', fontsize=7.5)

fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=2.2)
fig.savefig(f'{OUT}/fig3_replication.png'); fig.savefig(f'{OUT}/fig3_replication.pdf')

# ---------------- Figure 4 ----------------
fig, ax = plt.subplots(2, 2, figsize=(7.5, 5.8))
t = pd.read_csv(f'{V3}/diag/qin_positive_titration.tsv', sep='\t')
info = pd.read_json(f'{V3}/diag/qin_positive_titration.json', typ='series')
t10 = t[np.isclose(t.frac_injected, 0.10)].iloc[0]
a = ax[0, 0]
a.bar(['before\ninjection', 'after\ninjection'], [info['T_before'], t10['T_median']],
      color=['#a8c4dd', '#c0392b'], width=0.36)
a.set_xlim(-0.55, 1.55)
a.set_ylabel('T observed'); a.set_ylim(0, 0.12)
a.text(0, info['T_before'] + 0.003, f'{info["T_before"]:.4f}', ha='center', fontsize=7)
a.text(1, t10['T_median'] + 0.003, f'{t10["T_median"]:.3f}', ha='center', fontsize=7)
a.text(0.5, 0.105, '10% of sites alt-homozygous in cases; p at permutation floor (5e-5)',
       ha='center', fontsize=5.8)
a.set_title('A  Positive control', loc='left', fontsize=8)

cv = pd.read_csv(f'{V3}/diag/qin_covariate_adjusted_20k.tsv', sep='\t', dtype={'species': str})
a = ax[0, 1]
a.scatter(cv.p_unstrat_20k, cv.p_stratified_cov_20k, s=16, color='#3b6ea5')
a.plot([0, 1], [0, 1], ls='--', color='k', lw=0.7)
a.set_xlabel('unstratified permutation p'); a.set_ylabel('covariate-stratified p')
a.set_title(f'B  Covariate-stratified permutation  ({(cv.p_stratified_cov_20k<0.05).sum()}/{len(cv)} vs {(cv.p_unstrat_20k<0.05).sum()}/{len(cv)})',
            loc='left', fontsize=7.2)

ms = pd.read_csv(f'{V3}/ec2/qin_matchsens_matchsens.tsv', sep='\t', dtype={'species': str})
a = ax[1, 0]
cfgs = ['baseline', 'cal10', 'cal50', 'ratio12', 'ratio13']
nl = {'baseline': int((q.perm_p < 0.05).sum())}
for c in cfgs[1:]:
    d = ms[ms.config == c].dropna(subset=['perm_p'])
    nl[c] = int((d.perm_p < 0.05).sum())
a.bar(range(5), [nl[c] for c in cfgs], color=['#3b6ea5'] + ['#8fb8d8'] * 4)
for i, c in enumerate(cfgs):
    a.text(i, nl[c] + 0.2, str(nl[c]), ha='center', fontsize=7)
a.set_xticks(range(5)); a.set_xticklabels(['baseline\n1:1 0.25SD', '1:1\n0.10SD', '1:1\n0.50SD', '1:2\n0.25SD', '1:3\n0.25SD'], fontsize=5.8)
a.set_ylabel('species with p < 0.05')
a.set_ylim(0, 12)
a.set_title('C  Matching-scheme sensitivity', loc='left', fontsize=8)

a = ax[1, 1]
h = pd.read_csv(f'{V3}/diag/qin_split_half.tsv', sep='\t', dtype={'species': str})
piv = h.pivot_table(index=['species', 'split'], columns='half', values='T_obs').reset_index()
g = piv.groupby('species')[['A', 'B']].median()
import json as _json
ss = _json.load(open(f'{V3}/diag/qin_splits_summary.json'))
nom = set(q[q.perm_p < 0.05].species)
isnom = np.array([s in nom for s in g.index])
a.scatter(g.A[~isnom], g.B[~isnom], s=16, color='#3b6ea5', label=f'other species (n = {(~isnom).sum()})')
a.scatter(g.A[isnom], g.B[isnom], s=18, color='#c0392b', label=f'Qin nominal (p < 0.05; n = {isnom.sum()})')
lim = [0, max(g.A.max(), g.B.max()) * 1.08]
a.plot(lim, lim, ls='--', color='k', lw=0.7)
a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel('T in half A'); a.set_ylabel('T in half B')
a.legend(frameon=False, fontsize=5.6, loc='upper left', handletextpad=0.3)
a.set_title(f'D  Split-half (20 splits; mean rho = {ss["split_half_mean_spearman_T"]:.2f}; '
            f'sign concord. {ss["split_half_mean_sign_concordance"]*100:.0f}%)', loc='left', fontsize=7)
fig.tight_layout(pad=0.9, w_pad=2.6, h_pad=2.8); fig.savefig(f'{OUT}/fig4_controls.png'); fig.savefig(f'{OUT}/fig4_controls.pdf')

# ---------------- Figure S1: QQ ----------------
fig, ax = plt.subplots(1, 3, figsize=(10.6, 3.5))
for axx, fn, lab in [(ax[0], FIG['qlmm'], 'Qin (32 blocks)'),
                     (ax[1], f'{R}/loomba_v1/lmm/lmm_results.tsv', 'Loomba'),
                     (ax[2], f'{R}/epos_lmm_20261222/lmm_results.tsv', 'EPoS')]:
    pv = pd.read_csv(fn, sep='\t', usecols=['p_wald']).p_wald.dropna().values
    pv = np.clip(pv, 1e-300, 1)
    o = -np.log10(np.sort(pv))[::-1]
    ex = -np.log10((np.arange(1, len(pv) + 1) - 0.5) / len(pv))[::-1]
    lam = np.median(chi2.isf(pv, 1)) / chi2.ppf(0.5, 1)
    nstep = max(1, len(pv) // 4000)
    axx.plot(ex[::nstep], o[::nstep], '.', ms=2.5, color='#3b6ea5')
    lim = max(ex.max(), o.max())
    axx.plot([0, lim], [0, lim], ls='--', color='k', lw=0.8)
    axx.set_xlabel('expected -log10 p'); axx.set_ylabel('observed -log10 p')
    axx.set_title(f'{lab}  (n = {len(pv):,}; lambda = {lam:.2f})', loc='left', fontsize=8)
fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=2.2); fig.savefig(f'{OUT}/figS1_qq.png'); fig.savefig(f'{OUT}/figS1_qq.pdf')

# ---------------- Figure S2: v1 incident ----------------
v1 = pd.read_csv(f'{R}/qin_v1/lmm/blocks_summary.tsv', sep='\t', dtype={'species': str})
sig = pd.read_csv(f'{R}/qin_v1/lmm/bonferroni_sig.tsv', sep='\t', dtype={'species': str})
fig, ax = plt.subplots(1, 3, figsize=(8.9, 3.3))
a = ax[0]
ratio = v1.n_case / v1.n_control
a.bar(range(len(v1)), ratio.sort_values().values, color='#c0392b', width=1.0)
a.axhline(1, color='k', lw=0.5)
a.set_xlabel('species block (sorted)'); a.set_ylabel('case : control carriers')
a.set_title('A  v1 carrier composition (max 28:1)', loc='left', fontsize=8)

a = ax[1]
a.scatter(v1.n, v1.n_case, s=14, color='#3b6ea5', label='v1 blocks (n=49)')
bl = pd.read_csv(FIG['qblocks'], sep='\t', dtype={'species': str})
a.scatter(bl.n, bl.n_case, s=14, color='#27ae60', label='v3 blocks (n=32)')
a.set_xlabel('genotyped n'); a.set_ylabel('cases')
a.legend(frameon=False, fontsize=6)
a.set_title('B  n vs case count', loc='left', fontsize=8)

a = ax[2]
a.hist(np.log10(v1.min_p), bins=15, color='#e59866', edgecolor='k', lw=0.3)
a.axvline(np.log10(0.05 / 496471), color='k', ls='--', lw=0.8)
a.axvline(np.log10(sig.p_wald.min()), color='#c0392b', ls=':', lw=1)
a.set_xlabel('log10 min p per block'); a.set_ylabel('blocks')
a.set_title('C  v1 min p (15 Bonferroni hits)', loc='left', fontsize=8)
fig.tight_layout(pad=0.9, w_pad=2.8, h_pad=2.2); fig.savefig(f'{OUT}/figS2_v1_incident.png'); fig.savefig(f'{OUT}/figS2_v1_incident.pdf')

print('figures written to', OUT)
