#!/usr/bin/env python3
"""make_figures.py — M3-A 图 1–4 与补充图 S1–S2（数据全部来自 results/ 下已核文件）

输出：docs/figures/fig1_callability.{png,pdf} ... figS2_v1_incident.{png,pdf}
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.stats import chi2, spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
OUT = os.path.join(ROOT, 'docs', 'figures')
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.dpi': 160, 'savefig.bbox': 'tight'})

FIG = dict(qin20k=f'{R}/qin_v1/lmm/fst_probe/qin20k_summary.tsv',
           epos=f'{R}/qin_v1/lmm/fst_probe/epos20k_summary.tsv',
           loomba=f'{R}/qin_extra_20261222/loomba20k_summary.tsv',
           q4blocks=f'{R}/qin_v4/blocks_summary.tsv',
           q4lmm=f'{R}/qin_v4/lmm_results.tsv')

q = pd.read_csv(FIG['qin20k'], sep='\t', dtype={'species': str})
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
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.6))

# A: cohort overview
a = ax[0, 0]
cohorts = ['Qin\n2014', 'Loomba\n2017', 'EPoS']
ncase = [169, 50, 84]
nctrl = [145, 36, 86]
depth = [3.85, 7.21, 7.4]
x = np.arange(3)
a.bar(x, ncase, color='#3b6ea5', label='case')
a.bar(x, nctrl, bottom=ncase, color='#a8c4dd', label='control')
for i in range(3):
    a.text(i, ncase[i] + nctrl[i] + 8, f'{ncase[i]}/{nctrl[i]}', ha='center', fontsize=7)
    a.text(i, (ncase[i] + nctrl[i]) / 2, f'{depth[i]} Gb', ha='center', va='center',
           color='white', fontsize=7, fontweight='bold')
a.set_xticks(x); a.set_xticklabels(cohorts)
a.set_ylabel('samples genotyped'); a.set_ylim(0, 380)
a.set_title('A  Three cohorts: n versus depth', loc='left', fontsize=8)
a.legend(frameon=False, fontsize=7, loc='upper right')

# B: site callable counts
b = ax[0, 1]
h = pd.read_csv(f'{R}/qin_v4/site_callable_hist.tsv', sep='\t')
h = h[h.n_callable_samples <= 150]
b.bar(h.n_callable_samples, h.n_sites, width=1.0, color='#8fb8d8', linewidth=0)
b.set_yscale('log')
b.axvline(8, color='#c0392b', lw=1, ls='-')
b.axvline(12, color='k', lw=1, ls='--')
b.axvline(30, color='k', lw=1, ls=':')
b.text(9, b.get_ylim()[1] * 0.4, 'median 8/308', fontsize=6.5, color='#c0392b')
b.text(14, b.get_ylim()[1] * 0.1, '12: group minimum', fontsize=6.5)
b.set_xlabel('callable samples per site (of 308)')
b.set_ylabel('number of sites (log)')
b.set_title('B  Per-site callability in Qin (6.48 M sites)', loc='left', fontsize=8)

# C: funnel
c = ax[1, 0]
steps = ['catalog', 'detected', 'carried\n≥40', 'balanced\n≥20/group', 'blocks\n(≥50 sites)']
vals = [881, 862, 697, 332, 27]
c.bar(range(5), vals, color=['#cccccc', '#a8c4dd', '#6fa8dc', '#3b6ea5', '#c0392b'])
for i, v in enumerate(vals):
    c.text(i, v + 18, str(v), ha='center', fontsize=7)
c.set_xticks(range(5)); c.set_xticklabels(steps, fontsize=6.5)
c.set_ylabel('species (Qin)'); c.set_ylim(0, 1000)
c.set_title('C  Species attrition: detection to testability', loc='left', fontsize=8)

# D: theory vs observed
d = ax[1, 1]
ps = np.logspace(-4.2, -1.5, 300)
L = 3e6
for D, col, lab in [(4e9, '#c0392b', 'D = 4 Gb'), (7e9, '#2c7fb8', 'D = 7 Gb'), (20e9, '#7fbf7b', 'D = 20 Gb')]:
    d.plot(ps * 100, p_call(D * ps / L), color=col, lw=1.4, label=lab)
d.axhline(0.8, color='k', ls=':', lw=0.8)
d.text(0.007, 0.86, '80%: D ≈ 2.3·L/p', fontsize=6, ha='left')
d.set_xlim(0.006, 3)
# empirical points: implied p from observed callable fraction
per = pd.read_csv(f'{R}/qin_v4/site_callable_per_species.tsv', sep='\t', dtype={'species': str})
blocks = set(pd.read_csv(FIG['q4blocks'], sep='\t', dtype={'species': str}).species)
per['frac'] = per['median'] / 308.0
per = per[(per['frac'] > 0) & (per['frac'] < 1)]


def invert(f):
    try:
        return brentq(lambda lam: p_call(lam) - f, 1e-4, 500)
    except ValueError:
        return np.nan


per['lam'] = [invert(f) for f in per['frac']]
per['p_hat'] = per['lam'] * L / 3.85e9
m = per[per.species.isin(blocks)]
o = per[~per.species.isin(blocks)]
d.scatter(o.p_hat * 100, o.frac, s=3, color='#999999', alpha=0.5, lw=0)
d.scatter(m.p_hat * 100, m.frac, s=18, color='#f39c12', edgecolor='k', lw=0.4,
          label='27 testable blocks', zorder=3)
d.set_xscale('log'); d.set_yscale('log')
d.set_xlabel('species relative abundance p (%)  [implied]')
d.set_ylabel('callable fraction of samples')
d.set_ylim(1e-3, 1.05)
d.set_title('D  Poisson ceiling vs observed callability', loc='left', fontsize=8)
d.legend(frameon=False, fontsize=5.5, loc='lower right')

fig.tight_layout()
fig.savefig(f'{OUT}/fig1_callability.png'); fig.savefig(f'{OUT}/fig1_callability.pdf')

# ---------------- Figure 2 ----------------
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
q2 = q.sort_values('perm_p').reset_index(drop=True)
q2['nlp'] = -np.log10(q2.perm_p)
a = ax[0]
a.scatter(range(1, len(q2) + 1), q2.nlp, color='#3b6ea5', s=22)
a.axhline(-np.log10(0.05 / len(q2)), color='#c0392b', ls='--', lw=1, label='Bonferroni 1.85e-3')
a.axhline(-np.log10(0.05), color='k', ls=':', lw=1, label='p = 0.05')
for i, (dx, dy) in enumerate([(1.2, 0.55), (2.2, 0.30), (2.6, 0.02), (1.8, -0.28)]):
    a.annotate(NAME[q2.species[i]], (i + 1.0, q2.nlp[i]), xytext=(i + 1.0 + dx, q2.nlp[i] + dy),
               fontsize=5.3, arrowprops=dict(arrowstyle='-', lw=0.4))
a.set_xlim(0, 30); a.set_ylim(0, 4.0)
a.set_xlabel('rank'); a.set_ylabel('-log10 permutation p')
a.legend(frameon=False, fontsize=5.5, loc='lower left'); a.set_title('A  Qin, 27 testable species', loc='left', fontsize=8)

a = ax[1]
a.scatter(q.rand_split_p95, q.T_obs, s=18, color='#3b6ea5')
lim = max(q.rand_split_p95.max(), q.T_obs.max()) * 1.1
a.plot([0, lim], [0, lim], ls='--', color='k', lw=0.7)
a.set_xlabel('random-split 95th pct of T'); a.set_ylabel('T observed')
a.set_xticks([0, 0.002, 0.005, 0.008, 0.010]); a.set_yticks([0, 0.002, 0.005, 0.008, 0.010])
a.set_title('B  T against split-half null', loc='left', fontsize=8)

a = ax[2]
a.scatter(q.median_cov, q.T_obs, s=18, color='#3b6ea5')
rho = spearmanr(q.median_cov, q.T_obs)
a.set_xscale('log')
a.set_xticks([4, 6, 10, 20]); a.set_xticklabels(['4', '6', '10', '20'])
a.set_xlabel('species median coverage (proxy)'); a.set_ylabel('T observed')
a.set_title(f'C  T vs abundance  (rho = {rho.statistic:.2f})', loc='left', fontsize=8)
fig.tight_layout(); fig.savefig(f'{OUT}/fig2_qin_species.png'); fig.savefig(f'{OUT}/fig2_qin_species.pdf')

# ---------------- Figure 3 ----------------
fig, ax = plt.subplots(1, 3, figsize=(8.4, 2.9))
mq = q.merge(e[['species', 'perm_p']], on='species', suffixes=('_qin', '_epos'))
a = ax[0]
a.scatter(mq.perm_p_qin, mq.perm_p_epos, s=22, color='#3b6ea5')
a.plot([1e-4, 1], [1e-4, 1], ls='--', color='k', lw=0.7)
a.set_xscale('log'); a.set_yscale('log')
r = spearmanr(mq.perm_p_qin, mq.perm_p_epos)
a.set_xlabel('Qin permutation p'); a.set_ylabel('EPoS permutation p')
a.set_title(f'A  Qin vs EPoS (n = {len(mq)}; rho = {r.statistic:.2f})', loc='left', fontsize=8)

ml = q.merge(l[['species', 'perm_p']], on='species', suffixes=('_qin', '_loomba'))
a = ax[1]
a.scatter(ml.perm_p_qin, ml.perm_p_loomba, s=22, color='#3b6ea5')
a.plot([1e-4, 1], [1e-4, 1], ls='--', color='k', lw=0.7)
a.set_xscale('log'); a.set_yscale('log')
a.set_xlabel('Qin permutation p'); a.set_ylabel('Loomba permutation p')
r2 = spearmanr(ml.perm_p_qin, ml.perm_p_loomba)
a.set_title(f'B  Qin vs Loomba (n = {len(ml)}; rho = {r2.statistic:.2f})', loc='left', fontsize=8)

a = ax[2]
sets = {'Qin': q, 'EPoS': e, 'Loomba': l}
names = list(sets)
ov = []
for i in range(3):
    for j in range(i + 1, 3):
        A = set(sets[names[i]].nsmallest(10, 'perm_p').species)
        B = set(sets[names[j]].nsmallest(10, 'perm_p').species)
        ov.append((f'{names[i]}\n{names[j]}', len(A & B)))
a.bar([o[0] for o in ov], [o[1] for o in ov], color='#c0392b')
a.set_ylim(0, 10); a.set_ylabel('overlap of top-10 species')
a.tick_params(axis='x', labelsize=6)
a.set_title('C  Rank overlap between cohorts', loc='left', fontsize=8)
fig.tight_layout(); fig.savefig(f'{OUT}/fig3_replication.png'); fig.savefig(f'{OUT}/fig3_replication.pdf')

# ---------------- Figure 4 ----------------
fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.2))
a = ax[0, 0]
a.bar(['before\ninjection', 'after\ninjection'], [0.0027, 0.0763], color=['#a8c4dd', '#c0392b'])
a.set_ylabel('T observed'); a.set_ylim(0, 0.105)
a.text(0, 0.004, '0.0027', ha='center', fontsize=7)
a.text(1, 0.079, '0.0763', ha='center', fontsize=7)
a.text(0.5, 0.092, '10% of sites alt-homozygous in cases; p at permutation floor (0.0005)',
       ha='center', fontsize=6)
a.set_title('A  Positive control', loc='left', fontsize=8)

st = pd.read_csv(f'{R}/qin_v1/lmm/fst_probe/fst_strat_summary.tsv', sep='\t', dtype={'species': str})
a = ax[0, 1]
a.scatter(st.p_unstrat, st.p_stratified, s=16, color='#3b6ea5')
a.plot([0, 1], [0, 1], ls='--', color='k', lw=0.7)
a.set_xlabel('unstratified permutation p'); a.set_ylabel('breadth-stratified p')
a.set_title(f'B  Stratified permutation  ({(st.p_stratified<0.05).sum()}/27 vs {(st.p_unstrat<0.05).sum()}/27 at p<0.05)',
            loc='left', fontsize=7.5)

mt = pd.read_csv(f'{R}/qin_v1/lmm/fst_probe/fst_match_summary.tsv', sep='\t', dtype={'species': str})
mm = q.merge(mt[['species', 'p_matched']], on='species')
a = ax[1, 0]
a.scatter(mm.perm_p, mm.p_matched, s=16, color='#3b6ea5')
a.plot([0, 1], [0, 1], ls='--', color='k', lw=0.7)
a.set_xlabel('Qin permutation p (20,000)'); a.set_ylabel('library-size-matched p')
a.set_title(f'C  Library-size matching  ({(mt.p_matched<0.05).sum()}/27 at p<0.05)', loc='left', fontsize=8)

a = ax[1, 1]
a.hist(mt.frac_negative, bins=12, color='#8fb8d8', edgecolor='k', lw=0.3)
a.axvline(0.5, color='#c0392b', ls='--')
a.set_xlabel('fraction of negative-direction sites'); a.set_ylabel('species')
a.set_title('D  Directionality (median 0.51)', loc='left', fontsize=8)
fig.tight_layout(); fig.savefig(f'{OUT}/fig4_controls.png'); fig.savefig(f'{OUT}/fig4_controls.pdf')

# ---------------- Figure S1: QQ ----------------
fig, ax = plt.subplots(1, 3, figsize=(10.2, 3.2))
for axx, fn, lab in [(ax[0], FIG['q4lmm'], 'Qin v4'),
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
fig.tight_layout(); fig.savefig(f'{OUT}/figS1_qq.png'); fig.savefig(f'{OUT}/figS1_qq.pdf')

# ---------------- Figure S2: v1 incident ----------------
v1 = pd.read_csv(f'{R}/qin_v1/lmm/blocks_summary.tsv', sep='\t', dtype={'species': str})
sig = pd.read_csv(f'{R}/qin_v1/lmm/bonferroni_sig.tsv', sep='\t', dtype={'species': str})
fig, ax = plt.subplots(1, 3, figsize=(8.6, 2.9))
a = ax[0]
ratio = v1.n_case / v1.n_control
a.bar(range(len(v1)), ratio.sort_values().values, color='#c0392b', width=1.0)
a.axhline(1, color='k', lw=0.5)
a.set_xlabel('species block (sorted)'); a.set_ylabel('case : control carriers')
a.set_title('A  v1 carrier composition (max 28:1)', loc='left', fontsize=8)

a = ax[1]
a.scatter(v1.n, v1.n_case, s=14, color='#3b6ea5', label='v1 blocks (n=49)')
bl = pd.read_csv(FIG['q4blocks'], sep='\t')
a.scatter(bl.n, bl.n_case, s=14, color='#27ae60', label='v4 blocks (n=27)')
a.set_xlabel('genotyped n'); a.set_ylabel('cases')
a.legend(frameon=False, fontsize=6)
a.set_title('B  n vs case count', loc='left', fontsize=8)

a = ax[2]
a.hist(np.log10(v1.min_p), bins=15, color='#e59866', edgecolor='k', lw=0.3)
a.axvline(np.log10(0.05 / 496471), color='k', ls='--', lw=0.8)
a.axvline(np.log10(sig.p_wald.min()), color='#c0392b', ls=':', lw=1)
a.set_xlabel('log10 min p per block'); a.set_ylabel('blocks')
a.set_title(f'C  v1 min p (15 Bonferroni hits)', loc='left', fontsize=8)
fig.tight_layout(); fig.savefig(f'{OUT}/figS2_v1_incident.png'); fig.savefig(f'{OUT}/figS2_v1_incident.pdf')

print('figures written to', OUT)
