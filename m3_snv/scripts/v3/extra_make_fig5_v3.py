#!/usr/bin/env python3
"""extra_make_fig5_v3.py — v3.0 Figure 5 (supplementary analyses): detection boundary
+ technical batch structure on the 237 unique Qin subjects."""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V3 = os.path.join(ROOT, 'results/v3_20261223')
X = os.path.join(ROOT, 'results/qin_extra_20261222')
OUT = os.path.join(ROOT, 'docs/figures')
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.titlepad': 10, 'figure.dpi': 160, 'savefig.bbox': 'tight',
                     'font.sans-serif': ['Arial', 'DejaVu Sans']})

fig, ax = plt.subplots(2, 2, figsize=(7.7, 6.3))

# ---- A: detection boundary (all-sample design, 237 subjects) ----
a = ax[0, 0]
t = pd.read_csv(f'{V3}/diag/qin_positive_titration.tsv', sep='\t')
info = json.load(open(f'{V3}/diag/qin_positive_titration.json'))
a.plot(t.delta_f_median, t.detection_frac_p05, '-o', color='#3b6ea5', ms=4, lw=1, label='p < 0.05')
a.plot(t.delta_f_median, t.detection_frac_p001, '-s', color='#c0392b', ms=3.5, lw=1, label='p < 0.001')
a.axvline(info['null_p95_delta_f'], ls='--', color='#555', lw=0.8)
q = pd.read_csv(f'{V3}/species/qin_canon_species.tsv', sep='\t', dtype={'species': str})
top8 = q.nsmallest(8, 'perm_p')
lo8, hi8 = np.sqrt(top8.T_obs).min(), np.sqrt(top8.T_obs).max()
a.axvspan(lo8, hi8, color='#f2c14e', alpha=0.25, lw=0)
a.annotate('observed Qin top-8 √T\n(0.048–0.088)', xy=(hi8, 0.70), xytext=(0.115, 0.72),
           fontsize=5.6, color='#7a4b00', va='center',
           arrowprops=dict(arrowstyle='->', lw=0.5, color='#8a5a00'),
           bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#e0c27a', lw=0.4, alpha=0.95))
a.annotate(f"null 95%\n$\\delta_f$ = {info['null_p95_delta_f']:.3f}", xy=(info['null_p95_delta_f'], 0.38),
           xytext=(0.115, 0.36), fontsize=5.6, color='#333', va='center',
           arrowprops=dict(arrowstyle='->', lw=0.5, color='#555'),
           bbox=dict(boxstyle='round,pad=0.22', fc='white', ec='#cccccc', lw=0.4, alpha=0.95))
a.set_xlabel('injected δf (√T)'); a.set_ylabel('detection rate (of 20 draws)')
a.set_ylim(-0.03, 1.20); a.set_xlim(0.047, 0.62)
a.set_xscale('log')
a.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.4]))
a.xaxis.set_major_formatter(FixedFormatter(['0.05', '0.10', '0.20', '0.40']))
a.xaxis.set_minor_locator(NullLocator())
a.legend(loc='lower right', fontsize=6, frameon=False)
for k, (_, r) in enumerate(t.iterrows()):
    yv = 1.135 if k == 1 else 1.045
    a.annotate(f'{int(r.n_sites_injected)}', (r.delta_f_median, yv), ha='center', va='center',
               fontsize=5.0, color='#555',
               bbox=dict(boxstyle='square,pad=0.04', fc='white', ec='none', alpha=0.9))
a.set_title('A  Positive-control titration (sites injected above)', loc='left', fontsize=8)

# ---- B: EPoS batch ----
a = ax[0, 1]
res = json.load(open(f'{X}/epos_batch_summary_analysis.json'))
labels = ['canonical\n(all 170)', 'HiSeq 2500\nonly', 'same run-\nblock pairs']
obs = [res['canon_nominal'], res['hiseq']['nominal'], res['sameblock']['nominal']]
n = [res['n_canonical'], res['hiseq']['n_tested'], res['sameblock']['n_tested']]
exp = [0.05 * x for x in n]
xs = np.arange(3)
a.bar(xs - 0.18, obs, width=0.34, color='#c0392b', label='observed p<0.05')
a.bar(xs + 0.18, exp, width=0.34, color='#bbbbbb', label='expected (5%)')
for i in range(3):
    a.text(xs[i] - 0.18, obs[i] + 0.5, f'{obs[i]}/{n[i]}', ha='center', fontsize=6.2)
a.set_xticks(xs); a.set_xticklabels(labels, fontsize=6.5)
a.set_ylabel('species with nominal p < 0.05')
a.legend(fontsize=6, frameon=False, loc='upper right')
a.set_title('B  EPoS: nominal hits after removing batch structure', loc='left', fontsize=8)

# ---- C: Qin run accession (237 primary runs) ----
a = ax[1, 0]
qm = pd.read_csv(f'{V3}/inputs/qin_meta_primary.tsv', sep='\t')
qm['run_n'] = qm.run_id.str.extract(r'(\d+)').astype(int)
qm['outcome_binary'] = qm['outcome_binary'].astype(int)
bs = json.load(open(f'{V3}/diag/qin_batch_structure.json'))
rng = np.random.default_rng(1)
for val, col, lab in [(0, '#3b6ea5', 'control'), (1, '#c0392b', 'case')]:
    y = qm.loc[qm.outcome_binary == val, 'run_n'].values
    a.scatter(val + rng.uniform(-0.24, 0.24, len(y)), y, s=5, color=col, alpha=0.6, lw=0)
for val in (0, 1):
    med = qm.loc[qm.outcome_binary == val, 'run_n'].median()
    a.plot([val - 0.28, val + 0.28], [med, med], color='k', lw=1.2)
a.set_xticks([0, 1]); a.set_xticklabels(['control', 'case'])
a.set_xlim(-0.55, 1.55)
a.set_ylabel('SRA run accession number')
a.set_title(f'C  Qin run order vs outcome  (AUC {bs["run_auc"]:.2f}; block χ² p = {bs["block_chi2_p"]:.1e})',
            loc='left', fontsize=7.5)

# ---- D: split-half ----
a = ax[1, 1]
h = pd.read_csv(f'{V3}/diag/qin_split_half.tsv', sep='\t', dtype={'species': str})
piv = h.pivot_table(index=['species', 'split'], columns='half', values='T_obs').reset_index()
g = piv.groupby('species')[['A', 'B']].median()
ss = json.load(open(f'{V3}/diag/qin_splits_summary.json'))
top8s = set(q.nsmallest(8, 'perm_p').species)
m = np.array([s in top8s for s in g.index])
a.scatter(g.A[~m], g.B[~m], s=18, color='#3b6ea5', label=f'other species (n = {(~m).sum()})')
a.scatter(g.A[m], g.B[m], s=18, color='#c0392b', label=f'Qin nominal species (p < 0.05; n = {m.sum()})')
lim = [0, max(g.A.max(), g.B.max()) * 1.08]
a.plot(lim, lim, ls='--', color='k', lw=0.7)
a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel('T in half A'); a.set_ylabel('T in half B')
a.legend(frameon=False, fontsize=5.6, loc='upper left', handletextpad=0.3)
a.set_title(f'D  Qin split-half (20 splits; mean rho = {ss["split_half_mean_spearman_T"]:.2f}; '
            f'sign concord. {ss["split_half_mean_sign_concordance"]*100:.0f}%)', loc='left', fontsize=7)

fig.tight_layout(pad=0.9, w_pad=2.6, h_pad=2.8)
fig.savefig(f'{OUT}/fig5_extra.png')
fig.savefig(f'{OUT}/fig5_extra.pdf')
print('written', f'{OUT}/fig5_extra.png')
