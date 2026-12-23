#!/usr/bin/env python3
"""extra_make_fig5.py — 新增图 5（补充分析）：检出力边界 + 技术批次检验
A  Qin 阳性对照梯度滴定：检出率 vs δf（√T）
B  EPoS 批次检验：名义 p<0.05 命中数（canonical vs HiSeq-only vs same-block）
C  Qin run accession 与结局（技术结构）
D  Qin 随机对半 T 复现
输出：docs/figures/fig5_extra.{png,pdf}
"""
import os, json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
X = os.path.join(ROOT, 'results/qin_extra_20261222')
OUT = os.path.join(ROOT, 'docs/figures')
plt.rcParams.update({'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False,
                     'figure.dpi': 160, 'savefig.bbox': 'tight'})

fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.8))

# ---- A: detection boundary ----
a = ax[0, 0]
t = pd.read_csv(f'{X}/qin_positive_titration.tsv', sep='\t')
info = json.load(open(f'{X}/qin_positive_titration.json'))
a.plot(t.delta_f_median, t.detection_frac_p05, '-o', color='#3b6ea5', ms=4, lw=1, label='p < 0.05')
a.plot(t.delta_f_median, t.detection_frac_p001, '-s', color='#c0392b', ms=3.5, lw=1, label='p < 0.001')
a.axvline(info['null_p95_delta_f'], ls='--', color='#555', lw=0.8)
a.text(info['null_p95_delta_f'] + 0.01, 0.08, f"null 95%\nδf={info['null_p95_delta_f']:.3f}", fontsize=6, color='#333')
a.axvspan(0.044, 0.083, color='#f2c14e', alpha=0.25, lw=0)
a.text(0.056, 0.43, 'observed Qin\ntop-8 √T', ha='center', fontsize=5.2, color='#7a4b00')
a.set_xlabel('injected δf (√T)'); a.set_ylabel('detection rate (of 20 draws)')
a.set_ylim(-0.03, 1.12); a.set_xlim(0.047, 0.62)
a.set_xscale('log')
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
a.xaxis.set_major_locator(FixedLocator([0.05, 0.1, 0.2, 0.4]))
a.xaxis.set_major_formatter(FixedFormatter(['0.05', '0.10', '0.20', '0.40']))
a.xaxis.set_minor_locator(NullLocator())
a.legend(loc='lower right', fontsize=6, frameon=False)
for _, r in t.iterrows():
    a.annotate(f"{int(r.n_sites_injected)}", (r.delta_f_median, 1.045), ha='center', fontsize=5.0, color='#666')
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

# ---- C: Qin run accession ----
a = ax[1, 0]
q = pd.read_csv(os.path.join(ROOT, 'metadata/qin_samplesheet.tsv'), sep='\t')
q['run_n'] = q.run_id.str.extract(r'(\d+)').astype(int)
bs = json.load(open(f'{X}/qin_batch_structure.json'))
rng = np.random.default_rng(1)
for i, (val, col, lab) in enumerate([(0, '#3b6ea5', 'control'), (1, '#c0392b', 'case')]):
    x = q.loc[q.outcome_binary == val, 'run_n'].values
    a.scatter(x, i + rng.uniform(-0.28, 0.28, len(x)), s=5, color=col, alpha=0.6, lw=0, label=lab)
for val, col in [(0, '#3b6ea5'), (1, '#c0392b')]:
    med = q.loc[q.outcome_binary == val, 'run_n'].median()
    a.plot([med, med], [val - 0.35, val + 0.35], color='k', lw=1.2)
a.set_yticks([0, 1]); a.set_yticklabels(['control', 'case'])
a.set_xlabel('SRA run accession number')
a.set_title(f'C  Qin run order vs outcome  (AUC {bs["run_auc"]:.2f}; block χ² p = {bs["block_chi2_p"]:.1e})',
            loc='left', fontsize=7.5)

# ---- D: split-half ----
a = ax[1, 1]
h = pd.read_csv(f'{X}/qin_split_half.tsv', sep='\t', dtype={'species': str})
piv = h.pivot_table(index=['species', 'split'], columns='half', values='T_obs').reset_index()
g = piv.groupby('species')[['A', 'B']].median()
ss = json.load(open(f'{X}/qin_splits_summary.json'))
q20 = pd.read_csv(os.path.join(ROOT, 'results/qin_v1/lmm/fst_probe/qin20k_summary.tsv'), sep='\t', dtype={'species': str})
top8 = q20.nsmallest(8, 'perm_p').species.tolist()
col = ['#c0392b' if s in top8 else '#3b6ea5' for s in g.index]
a.scatter(g.A, g.B, s=18, c=col)
lim = [0, max(g.A.max(), g.B.max()) * 1.08]
a.plot(lim, lim, ls='--', color='k', lw=0.7)
a.set_xlim(lim); a.set_ylim(lim)
a.set_xlabel('T in half A'); a.set_ylabel('T in half B')
a.set_title(f'D  Qin split-half (20 splits; mean rho = {ss["split_half_mean_spearman_T"]:.2f}; '
            f'sign concord. {ss["split_half_mean_sign_concordance"]*100:.0f}%)', loc='left', fontsize=7)

fig.tight_layout()
fig.savefig(f'{OUT}/fig5_extra.png')
fig.savefig(f'{OUT}/fig5_extra.pdf')
print('written', f'{OUT}/fig5_extra.png')
