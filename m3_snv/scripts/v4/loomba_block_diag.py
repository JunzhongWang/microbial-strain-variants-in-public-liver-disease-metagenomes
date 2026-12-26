#!/usr/bin/env python3
"""loomba_block_diag.py — per-block diagnostics of the Loomba site-level LMM
(Step 1 of Loomba_diagnostic_plan.md; PH-04 / Major 7).

Reads results/loomba_v1/lmm/lmm_results.tsv and produces:
  results/v18_20261224/loomba_diag/block_summary.tsv
  docs/revision_v4/figures/figS7_loomba_qq_blocks.{png,pdf}

Metrics per species block (all p_wald finite):
  n_sites, n_med (median per-site n), af_med
  lambda        = median(chi2) / chi2.ppf(0.5, 1)                  (0.4549)
  lambda_trim   = median(chi2 | p <= 0.5) / chi2.ppf(0.75, 1)      (1.3233)
                  -- the 1.25 headline lambda is computed on all sites; the
                     mass of p ~ 1 inflates chi2 near 0 and depresses the median.
                     After dropping the p > 0.5 mass the null reference is the
                     median of the truncated chi2_1 distribution, 1.3233.
  n05 / e05     = observed vs 0.05 * n p < 0.05
  n001 / e001   = observed vs 0.001 * n p < 0.001
  med_p         = median p
  frac_p1       = fraction p_wald >= 0.999 (numerically ~1; mean-imputation
                  compression signature)
  frac_p_gt05   = fraction p > 0.5
"""
import os
import sys
import argparse
import numpy as np
import pandas as pd
from scipy.stats import chi2

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
plt.rcParams.update({
    'font.family': 'sans-serif',
    'font.sans-serif': ['Arial', 'Helvetica', 'DejaVu Sans'],
    'font.size': 7.2,
    'axes.spines.top': False,
    'axes.spines.right': False,
    'figure.dpi': 160,
    'savefig.bbox': 'tight',
})


def block_metrics(g):
    p = np.clip(g['p_wald'].values.astype(float), 1e-300, 1.0)
    c2 = chi2.isf(p, 1)
    lam = np.median(c2) / chi2.ppf(0.5, 1)
    m = p <= 0.5
    lam_trim = (np.median(c2[m]) / chi2.ppf(0.75, 1)) if m.sum() > 0 else np.nan
    return dict(
        n_sites=int(len(p)),
        n_med=float(np.median(g['n'].values)),
        af_med=float(np.median(g['af'].values)),
        lambda_=round(float(lam), 3),
        lambda_trim=round(float(lam_trim), 3),
        n05=int((p < 0.05).sum()),
        e05=round(0.05 * len(p), 1),
        n001=int((p < 1e-3).sum()),
        e001=round(0.001 * len(p), 1),
        min_p=float(p.min()),
        med_p=round(float(np.median(p)), 3),
        frac_p1=round(float((p >= 0.999).mean()), 3),
        frac_p_gt05=round(float((p > 0.5).mean()), 3),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lmm', default=os.path.join(ROOT, 'results/loomba_v1/lmm/lmm_results.tsv'))
    ap.add_argument('--out', default=os.path.join(ROOT, 'results/v18_20261224/loomba_diag'))
    ap.add_argument('--figdir', default=os.path.join(ROOT, 'docs/revision_v4/figures'))
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)
    os.makedirs(args.figdir, exist_ok=True)

    d = pd.read_csv(args.lmm, sep='\t', dtype={'species': str})
    d = d.dropna(subset=['p_wald'])
    # consistent ordering: by n_sites descending (largest blocks first)
    order = d.groupby('species').size().sort_values(ascending=False).index.tolist()

    rows = []
    for s in order:
        g = d[d['species'] == s]
        r = block_metrics(g)
        r['species'] = s
        rows.append(r)
    b = pd.DataFrame(rows)[['species', 'n_sites', 'n_med', 'af_med', 'n05', 'e05', 'n001', 'e001',
                            'min_p', 'med_p', 'lambda_', 'lambda_trim', 'frac_p1', 'frac_p_gt05']]
    b.to_csv(os.path.join(args.out, 'block_summary.tsv'), sep='\t', index=False)

    # ---------------- figure: 3 x 5 QQ panels ----------------
    n = len(order)
    ncol = 3
    nrow = int(np.ceil(n / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 2.55 * nrow), sharex=False, sharey=False)
    axes = np.atleast_2d(axes).ravel()
    for ax in axes[n:]:
        ax.set_visible(False)

    for ax, s in zip(axes, order):
        g = d[d['species'] == s]
        p = np.sort(np.clip(g['p_wald'].values.astype(float), 1e-300, 1.0))  # ascending; -log10((i-.5)/m) pairs the smallest p with the largest expected
        m = len(p)
        exp = -np.log10((np.arange(1, m + 1) - 0.5) / m)
        obs = -np.log10(p)
        ax.plot([0, 4], [0, 4], color='#999', lw=0.8, ls='--', zorder=1)
        ax.scatter(exp, obs, s=3.2, color='#2c6fae', alpha=0.6, lw=0, zorder=2, rasterized=True)
        ax.set_xlim(-0.1, 4.0)
        ax.set_ylim(-0.1, max(4.0, min(6.0, obs.max() + 0.3)))
        r = b.loc[b['species'] == s].iloc[0]
        lab = (f'{s}\nn={int(r.n_sites):,}  λ={r.lambda_:.2f}  λtr={r.lambda_trim:.2f}\n'
               f'$P$<.05 {int(r.n05)}/{r.e05:.0f}  $P$≈1 {r.frac_p1 * 100:.0f}%')
        ax.text(0.04, 0.96, lab, transform=ax.transAxes, va='top', ha='left', fontsize=5.4,
                color='#222', linespacing=1.15,
                bbox=dict(boxstyle='round,pad=0.18', fc='white', ec='none', alpha=0.75))
        ax.tick_params(labelsize=6.0, length=2.5, pad=1.5)
        ax.set_xlabel('expected $-\\log_{10} P$', fontsize=6.0, labelpad=1.5)
        ax.set_ylabel('observed $-\\log_{10} P$', fontsize=6.0, labelpad=1.5)

    fig.suptitle('Loomba site-level LMM: per-block QQ (15 species blocks; dashed = null)',
                 fontsize=8.2, y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.985], h_pad=1.0, w_pad=0.8)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(args.figdir, f'figS7_loomba_qq_blocks.{ext}'))
    plt.close(fig)

    print(b.to_string(index=False))
    print('\nblocks:', len(b), '| lambda range %.2f-%.2f' % (b.lambda_.min(), b.lambda_.max()),
          '| lambda_trim range %.2f-%.2f' % (b.lambda_trim.min(), b.lambda_trim.max()))
    print('blocks with n05<e05: %d/%d' % ((b.n05 < b.e05).sum(), len(b)),
          '| lambda_trim>1.2: %d' % (b.lambda_trim > 1.2).sum())
    print('written', os.path.join(args.out, 'block_summary.tsv'))
    print('written', os.path.join(args.figdir, 'figS7_loomba_qq_blocks.png'))


if __name__ == '__main__':
    main()
