#!/usr/bin/env python3
"""extra_shrinkage_v16.py — empirical-Bayes shrinkage of species-level delta.

Normal-normal hierarchical model per cohort:
    delta_i ~ N(delta_true_i, se_delta_i^2)
    delta_true_i ~ N(0, tau^2)
with a half-normal prior on tau (scale 0.05; sensitivity 0.02 / 0.10) integrated
on a grid. Outputs:
  results/v16/shrinkage_per_species.tsv
  results/v16/shrinkage_summary.json
  docs/submission/tables/Table_S13_shrinkage.tsv
"""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
S1 = os.path.join(ROOT, 'docs/submission/tables/Table_S1_per_species_three_cohorts.tsv')
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')

d = pd.read_csv(S1, sep='\t', dtype={'species_id': str})
d['delta'] = d['delta'].astype(float)
d['se_delta'] = d['se_delta'].astype(float)


def fit_eb(y, v, prior_scale=0.05, ng=600):
    tau = np.linspace(1e-6, 0.30, ng)
    t2 = tau ** 2
    # grid at previous tau values; likelihood per tau (log)
    ll = np.empty(ng)
    for j in range(ng):
        vv = v + t2[j]
        ll[j] = -0.5 * (np.sum(np.log(vv)) + np.sum(y ** 2 / vv))
    lp = ll + norm.logpdf(tau, 0, prior_scale)
    lp -= lp.max()
    w = np.exp(lp); w /= w.sum()
    # posterior mixture per species
    sh = t2[:, None] / (t2[:, None] + v[None, :])
    m = sh * y[None, :]
    psd = np.sqrt(t2[:, None] * v[None, :] / (t2[:, None] + v[None, :]))
    pm = (w[:, None] * m).sum(0)
    pv = (w[:, None] * (psd ** 2 + m ** 2)).sum(0) - pm ** 2
    psd_tot = np.sqrt(np.maximum(pv, 0.0))
    pgt = (w[:, None] * (norm.sf((0.05 - m) / np.maximum(psd, 1e-300)) +
                         norm.cdf((-0.05 - m) / np.maximum(psd, 1e-300)))).sum(0)
    return dict(tau=tau, w=w, pm=pm, psd=psd_tot, pgt=pgt)


rows = []
summary = {}
for co, g in d.groupby('cohort'):
    y = g['delta'].values
    v = g['se_delta'].values ** 2
    r = fit_eb(y, v, 0.05)
    pm, psd, pgt = r['pm'], r['psd'], r['pgt']
    tau_post_med = float(np.sum(r['w'] * r['tau']))
    sens = {}
    for sc in (0.02, 0.10):
        rs = fit_eb(y, v, sc)
        sens[f'{sc}'] = dict(tau_median=round(float(np.sum(rs['w'] * rs['tau'])), 5),
                             max_abs_shrunk=round(float(np.abs(rs['pm']).max()), 5),
                             max_prob_gt005=float(np.max(rs['pgt'])))
    summary[co] = dict(
        n=int(len(g)),
        tau_posterior_median=round(tau_post_med, 5),
        max_abs_shrunk=round(float(np.abs(pm).max()), 5),
        median_abs_shrunk=round(float(np.median(np.abs(pm))), 5),
        n_post_ci_excl0=int(((pm - 1.96 * psd) > 0).sum() + ((pm + 1.96 * psd) < 0).sum()),
        max_prob_abs_gt005=float(np.max(pgt)),
        n_prob_gt005_gt05=int((pgt > 0.5).sum()),
        prior_sensitivity=sens,
    )
    # per-species output
    for i, (_, row) in enumerate(g.iterrows()):
        rows.append(dict(
            cohort=co, species_id=row['species_id'], species_name=row['species_name'],
            delta=round(float(row['delta']), 5), se_delta=round(float(row['se_delta']), 5),
            delta_shrunk=round(float(pm[i]), 5), post_sd=round(float(psd[i]), 5),
            post_ci_lo=round(float(pm[i] - 1.96 * psd[i]), 5),
            post_ci_hi=round(float(pm[i] + 1.96 * psd[i]), 5),
            P_abs_delta_gt_005=float(pgt[i]),
            delta80=float(row['delta80']), perm_p=float(row['perm_p']),
        ))
    print(co, json.dumps(summary[co], indent=None))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(V, 'shrinkage_per_species.tsv'), sep='\t', index=False)
tbl = out.copy()
tbl['P_abs_delta_gt_005'] = tbl['P_abs_delta_gt_005'].map(lambda x: f'{x:.2e}')
tbl.to_csv(os.path.join(T, 'Table_S13_shrinkage.tsv'), sep='\t', index=False)
with open(os.path.join(V, 'shrinkage_summary.json'), 'w') as f:
    json.dump(summary, f, indent=1)
print('wrote', len(out), 'rows')
