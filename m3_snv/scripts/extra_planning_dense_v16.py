#!/usr/bin/env python3
"""extra_planning_dense_v16.py — summarize dense planning curves (5 draws/level).

Reads results/v16/plan_dense_{qin,loomba,epos}_plan.tsv
Writes:
  results/v16/planning_dense_curve.tsv   all draws + cohort
  results/v16/planning_dense_levels.tsv  per pair-count level (n, mean, sd, min, max)
  results/v16/planning_dense_fit.json    c, R2, log-log slope, bootstrap CI, P for delta*
"""
import os, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
CO = ['qin', 'loomba', 'epos']
B = 4000
rng = np.random.default_rng(20261223)

curves = []; levels = []; fit = {}
for co in CO:
    d = pd.read_csv(f'{V}/plan_dense_{co}_plan.tsv', sep='\t')
    d['cohort'] = co
    d = d[d['d80'].notna()]
    curves.append(d)
    g = d.groupby('pairs').agg(n=('d80', 'size'), d80_mean=('d80', 'mean'), d80_sd=('d80', 'std'),
                               d80_min=('d80', 'min'), d80_max=('d80', 'max')).reset_index()
    g['cohort'] = co
    levels.append(g)
    # fit through origin: d80 = c / sqrt(P)
    x = 1.0 / np.sqrt(g['pairs'].values)
    y = g['d80_mean'].values
    c = float(np.sum(x * y) / np.sum(x * x))
    yhat = c * x
    ss_res = float(np.sum((y - yhat) ** 2)); ss_tot = float(np.sum((y - y.mean()) ** 2))
    r2 = 1 - ss_res / ss_tot
    slope = float(np.polyfit(np.log(g['pairs'].values), np.log(y), 1)[0])
    # OLS standard error of the through-origin slope on level means (n levels)
    from scipy import stats as _st
    nlev = len(g)
    s2 = float(np.sum((y - c * x) ** 2) / max(nlev - 1, 1))
    se_c = float(np.sqrt(s2 / np.sum(x * x)))
    tcrit = float(_st.t.ppf(0.975, nlev - 1)) if nlev > 1 else np.nan
    lo, hi = c - tcrit * se_c, c + tcrit * se_c
    gg = g.sort_values('pairs')
    extra = {}
    if co == 'loomba':
        gh = gg[gg['pairs'] >= 20]
        xh = 1.0 / np.sqrt(gh['pairs'].values); yh = gh['d80_mean'].values
        ch = float(np.sum(xh * yh) / np.sum(xh * xh))
        extra = dict(c_pairs_ge20=round(ch, 4),
                     pairs_needed_ge20={f'{t}': round((ch / t) ** 2, 1) for t in (0.05, 0.04, 0.03, 0.02)})
    fit[co] = dict(c=round(c, 4), c_ci_low=round(float(lo), 4), c_ci_high=round(float(hi), 4),
                   r2=round(r2, 4), loglog_slope=round(slope, 3),
                   pairs_tested=int(d['pairs'].min()), pairs_max=int(d['pairs'].max()),
                   n_draws_total=int(len(d)),
                   d80_at_max=round(float(gg['d80_mean'].iloc[-1]), 4),
                   pairs_needed={f'{t}': round((c / t) ** 2, 1) for t in (0.05, 0.04, 0.03, 0.02)},
                   pairs_needed_ci={
                       f'{t}': [round((lo / t) ** 2, 1), round((hi / t) ** 2, 1)] for t in (0.05, 0.04, 0.03, 0.02)},
                   **extra)
    print(co, fit[co])

pd.concat(curves).to_csv(f'{V}/planning_dense_curve.tsv', sep='\t', index=False)
pd.concat(levels).to_csv(f'{V}/planning_dense_levels.tsv', sep='\t', index=False)
json.dump(fit, open(f'{V}/planning_dense_fit.json', 'w'), indent=1)
print('written')
