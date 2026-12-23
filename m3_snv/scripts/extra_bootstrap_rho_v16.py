#!/usr/bin/env python3
"""extra_bootstrap_rho_v16.py — bootstrap 95% CI for the Spearman rho of each
sensitivity layer vs baseline (species resampled with replacement, B=2000),
then merge the CI into robustness_summary.tsv/.json and Table S9a.
"""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')
CO = ['qin', 'loomba', 'epos']
LAYERS = [('baseline', 'perm_p'), ('restricted', 'p_restricted'),
          ('thin5kb', 'p_thin5'), ('thin1kb', 'p_thin1'), ('coverage_adj', 'p_adj')]
B = 2000
rng_global = np.random.default_rng(20261222)

summ = pd.read_csv(os.path.join(V, 'robustness_summary.tsv'), sep='\t')
sjson = json.load(open(os.path.join(V, 'robustness_summary.json')))
s1 = pd.read_csv(os.path.join(T, 'Table_S1_per_species_three_cohorts.tsv'), sep='\t',
                 dtype={'species_id': str})
S1CO = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
rho_lo = []; rho_hi = []; n_boot = []; rho_sd = []
for i, r in summ.iterrows():
    co, layer = r['cohort'], r['layer']
    if layer == 'baseline':
        rho_lo.append(1.0); rho_hi.append(1.0); n_boot.append(0); rho_sd.append(0.0)
        continue
    d = pd.read_csv(os.path.join(V, f'{co}_sens.tsv'), sep='\t', dtype={'species': str})
    pcol = dict(LAYERS)[layer]
    sub = d[['species', pcol]].dropna()
    b = s1[s1.cohort == S1CO[co]].set_index('species_id')['perm_p'].astype(float)
    sub = sub[sub['species'].isin(b.index)]
    y = sub[pcol].astype(float).values
    x = b.loc[sub['species'].values].values
    n = len(x)
    rng = np.random.default_rng(20261222 + 1000 * CO.index(co) + 10 * [l[0] for l in LAYERS].index(layer))
    bs = np.empty(B)
    for b in range(B):
        ix = rng.integers(0, n, n)
        bs[b] = spearmanr(x[ix], y[ix]).statistic
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    rho_lo.append(round(float(lo), 3)); rho_hi.append(round(float(hi), 3))
    n_boot.append(int(B)); rho_sd.append(round(float(np.nanstd(bs, ddof=1)), 3))
    print(co, layer, 'rho', round(spearmanr(x, y).statistic, 3),
          'CI', round(float(lo), 3), round(float(hi), 3))

summ['spearman_rho_ci_low'] = rho_lo
summ['spearman_rho_ci_high'] = rho_hi
summ['rho_bootstrap_n'] = n_boot
summ['rho_bootstrap_sd'] = rho_sd
summ.to_csv(os.path.join(V, 'robustness_summary.tsv'), sep='\t', index=False)
summ.to_csv(os.path.join(T, 'Table_S9a_robustness_summary.tsv'), sep='\t', index=False)

# update json rho entries with CI
for co in CO:
    sub = summ[summ.cohort == co]
    sjson['cohorts'][co]['rho_ci'] = {
        r['layer']: [r['spearman_rho_ci_low'], r['spearman_rho_ci_high']]
        for _, r in sub.iterrows()}
json.dump(sjson, open(os.path.join(V, 'robustness_summary.json'), 'w'), indent=1)
print('updated', len(summ), 'rows')
