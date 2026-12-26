#!/usr/bin/env python3
"""build_tables_s29_s30.py — new supplementary tables for the post-review audit fixes:
  Table S29: positive-control titration detection counts at p<0.05/0.01/0.001 (three cohorts)
  Table S30: per-species case-callability test (abundance-adjusted quasi-binomial GLM, Qin 237)
"""
import pandas as pd
import numpy as np

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
T = f'{ROOT}/docs/revision_v4/tables'

tit = {
    'Qin': f'{ROOT}/results/v3_20261223/species/qin_canon_102438_titration.tsv',
    'Loomba': f'{ROOT}/results/v15_20261222/canon/loomba_102438_titration.tsv',
    'EPoS': f'{ROOT}/results/v15_20261222/canon/epos_102438_titration.tsv',
}
rows = []
for coh, f in tit.items():
    d = pd.read_csv(f, sep='\t')
    for _, r in d.iterrows():
        dr = int(r['draws'])
        rows.append(dict(cohort=coh, injected_sites=int(r['n_sites_injected']), draws=dr,
                         n_p05=int(round(r['detection_frac_p05'] * dr)),
                         n_p01=int(round(r['detection_frac_p01'] * dr)),
                         n_p001=int(round(r['detection_frac_p001'] * dr))))
t29 = pd.DataFrame(rows)
t29.to_csv(f'{T}/Table_S29_titration_counts_v4.tsv', sep='\t', index=False)
print(t29.groupby('cohort').head(3).to_string())
# key claims: 4/8/40 for p<0.05, 20/20/80 for p<0.01, 40/40/200 for p<0.001 at 20/20
for thr in ['n_p05', 'n_p01', 'n_p001']:
    print(thr)
    for coh in ['Qin', 'EPoS', 'Loomba']:
        s = t29[t29.cohort == coh]
        full = s[s[thr] == 20].injected_sites.min()
        print(' ', coh, 'first 20/20 at sites =', full)

d = pd.read_csv(f'{ROOT}/results/v18_20261224/case_test/case_test_species.tsv', sep='\t', dtype={'species': str})
cols = ['species', 'n_sites', 'n_samples', 'm2_or', 'm2_p', 'm2_q', 'm2_phi', 'm2_beta_lg', 'm3_or', 'm3_p']
o = d[cols].copy()
o['or_per_10x'] = np.exp(o.pop('m2_beta_lg'))
o = o.rename(columns={'m2_or': 'or_case', 'm2_p': 'p_case', 'm2_q': 'q_case',
                      'm3_or': 'or_case_spline', 'm3_p': 'p_case_spline'})
o['phi'] = o.pop('m2_phi')
o = o[['species', 'n_sites', 'n_samples', 'or_case', 'p_case', 'q_case', 'phi', 'or_per_10x',
       'or_case_spline', 'p_case_spline']]
o = o.sort_values('p_case')
for c in ['or_case', 'or_case_spline', 'or_per_10x']:
    o[c] = o[c].round(3).astype(str)
o['phi'] = o['phi'].map(lambda x: f'{x:.3g}')
for c in ['p_case', 'q_case', 'p_case_spline']:
    o[c] = o[c].map(lambda x: ('%.2e' % x) if x < 0.001 else ('%.3f' % x))
o.to_csv(f'{T}/Table_S30_case_callability_v4.tsv', sep='\t', index=False)
print('S30 rows', len(o), 'cols', o.columns.tolist())
print(o.head(5).to_string())
