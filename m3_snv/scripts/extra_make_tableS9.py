#!/usr/bin/env python3
"""extra_make_tableS9.py — aggregate the three sensitivity layers across cohorts.

Reads results/v16/{qin,loomba,epos}_sens.tsv (output of sens_v16.py) and writes:
  results/v16/robustness_long.tsv        one row per species x layer
  results/v16/robustness_summary.tsv     cohort x layer summary (nominal counts, rho, max|dp|)
  results/v16/robustness_candidates.tsv  Qin candidates + shared species rows (wide)
  results/v16/robustness_summary.json
and copies into docs/submission/tables/Table_S9_*.tsv
"""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')
CO = ['qin', 'loomba', 'epos']
NL = {'qin': 31, 'loomba': 69, 'epos': 203}
CAND = ['102057', '102580', '100271', '103694', '102545', '101378', '100041', '101300']

layers = [
    ('baseline',     'perm_p',       'sites_used',  'T_obs',   'none'),
    ('restricted',   'p_restricted', None,          None,      'pair-internal sign-flip'),
    ('thin5kb',      'p_thin5',      'n_thin5',     'T_thin5', '1 site / 5 kb'),
    ('thin1kb',      'p_thin1',      'n_thin1',     'T_thin1', '1 site / 1 kb'),
    ('coverage_adj', 'p_adj',        'sites_used',  'T_adj',   'residualised on log10(mean_cov)'),
]

long_rows = []
summ = []
cand_rows = []
S1 = pd.read_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', dtype={'species_id': str})
S1CO = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
for co in CO:
    d = pd.read_csv(f'{V}/{co}_sens.tsv', sep='\t', dtype={'species': str})
    d = d[d['perm_p'].notna()].copy()
    # baseline is anchored to the published main analysis (Table S1)
    b = S1[S1.cohort == S1CO[co]].copy()
    b = b.rename(columns={'species_id': 'species', 'matched_pairs': 'pairs', 'se_delta': 'se'})
    b['perm_p'] = b['perm_p'].astype(float)
    base = b.set_index('species')['perm_p'].astype(float)
    for name, pcol, ncol, tcol, desc in layers:
        if pcol not in d.columns:
            continue
        if name == 'baseline':
            sub = b.copy()
            p = sub['perm_p'].astype(float)
        else:
            sub = d[d[pcol].notna()]
            p = sub[pcol].astype(float)
        pser = pd.Series(p.values, index=sub['species'].values)
        if name == 'baseline':
            nom = int((p < 0.05).sum())
            rho = 1.0
            maxdp = 0.0
            meddp = 0.0
            n_bon = int((p < 0.05 / NL[co]).sum())
        else:
            nom = int((p < 0.05).sum())
            common = base.index.intersection(pser.index)
            if len(common) >= 3:
                rr = spearmanr(base.loc[common], pser.loc[common])
                rho = float(rr.statistic)
            else:
                rho = np.nan
            maxdp = float((base.loc[common] - pser.loc[common]).abs().max()) if len(common) else np.nan
            meddp = float((base.loc[common] - pser.loc[common]).abs().median()) if len(common) else np.nan
            n_bon = int((p < 0.05 / NL[co]).sum())
        # nominal species retained
        if name != 'baseline':
            nom_base = set(base[base < 0.05].index)
            nom_this = set(pser[pser < 0.05].index)
            retained = len(nom_base & nom_this)
            lost = sorted(nom_base - nom_this)
            gained = sorted(nom_this - nom_base)
        else:
            retained, lost, gained = int(nom), [], []
        summ.append(dict(cohort=co, layer=name, description=desc, n_species_evaluated=len(sub),
                         n_nominal_p05=nom, n_Bonferroni=n_bon,
                         spearman_rho_vs_baseline=None if np.isnan(rho) else round(rho, 3),
                         max_abs_dp=None if np.isnan(maxdp) else round(maxdp, 4),
                         median_abs_dp=None if np.isnan(meddp) else round(meddp, 4),
                         n_baseline_nominal_retained=retained,
                         lost=','.join(map(str, lost)), gained=','.join(map(str, gained))))
        for _, r in sub.iterrows():
            long_rows.append(dict(cohort=co, species=r.species, layer=name, pairs=int(r.pairs),
                                  sites=int(r[ncol]) if ncol and pd.notna(r[ncol]) else int(r.sites_used),
                                  T=float(r[tcol]) if tcol and pd.notna(r[tcol]) else np.nan,
                                  p=float(r[pcol]), nominal=bool(float(r[pcol]) < 0.05),
                                  delta=float(r.delta) if pd.notna(r.delta) else np.nan,
                                  se=float(r.se) if pd.notna(r.se) else np.nan))
        sp = pser
        for s in CAND:
            if s in sp.index:
                row = sub.loc[sub.species == s].iloc[0]
                cand_rows.append(dict(cohort=co, species=s, layer=name,
                                      pairs=int(row['pairs']),
                                      sites=int(row[ncol]) if ncol and pd.notna(row[ncol]) else int(row['sites_used']),
                                      p=float(sp.loc[s]), nominal=bool(float(sp.loc[s]) < 0.05)))
    # keep baseline-wide candidate block (all layers) from the same cohort
long = pd.DataFrame(long_rows)
wide_cand = pd.DataFrame(cand_rows)
summ_df = pd.DataFrame(summ)

summ_df.to_csv(f'{V}/robustness_summary.tsv', sep='\t', index=False)
long.to_csv(f'{V}/robustness_long.tsv', sep='\t', index=False)
wide_cand.to_csv(f'{V}/robustness_candidates.tsv', sep='\t', index=False)

# candidate pivot: species x layer p + sites
piv = wide_cand.pivot_table(index=['cohort', 'species'], columns='layer',
                            values=['p', 'sites'], aggfunc='first')
piv.columns = [f'{a}_{b}' for a, b in piv.columns]
piv = piv.reset_index()
for c in ['p_baseline', 'p_restricted', 'p_thin5kb', 'p_thin1kb', 'p_coverage_adj']:
    if c in piv.columns:
        piv[c] = piv[c].map(lambda x: f'{x:.4g}' if pd.notna(x) else '')
for c in ['sites_baseline', 'sites_thin5kb', 'sites_thin1kb', 'sites_coverage_adj']:
    if c in piv.columns:
        piv[c] = piv[c].map(lambda x: '' if pd.isna(x) else str(int(x)))
piv.to_csv(f'{T}/Table_S9b_robustness_candidates.tsv', sep='\t', index=False)
summ_df.to_csv(f'{T}/Table_S9a_robustness_summary.tsv', sep='\t', index=False)

json.dump({
    'cohorts': {co: dict(n_nominal={r['layer']: int(r['n_nominal_p05']) for _, r in summ_df[summ_df.cohort == co].iterrows()},
                         rho={r['layer']: r['spearman_rho_vs_baseline'] for _, r in summ_df[summ_df.cohort == co].iterrows()},
                         max_dp={r['layer']: r['max_abs_dp'] for _, r in summ_df[summ_df.cohort == co].iterrows()})
               for co in CO},
    'candidates': wide_cand.to_dict(orient='records'),
}, open(f'{V}/robustness_summary.json', 'w'), indent=1, default=str)
print(summ_df.to_string(index=False))
print(piv.to_string(index=False))
