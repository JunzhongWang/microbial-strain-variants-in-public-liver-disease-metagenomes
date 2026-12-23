#!/usr/bin/env python3
"""extra_matchsensitivity_v16.py — summarize matching-scheme sensitivity.

Reads results/v16/{qin,loomba,epos}_matchsens.tsv and baseline Table S1.
Writes:
  results/v16/match_sensitivity.tsv
  results/v16/match_sensitivity.json
  docs/submission/tables/Table_S14_matching_sensitivity.tsv
"""
import os, json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')
CO = ['qin', 'loomba', 'epos']
S1C = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
NL = {'qin': 31, 'loomba': 69, 'epos': 203}
CAND = {'qin': ['102057', '102580', '100271', '103694', '102545', '101378', '100041', '101300'], 'loomba': ['101378', '103694'], 'epos': ['101378', '103694']}
CFG = [('baseline', 1, 0.25), ('ratio12', 2, 0.25), ('ratio13', 3, 0.25), ('cal10', 1, 0.10), ('cal50', 1, 0.50)]

s1 = pd.read_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', dtype={'species_id': str})
rows = []; js = {}
for co in CO:
    base = s1[s1.cohort == S1C[co]].set_index('species_id')['perm_p'].astype(float)
    ms = pd.read_csv(f'{V}/{co}_matchsens.tsv', sep='\t', dtype={'species': str})
    ms = ms[ms['config'] != 'ERR']
    note = ms[ms['config'] == 'gate']
    ms = ms[ms['perm_p'].notna() | ms['config'].isin(['ratio12', 'ratio13', 'cal10', 'cal50'])].copy()
    js[co] = {}
    for cfg, k, cal in CFG:
        if cfg == 'baseline':
            sub = pd.DataFrame({'species': base.index, 'pairs_matched': np.nan, 'matched_samples': np.nan,
                                'eligible_sites': np.nan, 'sites_used': np.nan,
                                'perm_p': base.values, 'delta': np.nan})
            rho = 1.0; nom = int((sub.perm_p < 0.05).sum()); nbon = int((sub.perm_p < 0.05 / NL[co]).sum())
            ret = nom; lost = ''; gained = ''
        else:
            allsub = ms[ms['config'] == cfg].copy()
            allsub = allsub[np.isfinite(allsub['pairs_matched'])]
            sub = allsub[allsub['perm_p'].notna()].copy()
            if len(sub) == 0:
                row = dict(cohort=co, config=cfg, controls_per_case=k, caliper_sd=cal,
                           n_species=0,
                           pairs_min=int(allsub['pairs_matched'].min()) if len(allsub) else np.nan,
                           pairs_median=float(allsub['pairs_matched'].median()) if len(allsub) else np.nan,
                           pairs_max=int(allsub['pairs_matched'].max()) if len(allsub) else np.nan,
                           n_nominal_p05=0, n_Bonferroni=0, rho_vs_baseline=None,
                           n_baseline_nominal_retained=0, lost='', gained='')
                for s in CAND[co]:
                    row[f'p_{s}'] = None
                rows.append(row)
                js[co][cfg] = {kk: (None if isinstance(vv, float) and np.isnan(vv) else vv)
                               for kk, vv in row.items() if kk not in ('cohort', 'config')}
                continue
            p = sub.set_index('species')['perm_p'].astype(float)
            common = base.index.intersection(p.index)
            rho = float(spearmanr(base.loc[common], p.loc[common]).statistic)
            nom = int((p < 0.05).sum()); nbon = int((p < 0.05 / NL[co]).sum())
            bnom = set(base[base < 0.05].index); tnom = set(p[p < 0.05].index)
            ret = len(bnom & tnom)
            lost = ','.join(sorted(bnom - tnom)); gained = ','.join(sorted(tnom - bnom))
        row = dict(cohort=co, config=cfg, controls_per_case=k, caliper_sd=cal,
                   n_species=len(sub), pairs_min=int(np.nanmin(sub['pairs_matched'])) if sub['pairs_matched'].notna().any() else np.nan,
                   pairs_median=float(np.nanmedian(sub['pairs_matched'])) if sub['pairs_matched'].notna().any() else np.nan,
                   pairs_max=int(np.nanmax(sub['pairs_matched'])) if sub['pairs_matched'].notna().any() else np.nan,
                   n_nominal_p05=nom, n_Bonferroni=nbon, rho_vs_baseline=(round(rho, 3) if rho is not None else None),
                   n_baseline_nominal_retained=ret, lost=lost, gained=gained)
        # candidate p values
        for s in CAND[co]:
            if cfg == 'baseline':
                row[f'p_{s}'] = float(base.loc[s]) if s in base.index else None
            else:
                p = sub.set_index('species')['perm_p'].astype(float)
                row[f'p_{s}'] = float(p.loc[s]) if s in p.index else None
        rows.append(row)
        js[co][cfg] = {k: (None if isinstance(v, float) and np.isnan(v) else v) for k, v in row.items() if k not in ('cohort', 'config')}

df = pd.DataFrame(rows)
df.to_csv(f'{V}/match_sensitivity.tsv', sep='\t', index=False)
json.dump(js, open(f'{V}/match_sensitivity.json', 'w'), indent=1)
# round for table
tab = df.copy()
for c in tab.columns:
    if c.startswith('p_'):
        tab[c] = tab[c].map(lambda x: f'{x:.4g}' if pd.notna(x) else '')
tab.to_csv(f'{T}/Table_S14_matching_sensitivity.tsv', sep='\t', index=False)
print(df.to_string(index=False))
