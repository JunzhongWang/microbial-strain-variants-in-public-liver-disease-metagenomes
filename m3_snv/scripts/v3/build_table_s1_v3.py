#!/usr/bin/env python3
"""build_table_s1_v3.py — v3.0 rebase: build Table S1 from canonical species tables
(Qin replaced by 237-unique-subject results) + Qin primary callability."""
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
T = f'{ROOT}/docs/submission/tables'

tx = pd.read_csv(f'{ROOT}/results/qin_v1/lmm/species_taxonomy_ext.tsv', sep='\t',
                 header=None, names=['genome', 'species', 'tax'], dtype=str)
tx['short'] = tx['tax'].str.split(';').str[-1].str.replace('s__', '', regex=False)
name_map = (tx[tx['species'].notna()].drop_duplicates('species')
            .set_index('species')['short'].to_dict())


def short(sid):
    n = name_map.get(str(sid), '')
    return n if n else 'unclassified (no GTDB species name)'


canon = {
    'Qin': pd.read_csv(f'{ROOT}/results/v15_20261222/canon/qin_species.tsv', sep='\t', dtype={'species': str}),
    'Loomba': pd.read_csv(f'{ROOT}/results/v15_20261222/canon/loomba_species.tsv', sep='\t', dtype={'species': str}),
    'EPoS': pd.read_csv(f'{ROOT}/results/v15_20261222/canon/epos_species.tsv', sep='\t', dtype={'species': str}),
}
call = pd.read_csv(f'{ROOT}/results/v3_20261223/diag/site_callable_per_species_primary.tsv', sep='\t',
                   dtype={'species': str})

rows = []
for cohort, d in canon.items():
    d = d.copy()
    d['q_BH'] = multipletests(d['perm_p'], method='fdr_bh')[1]
    dd = d.merge(call[['species', 'median', 'p25', 'p75']], on='species', how='left')
    for _, r in dd.sort_values('perm_p').iterrows():
        rows.append({
            'cohort': cohort,
            'species_id': r['species'],
            'species_name': short(r['species']),
            'sites_used': int(r['sites_used']),
            'matched_pairs': int(r['pairs']),
            'T_obs': round(float(r['T_obs']), 6),
            'perm_p': round(float(r['perm_p']), 5),
            'q_BH': round(float(r['q_BH']), 4),
            'qin_callable_median_n': r['median'] if pd.notna(r.get('median', np.nan)) else '',
            'qin_callable_p25': r['p25'] if pd.notna(r.get('p25', np.nan)) else '',
            'qin_callable_p75': r['p75'] if pd.notna(r.get('p75', np.nan)) else '',
            'delta': round(float(r['delta']), 5),
            'se_delta': round(float(r['se']), 5),
            'delta80': round(float(r['d80']), 4),
        })
s1 = pd.DataFrame(rows)
s1.to_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', index=False)
print('S1', s1.shape)
print(s1.groupby('cohort').agg(n=('perm_p', 'size'), nom=('perm_p', lambda x: (x < 0.05).sum()),
                               bonf=('perm_p', lambda x: (x < 0.05 / len(x)).sum()),
                               minp=('perm_p', 'min'), minq=('q_BH', 'min')).to_string())
