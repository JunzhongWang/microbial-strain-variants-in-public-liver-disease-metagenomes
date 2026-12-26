#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""make_revised_tables.py — corrected supplementary tables for the v4 draft.
Outputs to docs/revision_v4/tables/ (legend numbering used in the manuscript)."""
import os
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
T = f'{ROOT}/docs/submission/tables'
OUT = f'{ROOT}/docs/revision_v4/tables'
os.makedirs(OUT, exist_ok=True)

# ---- Table S2 (per-species): callability columns are Qin-only; rename and blank others
s2 = pd.read_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', dtype={'species_id': str})
for c in ['qin_callable_median_n', 'qin_callable_p25', 'qin_callable_p75']:
    s2.loc[s2.cohort != 'Qin', c] = np.nan
s2 = s2.rename(columns={'qin_callable_median_n': 'qin_callable_median_n',
                        'qin_callable_p25': 'qin_callable_p25',
                        'qin_callable_p75': 'qin_callable_p75'})
s2.to_csv(f'{OUT}/Table_S2_per_species_three_cohorts_v4.tsv', sep='\t', index=False)

# ---- Table S10 (threshold sensitivity): baseline row min_p from the canonical 203-species table
s10 = pd.read_csv(f'{T}/Table_S6_threshold_sensitivity.tsv', sep='\t')
mask = (s10.cohort == 'EPoS') & (s10.config.str.startswith('EPoS baseline'))
assert mask.sum() == 1
s10.loc[mask, 'min_p'] = 0.0008
s10.to_csv(f'{OUT}/Table_S10_threshold_sensitivity_v4.tsv', sep='\t', index=False)

# ---- Table S14 (severity): add BH q across the 31 species
s14 = pd.read_csv(f'{T}/Table_S11_severity_gradient.tsv', sep='\t', dtype={'species': str})
for pcol in ['agg_p_meld', 'agg_p_cp', 'cp_p']:
    s14[f'q_BH_{pcol[4:] if pcol.startswith("agg_") else pcol}'] = multipletests(s14[pcol], method='fdr_bh')[1].round(4)
s14.to_csv(f'{OUT}/Table_S14_severity_gradient_v4.tsv', sep='\t', index=False)

# ---- Table S15 (taxonomy): one row per species with role flags
s15 = pd.read_csv(f'{T}/Table_S12_taxonomy.tsv', sep='\t', dtype={'species': str})
cols = ['phylum', 'clade', 'order', 'family', 'genus', 'taxon']
meta = s15.drop_duplicates('species').set_index('species')
nom = set(s15.loc[s15.role == 'Qin nominal species', 'species'])
bon = set(s15.loc[s15.role == 'Qin Bonferroni/BH species', 'species'])
rows = []
for sp, g in s15.groupby('species'):
    shared = g[(g.role.astype(str).str.startswith('shared species (meta-analysis)'))]
    r = {'species': sp,
         'shared_meta_analysis': int(len(shared) > 0),
         'qin_nominal': int(sp in nom),
         'qin_bonferroni_bh': int(sp in bon)}
    if len(shared):
        r['cohorts'] = shared.cohorts.iloc[0]
        r['k'] = int(shared.k.iloc[0])
    for c in cols:
        r[c] = meta.loc[sp, c]
    rows.append(r)
s15u = pd.DataFrame(rows).sort_values(['shared_meta_analysis', 'qin_bonferroni_bh', 'qin_nominal', 'species'],
                                       ascending=[False, False, False, True])
s15u.to_csv(f'{OUT}/Table_S15_taxonomy_v4.tsv', sep='\t', index=False)

print('written:', os.listdir(OUT))
print('S2 shape', s2.shape, '| S14 shape', s14.shape, '| S15 rows', len(s15u))
print('S15 role counts: shared', int(s15u.shared_meta_analysis.sum()), 'nominal', int(s15u.qin_nominal.sum()),
      'bonf', int(s15u.qin_bonferroni_bh.sum()))
print('severity min q:', s14.filter(like='q_BH').min().to_dict())
