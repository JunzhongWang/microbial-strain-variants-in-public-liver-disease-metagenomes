#!/usr/bin/env python3
"""P1-2: empirical positive control at the species-abundance level.
Same 237 unique Qin stool samples (one primary run each), same case/control labels.
Species relative abundance proxy = mean_cov / sum_s mean_cov (GT-Pro species mean coverage).
Two-sided Wilcoxon rank-sum on log10(relative abundance + 1e-6), BH-FDR across tested species
(present at >=3x in >=20% of each group).
Outputs: results/v17_primary/abundance_positive_control_qin{,_named}.tsv
"""
import re
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = 'results/v17_primary'
meta = pd.read_csv('metadata/qin_samplesheet.tsv', sep='\t')
cov = pd.read_csv(f'{ROOT}/qin_cov_primary.tsv', sep='\t', dtype={'species': str})
P = cov.pivot(index='species', columns='sample', values='mean_cov').fillna(0.0)
prim = meta[meta['primary'] == 'yes'].set_index('run_id')
cols = [c for c in P.columns if c in prim.index]
P = P[cols]
y = prim.loc[cols, 'outcome_binary'].astype(int).values
rel = P.div(P.sum(axis=0), axis=1)
prev_case = (P.values[:, y == 1] >= 3).mean(1)
prev_ctrl = (P.values[:, y == 0] >= 3).mean(1)
keep = (prev_case >= 0.2) & (prev_ctrl >= 0.2)
rows = []
for i, sp in enumerate(P.index):
    if not keep[i]:
        continue
    x = np.log10(rel.values[i] + 1e-6)
    _, p = mannwhitneyu(x[y == 1], x[y == 0], alternative='two-sided')
    rows.append((sp, p, x[y == 1].mean() - x[y == 0].mean(), prev_case[i], prev_ctrl[i]))
r = pd.DataFrame(rows, columns=['species', 'p', 'log10diff', 'prev_case', 'prev_ctrl'])
r['q'] = multipletests(r['p'], method='fdr_bh')[1]
r.to_csv(f'{ROOT}/abundance_positive_control_qin.tsv', sep='\t', index=False)

tax = pd.read_csv('results/qin_v1/lmm/species_taxonomy_ext.tsv', sep='\t', dtype=str)
tax.columns = ['gid', 'species', 'lineage']
def short(x):
    d = dict(z.split('__') for z in str(x).split(';'))
    return (d.get('g', '') + ' ' + d.get('s', '')).strip()
tax['name'] = [short(x) for x in tax['lineage']]
rn = r.merge(tax[['species', 'name', 'lineage']], on='species', how='left')
rn.to_csv(f'{ROOT}/abundance_positive_control_qin_named.tsv', sep='\t', index=False)

print(f'samples={P.shape[1]} cases={int((y==1).sum())} ctrls={int((y==0).sum())} species_matrix={P.shape[0]} tested={len(r)}')
print(f'nominal p<0.05={int((r["p"]<0.05).sum())} BH q<0.05={int((r["q"]<0.05).sum())} '
      f'case-higher={int(((r["q"]<0.05)&(r["log10diff"]>0)).sum())} ctrl-higher={int(((r["q"]<0.05)&(r["log10diff"]<0)).sum())}')
