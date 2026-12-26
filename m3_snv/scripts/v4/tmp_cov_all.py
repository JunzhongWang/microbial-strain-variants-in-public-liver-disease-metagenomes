import pandas as pd, numpy as np
r = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/results/v3_20261223/'
c = pd.read_csv(r + 'inputs/qin_cov_primary.tsv', sep='\t', dtype={'species': str})
piv = c.pivot_table(index='sample', columns='species', values='mean_cov', aggfunc='mean')
piv = piv.reindex(columns=piv.columns)  # keep
med = piv.median(axis=0)
print(piv.shape, med.describe())
per = pd.read_csv(r + 'diag/site_callable_per_species_primary.tsv', sep='\t', dtype={'species': str})
per['median_cov'] = per['species'].map(med)
print(per.shape, per.median_cov.isna().sum())
print(per.median_cov.describe())
per[['species', 'n_sites', 'p25', 'median', 'p75', 'p95', 'median_cov']].to_csv(r + 'diag/site_callable_per_species_with_cov.tsv', sep='\t', index=False)
