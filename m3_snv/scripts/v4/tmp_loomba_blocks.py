import pandas as pd, numpy as np
from scipy.stats import chi2

d = pd.read_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/results/loomba_v1/lmm/lmm_results.tsv', sep='\t', dtype={'species': str})
d = d.dropna(subset=['p_wald'])
rows = []
for s, g in d.groupby('species'):
    p = np.clip(g.p_wald.values, 1e-300, 1)
    lam = np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1)
    rows.append((s, len(g), round(lam, 2), int((p < 0.05).sum()), round(0.05 * len(g), 1), int((p < 0.001).sum()), round(0.001 * len(g), 1)))
b = pd.DataFrame(rows, columns=['species', 'n', 'lambda', 'n05', 'e05', 'n001', 'e001']).sort_values('lambda', ascending=False)
print(b.to_string(index=False))
print('lambda range', b.lambda_.min() if False else b['lambda'].min(), b['lambda'].max(), 'blocks lam>1.2:', int((b['lambda'] > 1.2).sum()))
print('blocks with n05<e05:', int((b.n05 < b.e05).sum()), 'of', len(b))
