import pandas as pd, numpy as np
from statsmodels.stats.multitest import multipletests

t = pd.read_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/submission/tables/Table_S11_severity_gradient.tsv', sep='\t', dtype={'species': str})
print(t.shape)
for col in ['agg_p_meld', 'agg_p_cp', 'cp_p', 'min_site_p']:
    p = t[col].astype(float).values
    q = multipletests(p, method='fdr_bh')[1]
    print(col, 'n p<0.05:', int((p < 0.05).sum()), 'min p:', p.min(), 'min q:', round(q.min(), 3))
    for i in np.argsort(p)[:5]:
        print('   ', t.species[i], round(p[i], 4), round(q[i], 3))
    t['q_' + col] = q
t.to_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/scripts/v4/tmp_severity_q.tsv', sep='\t', index=False)
