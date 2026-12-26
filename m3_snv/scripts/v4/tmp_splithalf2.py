import pandas as pd, numpy as np
h = pd.read_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/results/v3_20261223/diag/qin_split_half.tsv', sep='\t', dtype={'species': str})
for val in ['T_obs', 'd_signed']:
    piv = h.pivot_table(index=['species', 'split'], columns='half', values=val).reset_index()
    for label, df in [('32', piv), ('31', piv[piv.species != '102478'])]:
        sc = np.mean([(np.sign(g['A']) == np.sign(g['B'])).mean() for _, g in df.groupby('split')])
        print(val, label, round(sc, 4))
