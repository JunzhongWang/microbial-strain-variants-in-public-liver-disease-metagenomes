import pandas as pd, numpy as np
from scipy.stats import spearmanr

h = pd.read_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/results/v3_20261223/diag/qin_split_half.tsv', sep='\t', dtype={'species': str})
piv = h.pivot_table(index=['species', 'split'], columns='half', values='T_obs').reset_index()


def stats(df):
    rs = []
    sc = []
    for s, g in df.groupby('split'):
        r = spearmanr(g['A'], g['B']).statistic
        rs.append(r)
        sc.append((np.sign(g['A']) == np.sign(g['B'])).mean())
    return np.mean(rs), np.mean(sc), len(rs)


print('all 32:', stats(piv))
print('31:', stats(piv[piv.species.astype(str) != '102478']))
