import pandas as pd, numpy as np
from scipy.stats import spearmanr

q = pd.read_csv('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/results/v15_20261222/canon/qin_species.tsv', sep='\t', dtype={'species': str})
print(q.columns.tolist())
print('rho T vs cov', spearmanr(q.median_cov, q.T_obs).statistic, spearmanr(q.median_cov, q.T_obs).pvalue)
print('rho -log10p vs cov', spearmanr(q.median_cov, -np.log10(q.perm_p)).statistic, spearmanr(q.median_cov, -np.log10(q.perm_p)).pvalue)
print('rho T/qbon vs cov', spearmanr(q.median_cov, q.T_obs / q.qbon).statistic, spearmanr(q.median_cov, q.T_obs / q.qbon).pvalue)
print('rho sqrtT vs cov', spearmanr(q.median_cov, np.sqrt(q.T_obs)).statistic)
