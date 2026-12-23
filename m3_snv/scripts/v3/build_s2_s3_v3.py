#!/usr/bin/env python3
"""build_s2_s3_v3.py — v3.0 Table S2 (site-level summary) and Table S3 (cross-cohort
replication) from the 237-subject Qin canonical results."""
import json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = f'{ROOT}/results'
T = f'{ROOT}/docs/submission/tables'

# ---------------- Table S2 ----------------
s2 = pd.read_csv(f'{T}/Table_S2_site_level_summary.tsv', sep='\t', dtype=object)
lmm = pd.read_csv(f'{R}/v3_20261223/ec2/qin_lmm_v3_results.tsv', sep='\t')
pv = lmm.p_wald.values
alpha = 0.05 / len(pv)
lam = np.median(stats.chi2.isf(pv, 1)) / 0.45493642311957283
row = s2.index[(s2.cohort == 'Qin') & (s2.design.str.contains('final'))][0]
s2.loc[row, 'blocks'] = lmm.species.nunique()
s2.loc[row, 'sites_tested'] = len(pv)
s2.loc[row, 'bonferroni_threshold'] = f'{alpha:.3e}'
s2.loc[row, 'min_p'] = f'{pv.min():.3e}'
s2.loc[row, 'n_bonferroni_hits'] = int((pv < alpha).sum())
s2.loc[row, 'n_p_lt_1e-3'] = int((pv < 1e-3).sum())
s2.loc[row, 'expected_p_lt_1e-3'] = round(1e-3 * len(pv), 1)
s2.loc[row, 'n_p_lt_0.05'] = int((pv < 0.05).sum())
s2.loc[row, 'expected_p_lt_0.05'] = round(0.05 * len(pv), 1)
s2.loc[row, 'lambda_median_chi2'] = round(lam, 2)
s2.loc[row, 'design'] = 'breadth-stratified LMM (237 unique subjects, v3.0)'
s2.loc[row, 'note'] = 'GEMMA 0.98.5; kinship per block; covariate mean_cov + age + sex + BMI; 32 blocks.'
s2.to_csv(f'{T}/Table_S2_site_level_summary.tsv', sep='\t', index=False)
print(s2.to_string(index=False))

# ---------------- Table S3 ----------------
s1 = pd.read_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', dtype={'species_id': str})
q = s1[s1.cohort == 'Qin'].copy()
q['q_BH'] = multipletests(q.perm_p, method='fdr_bh')[1]
e = s1[s1.cohort == 'EPoS'].set_index('species_id')
l = s1[s1.cohort == 'Loomba'].set_index('species_id')

def other(pid, tab, col='perm_p'):
    return f'{tab.loc[pid, col]:.4g}' if pid in tab.index else 'not testable'

A = []
for _, r in q.nsmallest(8, 'perm_p').iterrows():
    pid = r.species_id
    A.append(dict(species_id=pid, species_name=r.species_name, qin_p=f'{r.perm_p:.4g}',
                  qin_q_BH=f'{r.q_BH:.3g}', epos_p=other(pid, e), loomba_p=other(pid, l)))
A = pd.DataFrame(A)

B = []
sets = {'Qin': q.set_index('species_id')['perm_p'], 'EPoS': e['perm_p'], 'Loomba': l['perm_p']}
for a, b in [('Qin', 'EPoS'), ('Qin', 'Loomba'), ('Loomba', 'EPoS')]:
    pa, pb = sets[a], sets[b]
    common = pa.index.intersection(pb.index)
    rho, pv2 = stats.spearmanr(pa.loc[common], pb.loc[common])
    ta = set(pa.nsmallest(10).index); tb = set(pb.nsmallest(10).index)
    both05 = int(((pa.loc[common] < 0.05) & (pb.loc[common] < 0.05)).sum())
    B.append({'pair': f'{a}-{b}', 'n_shared_species': len(common), 'spearman_rho': round(rho, 3),
              'spearman_p': round(pv2, 3), 'top10_overlap': len(ta & tb), 'n_both_p_lt_0.05': both05})
B = pd.DataFrame(B)

C = []
for co, tab in [('Qin', q), ('EPoS', s1[s1.cohort == 'EPoS']), ('Loomba', s1[s1.cohort == 'Loomba'])]:
    p = tab.perm_p.values
    n = len(p)
    nom = int((p < 0.05).sum())
    qq = multipletests(p, method='fdr_bh')[1]
    C.append({'cohort': co, 'species_tested': n, 'n_p_lt_0.05': nom, 'expected_p_lt_0.05': round(0.05 * n, 2),
              'fold_nominal_excess': round(nom / (0.05 * n), 1),
              'binomial_p_gt_expected': float(stats.binom.sf(nom - 1, n, 0.05)) if nom else 1.0,
              'bonferroni_threshold': round(0.05 / n, 6),
              'n_bonferroni_hits': int((p < 0.05 / n).sum()),
              'min_p': float(p.min()), 'min_q_BH': round(float(qq.min()), 3),
              'n_fdr_le_0.05': int((qq <= 0.05).sum())})
C = pd.DataFrame(C)

with pd.ExcelWriter(f'{T}/Table_S3_cross_cohort_replication.xlsx') as xw:
    A.to_excel(xw, sheet_name='A_Qin_top8_vs_replication', index=False)
    B.to_excel(xw, sheet_name='B_pairwise_concordance', index=False)
    C.to_excel(xw, sheet_name='C_cohort_summary', index=False)
print(A.to_string(index=False)); print(B.to_string(index=False)); print(C.to_string(index=False))
