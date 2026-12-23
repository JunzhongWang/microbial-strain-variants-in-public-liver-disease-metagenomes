#!/usr/bin/env python3
"""P1-1: verify Qin 2014 (ENA PRJEB6337 / ERP005860) deposited run metadata
against metadata/qin_samplesheet.tsv and the QINSRA claims in the manuscript."""
import json, re
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score

ena = pd.read_csv('evidence/p1_metadata/ena_read_run_ERP005860.tsv', sep='\t')
ss = pd.read_csv('metadata/qin_samplesheet.tsv', sep='\t')
cov = pd.read_csv('results/qin_v1/lmm/species_cov_qin.tsv', sep='\t')
used = set(cov['sample'].unique())

ena['code'] = ena['sample_alias'].str.split('_').str[0]
ena['prefix'] = ena['code'].str[:2]
ena['runsuf'] = ena['sample_alias'].str.extract(r'Run(\d+)')[0].astype(float)
m = ena.merge(ss[['run_id', 'sample_code', 'outcome_binary', 'subset', 'primary']],
              left_on='run_accession', right_on='run_id', how='left')
assert (m['code'] == m['sample_code']).all()
m['run_num'] = m['run_accession'].str[3:].astype(int)
y = m['outcome_binary'].astype(int)

def run_counts(df):
    vc = df.drop_duplicates('code')['code'].map(df['code'].value_counts())
    return {int(k): int(v) for k, v in df.drop_duplicates('code')['code'].map(df['code'].value_counts()).value_counts().items()}

out = {}
out['ena_runs'] = int(len(ena))
out['ena_unique_biosamples'] = int(ena['sample_accession'].nunique())
out['ena_study'] = sorted(ena['study_accession'].unique().tolist())
out['instrument_models'] = ena['instrument_model'].value_counts().to_dict()
out['prefix_counts_all_runs'] = {p: int(n) for p, n in m['prefix'].value_counts().items()}
out['prefix_x_outcome'] = pd.crosstab(m['prefix'], y).to_dict()
out['runs_per_sample_code_all'] = run_counts(m)
out['n_unique_sample_codes_all'] = int(m['code'].nunique())
g = m[m['run_accession'].isin(used)]
out['genotyped_runs'] = int(len(g))
out['genotyped_unique_codes'] = int(g['code'].nunique())
out['genotyped_primary_flag'] = g['primary'].value_counts().to_dict()
out['genotyped_runs_per_sample_code'] = run_counts(g)
out['genotyped_prefix_x_outcome'] = pd.crosstab(g['prefix'], g['outcome_binary']).to_dict()
out['genotyped_unique_outcome'] = {str(k): int(v) for k, v in g.drop_duplicates('code')['outcome_binary'].value_counts().items()}
out['subset_primary_codes'] = pd.crosstab(ss[ss['primary'] == 'yes']['sample_code'].str[:2],
                                          ss[ss['primary'] == 'yes']['subset']).to_dict()
out['alias_run_suffix_by_outcome_mean'] = m.groupby('outcome_binary')['runsuf'].mean().round(3).to_dict()
out['deposited_strategy'] = ena['library_name'].value_counts().to_dict()

# run-order structure (all deposited runs)
out['run_order_auc'] = float(roc_auc_score(y, m['run_num']))
o = m.sort_values('run_num').reset_index(drop=True)
o['block'] = (np.arange(len(o)) // 40).astype(int)
tab = pd.crosstab(o['block'], o['outcome_binary'])
chi2, pchi, dof, _ = stats.chi2_contingency(tab)
out['run_blocks'] = tab.to_dict()
out['run_block_chi2'] = float(chi2); out['run_block_chi2_p'] = float(pchi)
# primary-only run order AUC
gp = g[g['primary'] == 'yes']
out['primary_run_order_auc'] = float(roc_auc_score(gp['outcome_binary'].astype(int), gp['run_num']))

json.dump(out, open('evidence/p1_metadata/p1_1_qin_metadata_verification.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
