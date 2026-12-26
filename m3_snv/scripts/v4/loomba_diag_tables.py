#!/usr/bin/env python3
"""loomba_diag_tables.py — assemble the Loomba diagnostic tables (v4 revision).

Inputs (results/v18_20261224/loomba_diag/):
  block_summary.tsv          Step 1 per-block LMM diagnostics (loomba_block_diag.py)
  block_missing_summary.tsv  Step 2 per-block call-rate / imputation / kinship diagnostics
  step3_sens_summary.tsv     Step 3 GEMMA variants (loomba_step3_sens.py)
  step3_cc_summary.tsv       Step 3 complete-case GLS Wald (loomba_step3_cc.py)
  perm_<species>.tsv         Step 3 permutation calibration (loomba_step3_perm.py)

Outputs (docs/revision_v4/tables/):
  Table_S22_loomba_block_diag_v4.tsv
  Table_S23_loomba_sensitivity_v4.tsv
  Table_S24_loomba_permutation_v4.tsv
plus results/v18_20261224/loomba_diag/loomba_diag_summary.json
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
D = os.path.join(ROOT, 'results/v18_20261224/loomba_diag')
T = os.path.join(ROOT, 'docs/revision_v4/tables')
BLOCKS = ['103681', '102506', '102321']


def main():
    b = pd.read_csv(f'{D}/block_summary.tsv', sep='\t', dtype={'species': str})
    m = pd.read_csv(f'{D}/block_missing_summary.tsv', sep='\t', dtype={'species': str})
    d = b.merge(m, on='species', how='left')
    d['e001'] = (0.001 * d['n_sites']).round(1)
    d['deficit_pct'] = (100 * (1 - d['n05'] / d['e05'])).round(1)
    cols = ['species', 'n_sites', 'n_carriers', 'median_af', 'mean_call_rate', 'median_call_rate',
            'frac_sites_call_lt060', 'median_carrier_cov', 'median_sd_dosage', 'lambda_', 'lambda_trim',
            'n05', 'e05', 'deficit_pct', 'n001', 'e001', 'min_p', 'med_p', 'frac_p1']
    d[cols].rename(columns={'lambda_': 'lambda'}).sort_values('n_sites', ascending=False).to_csv(
        f'{T}/Table_S22_loomba_block_diag_v4.tsv', sep='\t', index=False)

    # ---- Step 3 sensitivity table ----
    sens = pd.read_csv(f'{D}/step3_sens_summary.tsv', sep='\t', dtype={'species': str})
    cc = pd.read_csv(f'{D}/step3_cc_summary.tsv', sep='\t', dtype={'species': str})
    rows = []
    name_map = {'base': 'GEMMA LMM, mean-imputed (baseline)',
                'lm_imp': 'GEMMA linear model, no kinship',
                'na_kbase': 'GEMMA, NA genotypes (internal mean fill), baseline kinship',
                'na_kcc': 'GEMMA, NA genotypes, kinship from NA genotypes'}
    for _, r in sens.iterrows():
        rows.append(dict(species=r.species, analysis=name_map.get(r.variant, r.variant),
                         n_snps=int(r.n), n05=int(r.n05), e05=r.e05,
                         min_p=r.min_p, lambda_=r.lambda_, lambda_trim=r.lambda_trim, med_p=r.med_p))
    for _, r in cc.iterrows():
        nm = {'gls_imp': 'GLS Wald, mean-imputed (all samples)',
              'gls_cc': 'GLS Wald, complete case (per-SNP deletion)',
              'gls_cc_lm': 'OLS Wald, complete case, no kinship'}[r.variant]
        rows.append(dict(species=r.species, analysis=nm, n_snps=int(r.n), n05=int(r.n05),
                         e05=r.e05, min_p=r.min_p, lambda_=r.lambda_, lambda_trim=r.lambda_trim,
                         med_p=r.med_p))
    s23 = pd.DataFrame(rows)
    order = {sp: i for i, sp in enumerate(BLOCKS)}
    s23 = s23.sort_values(['species', 'analysis'], key=lambda c: c.map(order) if c.name == 'species' else c)
    s23.rename(columns={'lambda_': 'lambda'}).to_csv(f'{T}/Table_S23_loomba_sensitivity_v4.tsv', sep='\t', index=False)

    # ---- permutation summary ----
    obs = {'103681': {'n05': 629, 'min_p': 0.001970257, 'lambda': 1.336, 'lambda_trim': 1.423},
           '102506': {'n05': 1288, 'min_p': 0.002282604, 'lambda': 1.414, 'lambda_trim': 0.950},
           '102321': {'n05': 799, 'min_p': 8.14121e-05, 'lambda': 1.139, 'lambda_trim': 1.029}}
    prows = []
    for sp in BLOCKS:
        f = f'{D}/perm_{sp}.tsv'
        if not os.path.exists(f):
            print('missing', f)
            continue
        p = pd.read_csv(f, sep='\t')
        o = obs[sp]
        r = dict(species=sp, n_perm=len(p))
        for col in ['n05', 'min_p', 'lambda', 'lambda_trim']:
            v = p[col].values
            r[f'{col}_obs'] = o[col]
            r[f'{col}_null_median'] = round(float(np.median(v)), 4)
            r[f'{col}_null_q025'] = round(float(np.percentile(v, 2.5)), 4)
            r[f'{col}_null_q975'] = round(float(np.percentile(v, 97.5)), 4)
            if col == 'min_p':
                r[f'{col}_emp_p'] = round(float((v <= o[col]).mean()), 4)
            else:
                r[f'{col}_emp_p'] = round(float((v >= o[col]).mean()), 4)
        # bin fractions
        binc = [c for c in p.columns if c.startswith('bin_')]
        r['bin_frac_null_mean'] = ','.join(f'{x:.3f}' for x in p[binc].mean().values / p['n'].iloc[0])
        prows.append(r)
    s24 = pd.DataFrame(prows)
    s24.to_csv(f'{T}/Table_S24_loomba_permutation_v4.tsv', sep='\t', index=False)

    # ---- summary JSON (key correlations for text) ----
    out = {}
    out['n_blocks'] = int(len(d))
    out['lambda_range'] = [float(d.lambda_.min()), float(d.lambda_.max())]
    out['lambda_trim_range'] = [float(d.lambda_trim.min()), float(d.lambda_trim.max())]
    out['blocks_deficit'] = int((d.n05 < d.e05).sum())
    out['blocks_excess'] = d.loc[d.n05 > d.e05, ['species', 'n05', 'e05']].to_dict('records')
    out['total_n05'] = int(d.n05.sum()); out['total_e05'] = float(d.e05.sum())
    for x in ['mean_call_rate', 'median_call_rate', 'frac_sites_call_lt060', 'median_carrier_cov',
              'median_af', 'n_carriers', 'frac_sites_single_carrier']:
        out[f'spearman_{x}_lambda'] = round(float(spearmanr(d[x], d.lambda_).statistic), 3)
        out[f'spearman_{x}_deficit'] = round(float(spearmanr(d[x], d.deficit_pct).statistic), 3)
    out['max_callrate_spearman_abs'] = max(
        abs(out[f'spearman_{x}_deficit']) for x in ['mean_call_rate', 'median_call_rate', 'frac_sites_call_lt060'])
    json.dump(out, open(f'{D}/loomba_diag_summary.json', 'w'), indent=1, default=str)
    print(json.dumps(out, indent=1, default=str)[:1500])
    print(s23.to_string(index=False))
    if len(s24):
        print(s24.to_string(index=False))


if __name__ == '__main__':
    main()
