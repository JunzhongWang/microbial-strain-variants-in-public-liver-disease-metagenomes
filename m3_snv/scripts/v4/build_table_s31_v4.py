#!/usr/bin/env python3
"""Build Table S31 (EPoS case-callability) with all-sample and HiSeq-2500
columns, OR per tenfold read share, and a formal dispersion / sensitivity
summary (R3-M3, R3-M4; 2026-12-24).

Inputs (source per-species GLM outputs):
  results/v18_20261224/epos_case/epos_case_species_epos.tsv
  results/v18_20261224/epos_case/epos_case_species_hiseq.tsv
Outputs:
  docs/revision_v4/tables/Table_S31_epos_case_callability_v4.tsv
  results/v18_20261224/epos_case/epos_case_s31_summary_v4.json
"""
import json
import math
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
SRC = f'{ROOT}/results/v18_20261224/epos_case'
TAB = f'{ROOT}/docs/revision_v4/tables'
OUT_TSV = f'{TAB}/Table_S31_epos_case_callability_v4.tsv'
OUT_JSON = f'{SRC}/epos_case_s31_summary_v4.json'


def fmt_p(x):
    if x == 0:
        return '0'
    return f'{x:.3g}'


def fmt_g(x):
    return f'{x:.4g}'


def fmt_phi(x):
    return f'{x:.4g}'


def dl_meta(beta, se):
    """DerSimonian-Laird random-effects meta-analysis on the log odds scale."""
    beta = np.asarray(beta, dtype=float)
    se = np.asarray(se, dtype=float)
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    beta, se = beta[ok], se[ok]
    w = 1.0 / se ** 2
    fe = np.sum(w * beta) / np.sum(w)
    q = np.sum(w * (beta - fe) ** 2)
    df = len(beta) - 1
    c = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (q - df) / c) if c > 0 else 0.0
    ws = 1.0 / (se ** 2 + tau2)
    b = np.sum(ws * beta) / np.sum(ws)
    s = math.sqrt(1.0 / np.sum(ws))
    i2 = max(0.0, (q - df) / q) * 100.0 if q > 0 else 0.0
    return {
        'k': int(len(beta)),
        'or': float(np.exp(b)),
        'ci_low': float(np.exp(b - 1.96 * s)),
        'ci_high': float(np.exp(b + 1.96 * s)),
        'p': float(2 * stats.norm.sf(abs(b / s))),
        'tau2': float(tau2),
        'I2_pct': float(i2),
    }


def iqr(x):
    return [float(np.quantile(x, 0.25)), float(np.quantile(x, 0.75))]


def main():
    full = pd.read_csv(f'{SRC}/epos_case_species_epos.tsv', sep='\t', dtype={'species': str})
    hi = pd.read_csv(f'{SRC}/epos_case_species_hiseq.tsv', sep='\t', dtype={'species': str})
    assert len(full) == len(hi) == 683
    m = full.merge(hi, on='species', suffixes=('_all', '_hi'), validate='one_to_one')
    assert len(m) == 683
    assert (m['n_sites_all'] == m['n_sites_hi']).all()

    # --- degenerate HiSeq fit: numerically non-estimable OR per 10x / astronomic beta
    with np.errstate(over='ignore'):
        m['or10_all'] = np.exp(m['m2_beta_lg_all'])
        m['or10_hi'] = np.exp(m['m2_beta_lg_hi'])
    m['degenerate_hi'] = (~np.isfinite(m['or10_hi'])) | (m['m2_beta_hi'].abs() > 1e6)
    deg_ids = m.loc[m['degenerate_hi'], 'species'].tolist()

    # --- Table S31 rows, sorted by all-sample p (as in the previous table)
    ms = m.sort_values('m2_p_all').reset_index(drop=True)
    cols = [
        'species', 'n_sites_all', 'n_samples_all', 'n_case_all', 'n_ctrl_all',
        'or_case_all', 'p_case_all', 'q_BH_all', 'phi_all', 'or10_all',
        'spline_or_all', 'spline_p_all', 'spline_q_all',
        'n_samples_hi', 'n_case_hi', 'n_ctrl_hi',
        'or_case_hi', 'p_case_hi', 'q_BH_hi', 'phi_hi', 'or10_hi',
    ]
    rows = []
    for _, r in ms.iterrows():
        rows.append({
            'species': r['species'],
            'n_sites_all': str(int(r['n_sites_all'])),
            'n_samples_all': str(int(r['n_samples_all'])),
            'n_case_all': str(int(r['n_case_all'])),
            'n_ctrl_all': str(int(r['n_ctrl_all'])),
            'or_case_all': fmt_g(r['m2_or_all']),
            'p_case_all': fmt_p(r['m2_p_all']),
            'q_BH_all': fmt_p(r['m2_q_all']),
            'phi_all': fmt_phi(r['m2_phi_all']),
            'or10_all': fmt_g(r['or10_all']),
            'spline_or_all': fmt_g(r['m3_or_all']),
            'spline_p_all': fmt_p(r['m3_p_all']),
            'spline_q_all': fmt_p(r['m3_q_all']),
            'n_samples_hi': str(int(r['n_samples_hi'])),
            'n_case_hi': str(int(r['n_case_hi'])),
            'n_ctrl_hi': str(int(r['n_ctrl_hi'])),
            'or_case_hi': fmt_g(r['m2_or_hi']),
            'p_case_hi': fmt_p(r['m2_p_hi']),
            'q_BH_hi': fmt_p(r['m2_q_hi']),
            'phi_hi': fmt_phi(r['m2_phi_hi']),
            'or10_hi': 'NA' if not np.isfinite(r['or10_hi']) else fmt_g(r['or10_hi']),
        })
    out = pd.DataFrame(rows, columns=cols)
    out.to_csv(OUT_TSV, sep='\t', index=False)
    print('wrote', OUT_TSV, out.shape)

    # --- summaries for the text and Table S31 note
    f = m
    h = m
    hnd = m.loc[~m['degenerate_hi']]
    all_phi = f['m2_phi_all']
    hi_phi = h['m2_phi_hi']
    summary = {
        'generated_by': 'scripts/v4/build_table_s31_v4.py',
        'inputs': ['results/v18_20261224/epos_case/epos_case_species_epos.tsv',
                   'results/v18_20261224/epos_case/epos_case_species_hiseq.tsv'],
        'all_samples': {
            'n_species': int(len(f)),
            'median_or': float(f['m2_or_all'].median()),
            'iqr_or': iqr(f['m2_or_all']),
            'median_or_per_10x': float(np.median(f['or10_all'])),
            'n_p_lt_0.05': int((f['m2_p_all'] < 0.05).sum()),
            'n_q_lt_0.05': int((f['m2_q_all'] < 0.05).sum()),
            'phi_median': float(all_phi.median()),
            'phi_iqr': iqr(all_phi),
            'n_phi_gt_1e4': int((all_phi > 1e4).sum()),
            'meta_all': dl_meta(f['m2_beta_all'], f['m2_se_all']),
            'meta_excl_phi_gt_1e4': dl_meta(
                f.loc[all_phi <= 1e4, 'm2_beta_all'], f.loc[all_phi <= 1e4, 'm2_se_all']),
        },
        'hiseq2500': {
            'n_species': int(len(h)),
            'median_or': float(h['m2_or_hi'].median()),
            'iqr_or': iqr(h['m2_or_hi']),
            'median_or_excl_degenerate': float(hnd['m2_or_hi'].median()),
            'iqr_or_excl_degenerate': iqr(hnd['m2_or_hi']),
            'n_p_lt_0.05': int((h['m2_p_hi'] < 0.05).sum()),
            'n_q_lt_0.05': int((h['m2_q_hi'] < 0.05).sum()),
            'n_p_lt_0.05_excl_degenerate': int((hnd['m2_p_hi'] < 0.05).sum()),
            'n_q_lt_0.05_excl_degenerate': int((hnd['m2_q_hi'] < 0.05).sum()),
            'phi_median': float(hi_phi.median()),
            'phi_iqr': iqr(hi_phi),
            'n_phi_gt_1e4': int((hi_phi > 1e4).sum()),
            'degenerate_species': deg_ids,
            'degenerate_detail': {
                sid: {
                    'or_case': float(h.loc[h['species'] == sid, 'm2_or_hi'].iloc[0]),
                    'p_case': float(h.loc[h['species'] == sid, 'm2_p_hi'].iloc[0]),
                    'q_BH': float(h.loc[h['species'] == sid, 'm2_q_hi'].iloc[0]),
                    'phi': float(h.loc[h['species'] == sid, 'm2_phi_hi'].iloc[0]),
                } for sid in deg_ids
            },
            'bh_gained_vs_all': int(((h['m2_q_hi'] < 0.05) & (f['m2_q_all'] >= 0.05)).sum()),
            'bh_lost_vs_all': int(((h['m2_q_hi'] >= 0.05) & (f['m2_q_all'] < 0.05)).sum()),
            'bh_gained_vs_all_excl_degenerate': int(
                ((hnd['m2_q_hi'] < 0.05) & (f.loc[~f['degenerate_hi'], 'm2_q_all'] >= 0.05)).sum()),
            'bh_lost_vs_all_excl_degenerate': int(
                ((hnd['m2_q_hi'] >= 0.05) & (f.loc[~f['degenerate_hi'], 'm2_q_all'] < 0.05)).sum()),
            'meta_excl_degenerate': dl_meta(hnd['m2_beta_hi'], hnd['m2_se_hi']),
            'meta_excl_phi_gt_1e4_and_degenerate': dl_meta(
                hnd.loc[hnd['m2_phi_hi'] <= 1e4, 'm2_beta_hi'],
                hnd.loc[hnd['m2_phi_hi'] <= 1e4, 'm2_se_hi']),
        },
    }
    with open(OUT_JSON, 'w', encoding='utf-8') as fh:
        json.dump(summary, fh, indent=2)
    print('wrote', OUT_JSON)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ('degenerate_detail',)}
                      for k, v in summary.items() if isinstance(v, dict)}, indent=1, default=str))


if __name__ == '__main__':
    main()
