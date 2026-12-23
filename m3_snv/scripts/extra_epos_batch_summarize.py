#!/usr/bin/env python3
# extra_epos_batch_summarize.py — 汇总 EPoS 批次检验结果并与 canonical（epos20k）对比
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, binomtest
from extra_common import BASE, EXTRA, log

EP20 = os.path.join(BASE, 'results/qin_v1/lmm/fst_probe/epos20k_summary.tsv')
BATCH = os.path.join(EXTRA, 'epos_batch_summary.tsv')
OUT = os.path.join(EXTRA, 'epos_batch_summary_analysis.json')


def main():
    b = pd.read_csv(BATCH, sep='\t', dtype={'species': str})
    e = pd.read_csv(EP20, sep='\t', dtype={'species': str})
    m = e.merge(b, on='species', how='left')
    res = {}
    res['n_canonical'] = int(len(m))
    res['canon_nominal'] = int((m.perm_p < 0.05).sum())
    # HiSeq-only subset
    h = m[m.p_hiseq.notna()].copy()
    res['hiseq'] = dict(n_tested=int(len(h)), nominal=int((h.p_hiseq < 0.05).sum()),
                        min_p=float(h.p_hiseq.min()) if len(h) else None,
                        binom_p=float(binomtest(int((h.p_hiseq < 0.05).sum()), len(h), 0.05).pvalue) if len(h) else None,
                        median_pairs=float(h.pairs_hiseq.median()) if len(h) else None)
    # same-block pairs subset
    s = m[m.p_sameblock.notna()].copy()
    res['sameblock'] = dict(n_tested=int(len(s)), nominal=int((s.p_sameblock < 0.05).sum()),
                            min_p=float(s.p_sameblock.min()) if len(s) else None,
                            binom_p=float(binomtest(int((s.p_sameblock < 0.05).sum()), len(s), 0.05).pvalue) if len(s) else None,
                            median_pairs=float(s.pairs_sameblock.median()) if len(s) else None)
    # correlations
    if len(h) > 3:
        res['rho_T_canon_vs_hiseq'] = round(float(spearmanr(h.T_obs, h.T_hiseq).correlation), 3)
        res['n_both_nominal_canon_hiseq'] = int(((h.perm_p < 0.05) & (h.p_hiseq < 0.05)).sum())
    if len(s) > 3:
        res['rho_T_canon_vs_sameblock'] = round(float(spearmanr(s.T_obs, s.T_sameblock).correlation), 3)
        res['n_both_nominal_canon_sameblock'] = int(((s.perm_p < 0.05) & (s.p_sameblock < 0.05)).sum())
    x = m.dropna(subset=['disc_block_frac', 'T_obs'])
    res['rho_T_vs_disc_block_frac'] = round(float(spearmanr(x.T_obs, x.disc_block_frac).correlation), 3)
    res['rho_p_vs_disc_block_frac'] = round(float(spearmanr(x.perm_p, x.disc_block_frac).correlation), 3)
    xd = m.dropna(subset=['disc_platform_frac', 'T_obs'])
    res['n_pairs_platform_discordant_species'] = int((xd.disc_platform_frac > 0).sum())
    res['rho_T_vs_disc_platform_frac'] = round(float(spearmanr(xd.T_obs, xd.disc_platform_frac).correlation), 3)
    # nominal enrichment across all subsets: expected
    for tag, col in [('canonical', 'perm_p'), ('hiseq', 'p_hiseq'), ('sameblock', 'p_sameblock')]:
        v = m[col].dropna()
        res[f'{tag}_exp05'] = round(0.05 * len(v), 1)
        res[f'{tag}_ratio'] = round(float((v < 0.05).sum() / max(0.05 * len(v), 1e-9)), 2)
    json.dump(res, open(OUT, 'w'), indent=1)
    m.to_csv(os.path.join(EXTRA, 'epos_batch_merged.tsv'), sep='\t', index=False)
    log(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
