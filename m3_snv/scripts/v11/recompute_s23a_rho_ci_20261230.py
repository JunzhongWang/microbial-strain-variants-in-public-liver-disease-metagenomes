#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Recompute the species-bootstrap 95% CI of the Spearman rho reported in
Table S23A (sensitivity layers vs baseline), using the v11 canonical baseline
per-species P values and the v16 per-layer P values.

Sources (locked 2026-12-30):
  baseline P : docs/revision_v11/tables/Table_S2_per_species_three_cohorts_v4.tsv
               (byte-identical to tables_canonical/Table_S10_per_species_callability.tsv in perm_p)
  layer P    : results/v16/{qin,loomba,epos}_sens.tsv columns
               p_restricted, p_thin5, p_thin1, p_adj
Procedure (mirrors scripts/extra_bootstrap_rho_v16.py):
  species resampled with replacement (B = 2000), seed 20261222 + 1000*cohort_idx
  + 10*layer_idx, percentile 2.5/97.5.  Baseline CI is (1.0, 1.0).
Writes spearman_rho_ci_low / spearman_rho_ci_high into
  docs/revision_v11/tables/Table_S9a_robustness_summary.tsv
  docs/revision_v11/tables_canonical/Table_S23A_sensitivity_layers_summary.tsv
and updates the md5 column for S23A in
  docs/revision_v11/tables_canonical/Table_number_map.tsv
"""
import csv
import hashlib
import os

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V11 = os.path.join(ROOT, 'docs/revision_v11')
SUM = os.path.join(V11, 'tables/Table_S9a_robustness_summary.tsv')
CAN = os.path.join(V11, 'tables_canonical/Table_S23A_sensitivity_layers_summary.tsv')
MAP = os.path.join(V11, 'tables_canonical/Table_number_map.tsv')
BASE = os.path.join(V11, 'tables/Table_S2_per_species_three_cohorts_v4.tsv')
B = 2000
CO = ['qin', 'loomba', 'epos']
CMAP = {'qin': 'Qin', 'loomba': 'Loomba', 'epos': 'EPoS'}
LAYERS = [('baseline', 'perm_p'), ('restricted', 'p_restricted'),
          ('thin5kb', 'p_thin5'), ('thin1kb', 'p_thin1'),
          ('coverage_adj', 'p_adj')]


def md5(path):
    return hashlib.md5(open(path, 'rb').read()).hexdigest()


def main():
    base = pd.read_csv(BASE, sep='\t', dtype={'species_id': str})
    summ = pd.read_csv(SUM, sep='\t', dtype={'layer': str})
    base_p = {co: base[base.cohort == CMAP[co]].set_index('species_id')['perm_p'].astype(float)
              for co in CO}
    lo, hi = [], []
    for _, r in summ.iterrows():
        co, layer = r['cohort'], r['layer']
        if layer == 'baseline':
            lo.append(1.0); hi.append(1.0)
            continue
        pcol = dict(LAYERS)[layer]
        d = pd.read_csv(os.path.join(ROOT, 'results/v16', f'{co}_sens.tsv'), sep='\t',
                        dtype={'species': str}).set_index('species')
        sub = d[[pcol]].dropna()
        b = base_p[co]
        assert set(sub.index) <= set(b.index), co
        x = b.loc[sub.index].values.astype(float)
        y = sub[pcol].astype(float).values
        n = len(x)
        assert n == int(r['n_species_evaluated']), (co, layer, n)
        rho = spearmanr(x, y).statistic
        assert abs(rho - float(r['spearman_rho_vs_baseline'])) < 5e-4, (co, layer, rho)
        rng = np.random.default_rng(20261222 + 1000 * CO.index(co)
                                    + 10 * [l[0] for l in LAYERS].index(layer))
        bs = np.empty(B)
        for i in range(B):
            ix = rng.integers(0, n, n)
            bs[i] = spearmanr(x[ix], y[ix]).statistic
        l, h = np.nanpercentile(bs, [2.5, 97.5])
        lo.append(round(float(l), 3)); hi.append(round(float(h), 3))
        print(f'{co:7s} {layer:13s} n={n:3d} rho={rho:.4f} CI=({l:.3f}, {h:.3f})')
    summ['spearman_rho_ci_low'] = lo
    summ['spearman_rho_ci_high'] = hi
    # put CI columns right after rho
    cols = list(summ.columns)
    cols.remove('spearman_rho_ci_low'); cols.remove('spearman_rho_ci_high')
    i = cols.index('spearman_rho_vs_baseline') + 1
    cols[i:i] = ['spearman_rho_ci_low', 'spearman_rho_ci_high']
    summ = summ[cols]
    tmp = SUM + '.tmp'
    summ.to_csv(tmp, sep='\t', index=False, lineterminator='\n')
    os.replace(tmp, SUM)
    import shutil
    shutil.copyfile(SUM, CAN)
    new_md5 = md5(CAN)
    rows = list(csv.DictReader(open(MAP, encoding='utf-8'), delimiter='\t'))
    fields = list(rows[0].keys())
    hit = 0
    for r in rows:
        if r['supplement_table'] == 'S23A':
            r['md5'] = new_md5; hit += 1
    assert hit == 1
    with open(MAP, 'w', encoding='utf-8', newline='') as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter='\t', lineterminator='\n')
        w.writeheader(); w.writerows(rows)
    print('new S23A md5', new_md5)
    print('new map md5 ', md5(MAP))
    print('source md5  ', md5(SUM))


if __name__ == '__main__':
    main()
