#!/usr/bin/env python3
"""ds_cross_cohort.py — site-level signed allele-frequency difference
(Delta_s = p_case - p_ctrl, matched-pair analysis set per species) across
cohorts.

For every cohort pair and every species with >=30 shared sites (sites passing
the >=5 genotyped per group gate in both cohorts), Pearson and Spearman
correlations of Delta_s are computed.  A second, stricter panel restricts to
species present in all three cohorts and to sites eligible in all three.

Inputs : results/v18_20261224/ds/{qin,loomba,epos}_site_ds.tsv.gz
Outputs: results/v18_20261224/ds/ds_cross_cohort.tsv
         results/v18_20261224/ds/ds_cross_cohort_summary.json
         docs/revision_v4/tables/Table_S18_shared_site_ds.tsv
"""
import json
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
DS = f'{ROOT}/results/v18_20261224/ds'
OUT = f'{ROOT}/docs/revision_v4/tables'
MIN_SITES = 30
PAIRS = [('qin', 'loomba'), ('qin', 'epos'), ('loomba', 'epos')]

d = {c: pd.read_csv(f'{DS}/{c}_site_ds.tsv.gz', sep='\t', dtype={'species': str})
     for c in ('qin', 'loomba', 'epos')}
for c in d:
    print(c, d[c].shape, d[c].species.nunique())

rows = []
for a, b in PAIRS:
    pair = f'{a}-{b}'
    ka = set(d[a].species); kb = set(d[b].species)
    rows_p = []
    for s in sorted(ka & kb):
        x = d[a][d[a].species == s][['site', 'ds']]
        y = d[b][d[b].species == s][['site', 'ds']]
        m = x.merge(y, on='site', suffixes=('_1', '_2')).dropna()
        if len(m) < MIN_SITES:
            continue
        rho = spearmanr(m.ds_1, m.ds_2)
        r = pearsonr(m.ds_1, m.ds_2)
        rows.append(dict(panel='pair', pair=pair, species=s, n_sites=len(m),
                         spearman=round(float(rho.statistic), 3),
                         pearson=round(float(r.statistic), 3),
                         p_spearman=float(rho.pvalue)))
    print(pair, 'species>=30:', sum(1 for r in rows if r['pair'] == pair and r['panel'] == 'pair'))

# triple panel: species in all three cohorts, sites shared by all three
tri = sorted(set(d['qin'].species) & set(d['loomba'].species) & set(d['epos'].species))
for s in tri:
    xs = {c: d[c][d[c].species == s][['site', 'ds']] for c in d}
    m = xs['qin'].merge(xs['loomba'], on='site', suffixes=('_q', '_l')).merge(
        xs['epos'].rename(columns={'ds': 'ds_e'}), on='site')
    if len(m) < MIN_SITES:
        continue
    for a, b in PAIRS:
        ca = {'qin': 'ds_q', 'loomba': 'ds_l', 'epos': 'ds_e'}[a]
        cb = {'qin': 'ds_q', 'loomba': 'ds_l', 'epos': 'ds_e'}[b]
        rho = spearmanr(m[ca], m[cb]); r = pearsonr(m[ca], m[cb])
        rows.append(dict(panel='triple', pair=f'{a}-{b}', species=s, n_sites=len(m),
                         spearman=round(float(rho.statistic), 3),
                         pearson=round(float(r.statistic), 3),
                         p_spearman=float(rho.pvalue)))
    print('triple species', s, len(m))

out = pd.DataFrame(rows)
out.to_csv(f'{DS}/ds_cross_cohort.tsv', sep='\t', index=False)
out.to_csv(f'{OUT}/Table_S18_shared_site_ds.tsv', sep='\t', index=False)

summ = {}
for (panel, pair), g in out.groupby(['panel', 'pair']):
    summ[f'{panel}|{pair}'] = dict(
        n_species=int(len(g)), n_sites_median=float(g.n_sites.median()),
        n_sites_range=[int(g.n_sites.min()), int(g.n_sites.max())],
        spearman_median=float(g.spearman.median()),
        spearman_q25=float(g.spearman.quantile(.25)),
        spearman_q75=float(g.spearman.quantile(.75)),
        spearman_min=float(g.spearman.min()), spearman_max=float(g.spearman.max()),
        pearson_median=float(g.pearson.median()),
        frac_positive_spearman=float((g.spearman > 0).mean()),
        frac_positive_pearson=float((g.pearson > 0).mean()))
json.dump(summ, open(f'{DS}/ds_cross_cohort_summary.json', 'w'), indent=1)
print(json.dumps(summ, indent=1))
