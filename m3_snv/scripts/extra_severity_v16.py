#!/usr/bin/env python3
"""extra_severity_v16.py — Qin disease-severity gradient checks (MELD, Child-Pugh)
for the three candidate species (and all 27 blocks), using the Qin target dosage table.

Outputs:
  results/v16/severity_species.tsv   per species: aggregate-dosage trend vs MELD/CP,
                                     site-level MELD regression counts
  results/v16/severity_top_sites.tsv site-level MELD regression for the 24 candidate top sites
  results/v16/severity_summary.json
"""
import json, os
import numpy as np
import pandas as pd
from scipy import stats

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
OUT = os.path.join(ROOT, 'results/v16')
os.makedirs(OUT, exist_ok=True)

q = pd.read_csv(os.path.join(ROOT, 'metadata/qin_samplesheet.tsv'), sep='\t', dtype=str)
q = q[q.outcome_binary.isin(['0', '1'])].copy()
q['meld_n'] = pd.to_numeric(q.meld, errors='coerce')
q.loc[q.meld_n < 0, 'meld_n'] = np.nan
q['cp_n'] = pd.to_numeric(q.child_pugh, errors='coerce')
cases = q[q.outcome_binary == '1'].set_index('run_id')

D = pd.read_csv(os.path.join(ROOT, 'results/qin_extra_20261222/qin_targets_dosage.tsv'),
                sep='\t', dtype={'site': str}).set_index('site')
D.columns = [str(c) for c in D.columns]
cids = [c for c in D.columns if c in cases.index]
Dc = D[cids].astype(float)
meld = cases.loc[cids, 'meld_n'].to_numpy(float)
cp = cases.loc[cids, 'cp_n'].to_numpy(float)
valid_m = ~np.isnan(meld)
xm = (meld - np.nanmean(meld)) / np.nanstd(meld)
print('cases in dosage', len(cids), 'valid MELD', valid_m.sum(), 'CP', (~np.isnan(cp)).sum())

top = pd.read_csv(os.path.join(ROOT, 'evidence/annotation_v15/annotation_top_sites.tsv'),
                  sep='\t', dtype={'species': str})
top = top.set_index('site')

def site_reg(y, x):
    """simple linear regression slope t-stat / p and Pearson r; y,x with NaN"""
    ok = ~np.isnan(y) & ~np.isnan(x)
    n = int(ok.sum())
    if n < 20 or np.nanstd(y[ok]) == 0 or np.nanstd(x[ok]) == 0:
        return dict(n=n, r=np.nan, p=np.nan, beta=np.nan)
    r, p = stats.pearsonr(y[ok], x[ok])
    beta = r * np.nanstd(y[ok]) / np.nanstd(x[ok])
    return dict(n=n, r=float(r), p=float(p), beta=float(beta))

species_rows = []
site_rows = []
sp_arr = D.index.str.split('|').str[0].to_numpy()
for sp in sorted(pd.unique(sp_arr)):
    idx = np.where(sp_arr == sp)[0]
    sub = Dc.iloc[idx]
    # species aggregate dosage: sites with common variant (MAF 0.05-0.5) and >=80% genotyped in cases
    M = ~np.isnan(sub.to_numpy())
    V = sub.to_numpy()
    ngen = M.sum(1)
    maf = np.nanmean(V, 1) / 2.0
    keep = (ngen >= 20) & (maf >= 0.05) & (maf <= 0.5)
    if keep.sum() < 3:
        keep = ngen >= 20
    if keep.sum() == 0:
        keep = np.ones(len(sub), dtype=bool)
    agg = np.nanmean(V[keep], 0)
    samp_n = M[keep].sum(0)
    agg = np.where(samp_n >= 3, agg, np.nan)
    okm = valid_m & ~np.isnan(agg)
    rho_m, p_m = stats.spearmanr(agg[okm], meld[okm]) if okm.sum() > 10 else (np.nan, np.nan)
    okc = ~np.isnan(cp) & ~np.isnan(agg)
    rho_c, p_c = stats.spearmanr(agg[okc], cp[okc]) if okc.sum() > 10 else (np.nan, np.nan)
    # CP B/C vs A among cases
    ab = okc & (cp <= 6); bc = okc & (cp >= 7)
    if ab.sum() > 5 and bc.sum() > 5:
        tdiff = float(np.nanmean(agg[bc]) - np.nanmean(agg[ab]))
        _, p_diff = stats.ttest_ind(agg[bc], agg[ab], equal_var=False)
    else:
        tdiff, p_diff = np.nan, np.nan
    # site-level MELD regressions (sites genotyped in >=50% of valid-MELD cases)
    ntest = 0; n05 = 0; minp = np.nan; top_site = ''
    for k, row in enumerate(sub.itertuples(index=False)):
        y = np.asarray(row, float)
        if (~np.isnan(y[valid_m])).sum() < 20:
            continue
        res = site_reg(y[valid_m], xm[valid_m])
        if np.isnan(res['p']):
            continue
        ntest += 1
        if res['p'] < 0.05:
            n05 += 1
        if np.isnan(minp) or res['p'] < minp:
            minp = res['p']; top_site = sub.index[k]
    species_rows.append(dict(species=sp, n_sites=int(len(idx)), n_agg_sites=int(keep.sum()),
                             n_sites_tested=ntest, n_site_p05=n05,
                             expected_p05=round(0.05 * ntest, 2),
                             min_site_p=minp, top_meld_site=top_site,
                             agg_rho_meld=rho_m, agg_p_meld=p_m,
                             agg_rho_cp=rho_c, agg_p_cp=p_c,
                             cp_bc_minus_a=tdiff, cp_p=p_diff))
    if sp in ('101378', '102580', '103694'):
        for k, s in enumerate(sub.index):
            y = sub.iloc[k].to_numpy(float)
            res = site_reg(y[valid_m], xm[valid_m])
            if np.isnan(res['p']):
                continue
            site_rows.append(dict(species=sp, site=s, n=res['n'], r_meld=res['r'],
                                  p_meld=res['p'], beta_meld=res['beta'],
                                  in_top8=bool(s in top.index)))

spdf = pd.DataFrame(species_rows)
spdf.to_csv(os.path.join(OUT, 'severity_species.tsv'), sep='\t', index=False)
tdf = pd.DataFrame(site_rows).sort_values(['species', 'p_meld'])
tdf.to_csv(os.path.join(OUT, 'severity_top_sites.tsv'), sep='\t', index=False)

summ = {}
for sp in ['101378', '102580', '103694']:
    r = spdf[spdf.species == sp].iloc[0].to_dict()
    rr = tdf[tdf.species == sp]
    summ[sp] = {k: (None if (isinstance(v, float) and np.isnan(v)) else v) for k, v in r.items()}
    summ[sp]['top8_in_tested'] = int(rr.in_top8.sum())
    summ[sp]['n_top8_sites_with_data'] = int(len(rr[rr.in_top8]))
    summ[sp]['top8_min_p'] = float(rr[rr.in_top8].p_meld.min()) if rr.in_top8.any() else None
    summ[sp]['site_p05_among_tested'] = [int(rr[rr.in_top8].shape[0]), float(rr[rr.in_top8].p_meld.lt(0.05).sum())]
json.dump(summ, open(os.path.join(OUT, 'severity_summary.json'), 'w'), indent=1, default=str)
print(spdf[spdf.species.isin(['101378', '102580', '103694'])].to_string(index=False))
print('written', OUT)
