#!/usr/bin/env python3
"""extra_severity_v3.py — Qin disease-severity checks (MELD, Child-Pugh) on the
237 primary runs, all 31 canonical species; site-level MELD tests for the top-8
LMM sites of every nominal species (31-species universe)."""
import json, os
import numpy as np
import pandas as pd
from scipy import stats

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
OUT = os.path.join(ROOT, 'results/v3_20261223/severity')
os.makedirs(OUT, exist_ok=True)

q = pd.read_csv(os.path.join(ROOT, 'results/v3_20261223/inputs/qin_meta_primary.tsv'), sep='\t', dtype=str)
q['meld_n'] = pd.to_numeric(q.meld, errors='coerce')
q['cp_n'] = pd.to_numeric(q.child_pugh, errors='coerce')
cases = q[q.outcome_binary == '1'].set_index('run_id')
D = pd.read_csv(os.path.join(ROOT, 'results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv'),
                sep='\t', dtype={'site': str}, na_values=['NA']).set_index('site')
cids = [c for c in D.columns if c in cases.index]
Dc = D[cids].astype(float)
meld = cases.loc[cids, 'meld_n'].to_numpy(float)
cp = cases.loc[cids, 'cp_n'].to_numpy(float)
valid_m = ~np.isnan(meld)
xm = (meld - np.nanmean(meld)) / np.nanstd(meld)
print('cases in dosage', len(cids), 'valid MELD', valid_m.sum(), 'CP', (~np.isnan(cp)).sum())

s1 = pd.read_csv(os.path.join(ROOT, 'docs/submission/tables/Table_S1_per_species_three_cohorts.tsv'), sep='\t', dtype={'species_id': str})
q1 = s1[s1.cohort == 'Qin']
nominal = q1[q1.perm_p < 0.05].sort_values('perm_p')['species_id'].tolist()
lmm = pd.read_csv(os.path.join(ROOT, 'results/v3_20261223/ec2/qin_lmm_v3_results.tsv'), sep='\t', dtype={'species': str})
top8 = lmm.sort_values('p_wald').groupby('species').head(8).groupby('species')['site'].apply(list).to_dict()


def site_reg(y, x):
    ok = ~np.isnan(y) & ~np.isnan(x)
    n = int(ok.sum())
    if n < 20 or np.nanstd(y[ok]) == 0 or np.nanstd(x[ok]) == 0:
        return dict(n=n, r=np.nan, p=np.nan, beta=np.nan)
    r, p = stats.pearsonr(y[ok], x[ok])
    beta = r * np.nanstd(y[ok]) / np.nanstd(x[ok])
    return dict(n=n, r=float(r), p=float(p), beta=float(beta))


species_rows = []
site_rows = []
sp_arr = Dc.index.str.split('|').str[0].to_numpy()
for sp in sorted(pd.unique(sp_arr)):
    idx = np.where(sp_arr == sp)[0]
    sub = Dc.iloc[idx]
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
    ab = okc & (cp <= 6); bc = okc & (cp >= 7)
    if ab.sum() > 5 and bc.sum() > 5:
        tdiff = float(np.nanmean(agg[bc]) - np.nanmean(agg[ab]))
        _, p_diff = stats.ttest_ind(agg[bc], agg[ab], equal_var=False)
    else:
        tdiff, p_diff = np.nan, np.nan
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
                             agg_rho_meld=round(float(rho_m), 4), agg_p_meld=round(float(p_m), 4),
                             agg_rho_cp=round(float(rho_c), 4), agg_p_cp=round(float(p_c), 4),
                             cp_bc_minus_a=round(tdiff, 4) if not np.isnan(tdiff) else np.nan,
                             cp_p=round(float(p_diff), 4) if not np.isnan(p_diff) else np.nan))
    if sp in nominal:
        tset = set(top8.get(sp, []))
        for k, s in enumerate(sub.index):
            if s not in tset:
                continue
            y = sub.iloc[k].to_numpy(float)
            res = site_reg(y[valid_m], xm[valid_m])
            site_rows.append(dict(species=sp, site=s, n=res['n'], r_meld=res['r'],
                                  p_meld=res['p'], beta_meld=res['beta']))

spdf = pd.DataFrame(species_rows).sort_values('species')
spdf.to_csv(os.path.join(OUT, 'severity_species.tsv'), sep='\t', index=False)
tdf = pd.DataFrame(site_rows).sort_values(['species', 'p_meld'])
tdf.to_csv(os.path.join(OUT, 'severity_top_sites.tsv'), sep='\t', index=False)
summ = {}
for sp in nominal:
    r = spdf[spdf.species == sp].iloc[0].to_dict()
    rr = tdf[tdf.species == sp]
    summ[sp] = {k: (None if (isinstance(v, float) and np.isnan(v)) else v) for k, v in r.items()}
    summ[sp]['n_top8_sites_with_data'] = int(len(rr))
    summ[sp]['top8_min_p'] = float(rr.p_meld.min()) if len(rr) else None
    summ[sp]['top8_n_p05'] = int((rr.p_meld < 0.05).sum())
json.dump(summ, open(os.path.join(OUT, 'severity_summary.json'), 'w'), indent=1, default=str)
print(spdf[spdf.species.isin(nominal)].to_string(index=False))
print('written', OUT)
