#!/usr/bin/env python3
"""readshare_fit_stats.py — PH-02 follow-up: goodness-of-fit and overdispersion of the
Poisson callability model against the orthogonal GT-Pro read-share proxy (Qin primary 237).

Inputs
  - docs/revision_v4/tables/Table_S19_readshare_callability.tsv (per-species median
    callable fraction observed and Poisson prediction from per-sample read shares)
  - results/qin_v1/lmm/qin_dosage.tsv.gz restricted to the 237 primary runs (per-site
    callable counts k, for the site-level dispersion moments)
  - metadata/qin_samplesheet.tsv (primary run list)

Outputs (results/v18_20261224/readshare/)
  - readshare_species_fit.tsv   per-species site moments and dispersion
  - readshare_bins.tsv          decile calibration table
  - readshare_fit_stats.json    headline numbers

Definitions
  observed callable fraction y_s : median over sites of k/237 (as Table S19)
  Poisson prediction p_s         : mean over the 237 samples of P(K>=3 | lambda_is),
                                   lambda_is = (4.78 Gb / 3 Mb) * share_is  (no free parameter)
  fit: Pearson R^2, Spearman rho, RMSE, bias, OLS calibration slope/intercept
  site-level overdispersion: OD_s = var_site(k) / [n * pbar * (1 - pbar)], n = 237,
      pbar = mean_site(k)/n  (1.0 = binomial/Poisson; >1 = extra-binomial site variation)
  residual dispersion across species: quasi-binomial Pearson phi per abundance decile,
      D_s = (y_s - p_s)^2 / [p_s (1 - p_s) / n], reported as median in the decile.
"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
T19 = f'{ROOT}/docs/revision_v4/tables/Table_S19_readshare_callability.tsv'
MAT = f'{ROOT}/results/qin_v1/lmm/qin_dosage.tsv.gz'
META = f'{ROOT}/metadata/qin_samplesheet.tsv'
OUT = f'{ROOT}/results/v18_20261224/readshare'
N = 237

meta = pd.read_csv(META, sep='\t')
prim = set(meta.loc[meta['primary'] == 'yes', 'run_id'])
print('primary runs', len(prim), flush=True)

acc = {}
n_chunks = 0
with pd.read_csv(MAT, sep='\t', chunksize=40000, na_values=['NA'], dtype={'site': str}) as it:
    for ch in it:
        n_chunks += 1
        cols = [c for c in ch.columns if c != 'site' and c in prim]
        P = ch[cols].to_numpy(dtype=np.float32)
        M = ~np.isnan(P)
        nc = M.sum(1)
        sm = np.nansum(P, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            prev = np.where(nc > 0, (P > 0).sum(1) / nc, 0)
            maf = np.where(nc > 0, np.minimum(sm / nc, 1 - sm / nc), 0)
        keepq = (prev >= 0.10) & (maf >= 0.05) & (nc > 0)
        if not keepq.any():
            continue
        k = nc[keepq].astype(np.float64)
        sp = ch['site'].str.split('|', n=1).str[0].to_numpy()[keepq]
        codes, uniq = pd.factorize(sp)
        K = len(uniq)
        s1 = np.bincount(codes, weights=k, minlength=K)
        s2 = np.bincount(codes, weights=k * k, minlength=K)
        cnt = np.bincount(codes, minlength=K)
        for i, s in enumerate(uniq):
            a = acc.get(s)
            if a is None:
                acc[s] = [cnt[i], s1[i], s2[i]]
            else:
                a[0] += cnt[i]; a[1] += s1[i]; a[2] += s2[i]
        if n_chunks % 25 == 0:
            print('chunk', n_chunks, 'species', len(acc), flush=True)

rows = []
for s, (n, s1, s2) in acc.items():
    mean_k = s1 / n
    var_k = max(s2 / n - mean_k ** 2, 0.0)
    pbar = mean_k / N
    exp_var = N * pbar * (1 - pbar)
    od = var_k / exp_var if exp_var > 0 else np.nan
    rows.append(dict(species=s, n_sites_moments=n, mean_callable_samples=mean_k,
                     var_callable_samples=var_k, mean_callable_frac=pbar,
                     exp_binom_var=exp_var, od_site=od,
                     rho_beta_binom=(od - 1) / (N - 1) if np.isfinite(od) else np.nan))
mom = pd.DataFrame(rows)
print('species with moments', len(mom), flush=True)

d = pd.read_csv(T19, sep='\t', dtype={'species': str}).merge(mom, on='species', how='left')
print('n_sites match:', int((d.n_sites == d.n_sites_moments).sum()), '/', len(d), flush=True)
y = d.callable_frac_obs.values
p = d.poisson_pred.values
mb = d.block.values

def fit_stats(yy, pp, label):
    r = stats.pearsonr(yy, pp)[0]
    rho = stats.spearmanr(yy, pp)[0]
    rmse = float(np.sqrt(np.mean((yy - pp) ** 2)))
    sl, ic, rv, pv, se = stats.linregress(pp, yy)
    return dict(label=label, n=int(len(yy)), spearman=float(rho), pearson_r=float(r),
                r2=float(r * r), rmse=rmse, mae=float(np.mean(np.abs(yy - pp))),
                bias=float(np.mean(yy - pp)), slope=float(sl), intercept=float(ic),
                median_ratio=float(np.median(yy / pp)))

fits = [fit_stats(y, p, 'all 799 species'),
        fit_stats(y[mb], p[mb], '32 testable blocks'),
        fit_stats(y[~mb], p[~mb], '767 other species')]
for f in fits:
    print(f, flush=True)

d['dec'] = pd.qcut(d.readshare_mean_pct, 10, labels=False)
d['D_resid'] = (d.callable_frac_obs - d.poisson_pred) ** 2 / (d.poisson_pred * (1 - d.poisson_pred) / N)
d['D_resid'] = d['D_resid'].replace([np.inf, -np.inf], np.nan)
bins = d.groupby('dec').agg(
    n=('species', 'size'),
    share_min=('readshare_mean_pct', 'min'),
    share_med=('readshare_mean_pct', 'median'),
    share_max=('readshare_mean_pct', 'max'),
    obs_mean=('callable_frac_obs', 'mean'),
    obs_med=('callable_frac_obs', 'median'),
    pred_mean=('poisson_pred', 'mean'),
    pred_med=('poisson_pred', 'median'),
    od_site_med=('od_site', 'median'),
    od_site_p25=('od_site', lambda x: np.nanpercentile(x, 25)),
    od_site_p75=('od_site', lambda x: np.nanpercentile(x, 75)),
    rho_med=('rho_beta_binom', 'median'),
).reset_index()
bins['ratio_obs_pred_med'] = bins.obs_med / bins.pred_med
bins['ratio_obs_pred_mean'] = bins.obs_mean / bins.pred_mean
bins['median_D_resid'] = d.groupby('dec')['D_resid'].median().values
print(bins.to_string(index=False), flush=True)

# low-abundance tail: species with mean read share < 0.01% (Poisson-predicted callability ~0)
for thr in (0.01, 0.005):
    t = d[d.readshare_mean_pct < thr]
    if len(t):
        print(f'tail share<{thr}%: n={len(t)} obs_med={t.callable_frac_obs.median():.5f} '
              f'pred_med={t.poisson_pred.median():.3g} ratio={(t.callable_frac_obs/t.poisson_pred).median():.1f} '
              f'od_site_med={t.od_site.median():.3g} D_resid_med={t.D_resid.median():.3g}', flush=True)

# site-level dispersion summary across all species
od = d.od_site.replace([np.inf, -np.inf], np.nan).dropna()
summary = dict(
    fits=fits,
    od_site_all=dict(n=int(len(od)), median=float(od.median()),
                     p25=float(od.quantile(0.25)), p75=float(od.quantile(0.75)),
                     frac_gt1=float((od > 1).mean()), frac_gt2=float((od > 2).mean())),
    rho_beta_binom_median=float(d.rho_beta_binom.replace([np.inf, -np.inf], np.nan).median()),
    n_species_tail_0_01=float((d.readshare_mean_pct < 0.01).sum()),
    n_species_tail_0_005=float((d.readshare_mean_pct < 0.005).sum()),
)
json.dump(summary, open(f'{OUT}/readshare_fit_stats.json', 'w'), indent=2)
d.to_csv(f'{OUT}/readshare_species_fit.tsv', sep='\t', index=False)
bins.to_csv(f'{OUT}/readshare_bins.tsv', sep='\t', index=False)
print('DONE', flush=True)
