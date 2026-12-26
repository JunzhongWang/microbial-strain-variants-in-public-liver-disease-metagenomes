#!/usr/bin/env python3
"""case_callability_test.py — direct test of whether disease status adds anything to
callability beyond abundance (adjudicates the "abundance rather than disease" claim).

Qin primary 237 runs. For each species and sample:
  k_is = number of eligible sites (prevalence >= 0.10, MAF >= 0.05, same QC as
         Table S19) with a non-NA dosage call
  n_s  = number of eligible sites of the species
  share_is = GT-Pro read share (reads_per_sample.tsv.gz)
  p_is = P(Poisson(lambda_is) >= 3), lambda_is = (4.78 Gb / 3 Mb) * share_is
  total_i = total GT-Pro assigned reads at catalog sites in sample i

Models (one per species, samples with share > 0, n_s >= 50):
  M1: k_is ~ case_i, offset = logit(p_is)            (disease beyond abundance model)
  M2: k_is ~ case_i + log10(share_is) + log10(total_i)  (abundance-adjusted logistic)
Quasi-binomial GLM (Binomial family, scale='X2').

Outputs (results/v18_20261224/case_test/):
  case_test_species.tsv    per-species OR, SE, p for M1 and M2
  case_test_summary.json   summary statistics, meta-analysis, block-species subset
  case_test_log.txt        run log
"""
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.stats import poisson
import statsmodels.api as sm

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MAT = f'{ROOT}/results/qin_v1/lmm/qin_dosage.tsv.gz'
META = f'{ROOT}/metadata/qin_samplesheet.tsv'
SHARE = f'{ROOT}/results/v18_20261224/readshare/reads_per_sample.tsv.gz'
T19 = f'{ROOT}/docs/revision_v4/tables/Table_S19_readshare_callability.tsv'
OUT = f'{ROOT}/results/v18_20261224/case_test'
os.makedirs(OUT, exist_ok=True)

N = 237
LAMBDA_CONST = 4.78e9 / 3.0e6  # reads per variant site, same as Table S19

log_lines = []
def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log_lines.append(s)

t0 = time.time()
meta = pd.read_csv(META, sep='\t')
prim = meta.loc[meta['primary'] == 'yes'].copy()
runs = prim['run_id'].astype(str).tolist()
assert len(runs) == N, len(runs)
case = prim.set_index('run_id')['outcome_binary'].astype(float)
log('primary runs', len(runs), 'cases', int(case.sum()))

# ---------------- per-sample x species callable counts (streaming) ----------------
acc = {}
nsite = {}
col_order = None
n_chunks = 0
with pd.read_csv(MAT, sep='\t', chunksize=40000, na_values=['NA'], dtype={'site': str}) as it:
    for ch in it:
        n_chunks += 1
        if col_order is None:
            col_order = [c for c in ch.columns if c != 'site' and c in set(runs)]
            log('columns kept', len(col_order))
        cols = col_order
        P = ch[cols].to_numpy(dtype=np.float32)
        M = ~np.isnan(P)
        nc = M.sum(1)
        smv = np.nansum(P, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            prev = np.where(nc > 0, (P > 0).sum(1) / nc, 0)
            maf = np.where(nc > 0, np.minimum(smv / nc, 1 - smv / nc), 0)
        keep = (prev >= 0.10) & (maf >= 0.05) & (nc > 0)
        if not keep.any():
            continue
        Mk = M[keep]
        sp = ch['site'].str.split('|', n=1).str[0].to_numpy()[keep]
        codes, uniq = pd.factorize(sp)
        S = sparse.csr_matrix(
            (np.ones(len(codes), dtype=np.float32), (codes, np.arange(len(codes)))),
            shape=(len(uniq), len(codes)))
        C = S @ Mk  # K x 237
        cnt = np.bincount(codes, minlength=len(uniq))
        for i, s in enumerate(uniq):
            if s in acc:
                acc[s] += C[i]
                nsite[s] += int(cnt[i])
            else:
                acc[s] = C[i].copy()
                nsite[s] = int(cnt[i])
        if n_chunks % 25 == 0:
            log(f'chunk {n_chunks} species {len(acc)} t={time.time()-t0:.0f}s')

cols = col_order
call = pd.DataFrame({s: acc[s] for s in acc}, index=cols).T  # species x samples (columns=cols order)
call = call[ runs ]  # align to runs order
nsite = pd.Series(nsite)
log('species accumulated', len(call), 'total sites', int(nsite.sum()))

# ---------------- shares ----------------
rd = pd.read_csv(SHARE, sep='\t', dtype={'sample': str, 'species': str})
share = rd.pivot_table(index='species', columns='sample', values='share', aggfunc='sum', fill_value=0.0)
share = share.reindex(columns=runs, fill_value=0.0)
tot = rd.groupby('sample')['reads'].sum().reindex(runs).astype(float)
log('share species', share.shape, 'total reads range', float(tot.min()), float(tot.max()))

# ---------------- per-species models ----------------
rows = []
for s in call.index:
    n_s = int(nsite[s])
    if n_s < 50:
        continue
    if s not in share.index:
        continue
    sh = share.loc[s].to_numpy(dtype=float)
    k = call.loc[s].to_numpy(dtype=float)
    sel = sh > 0
    if sel.sum() < 30:
        continue
    K = k[sel]
    NS = np.full(len(K), n_s, dtype=float)
    y = K / NS
    ca = case.reindex(runs).to_numpy()[sel]
    lg = np.log10(sh[sel])
    lt = np.log10(tot.to_numpy()[sel])
    if ca.std() == 0 or y.std() == 0:
        continue
    lam = LAMBDA_CONST * sh[sel]
    p_pois = poisson.sf(2, lam)
    p_pois = np.clip(p_pois, 1e-12, 1 - 1e-12)
    off = np.log(p_pois / (1 - p_pois))
    rec = dict(species=s, n_sites=n_s, n_samples=int(sel.sum()), n_case=int(ca.sum()),
               n_ctrl=int((1 - ca).sum()))
    # Quasi-binomial dispersion at the SAMPLE level (df = n_samples - n_par).
    # y_is are fractions of sites within one sample and are strongly correlated across
    # sites (all share that sample's depth), so the binomial n must not be n_s x 237:
    # GLM freq_weights=NS inflates precision ~sqrt(n_s)-fold. We fit with the binomial
    # weights (proportional to n_s) but estimate phi = X2 / (n_samples - p).
    # M3: M2 with a cubic spline in log10(share) (3 df), to check that the linear
    # abundance term is not misspecified (the Poisson callability curve is sigmoid).
    from patsy import dmatrix
    try:
        B = np.asarray(dmatrix('bs(lg, df=3, degree=3, include_intercept=False)', {'lg': lg}))
        X3 = np.column_stack([np.ones(len(ca)), ca, B, lt])
    except Exception:
        X3 = None
    fits = [('m2', np.column_stack([np.ones(len(ca)), ca, lg, lt]), None)]
    if X3 is not None:
        fits.append(('m3', X3, None))
    # M1 (Poisson-offset calibration + case) only where the offset is not degenerate
    if len(p_pois) >= 30 and float(np.median(p_pois)) >= 0.01:
        fits.insert(0, ('m1', np.column_stack([np.ones(len(ca)), ca]), off))
    for tag, X, use_off in fits:
        try:
            kw = dict(family=sm.families.Binomial(), freq_weights=NS)
            if use_off is not None:
                kw['offset'] = use_off
            r = sm.GLM(y, X, **kw).fit(scale=1.0, maxiter=200)
            b = float(r.params[1])
            mu = np.clip(np.asarray(r.fittedvalues, dtype=float), 1e-9, 1 - 1e-9)
            chi2 = float(np.sum(NS * (y - mu) ** 2 / (mu * (1 - mu))))
            phi = chi2 / max(len(y) - X.shape[1], 1)
            se = float(r.bse[1]) * np.sqrt(phi)
            z = b / se if se > 0 else np.nan
            p = float(2 * stats.norm.sf(abs(z)))
            rec[f'{tag}_beta'] = b
            rec[f'{tag}_se'] = se
            rec[f'{tag}_or'] = float(np.exp(np.clip(b, -30, 30)))
            rec[f'{tag}_p'] = p
            rec[f'{tag}_phi'] = float(phi)
            if tag in ('m2', 'm3'):
                # abundance and total-reads coefficients (index 2 for m2; spline block last for m3)
                if tag == 'm2':
                    rec[f'{tag}_beta_lg'] = float(r.params[2])
                    rec[f'{tag}_se_lg'] = float(r.bse[2]) * np.sqrt(phi)
                rec[f'{tag}_beta_lt'] = float(r.params[-1])
        except Exception as e:
            rec[f'{tag}_beta'] = np.nan
            rec[f'{tag}_se'] = np.nan
            rec[f'{tag}_or'] = np.nan
            rec[f'{tag}_p'] = np.nan
            rec[f'{tag}_phi'] = np.nan
            log('fit fail', s, tag, type(e).__name__, str(e)[:80])
    rows.append(rec)
    if len(rows) % 100 == 0:
        log('fitted', len(rows), 't=%.0f' % (time.time() - t0))

res = pd.DataFrame(rows)


def bh(p):
    p = np.asarray(p, dtype=float)
    ok = np.isfinite(p)
    out = np.full(len(p), np.nan)
    pp = p[ok]
    n = len(pp)
    order = np.argsort(pp)
    ranked = pp[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    out[ok] = q
    return out


def meta_dl(beta, se):
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    b = np.asarray(beta)[ok]; s = np.asarray(se)[ok]
    w = 1.0 / s ** 2
    bf = np.sum(w * b) / np.sum(w)
    Q = np.sum(w * (b - bf) ** 2)
    df = len(b) - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if C > 0 else 0.0
    wr = 1.0 / (s ** 2 + tau2)
    br = np.sum(wr * b) / np.sum(wr)
    ser = np.sqrt(1.0 / np.sum(wr))
    z = br / ser
    p = 2 * stats.norm.sf(abs(z))
    return dict(k=int(len(b)), beta_pooled=float(br), se=float(ser),
                OR_pooled=float(np.exp(br)),
                ci_low=float(np.exp(br - 1.96 * ser)), ci_high=float(np.exp(br + 1.96 * ser)),
                p=float(p), I2=float(max(0.0, (Q - df) / Q) if Q > 0 else 0.0), tau2=float(tau2))


block = pd.read_csv(T19, sep='\t', dtype={'species': str}).set_index('species')['block'].to_dict()

summary = {}
for tag in ['m1', 'm2', 'm3']:
    res[f'{tag}_q'] = bh(res[f'{tag}_p'].values)
    d = res[np.isfinite(res[f'{tag}_p'])]
    q05 = int((d[f'{tag}_q'] < 0.05).sum())
    summary[tag] = dict(
        n_species=int(len(d)),
        median_OR=float(d[f'{tag}_or'].median()),
        iqr_OR=[float(d[f'{tag}_or'].quantile(0.25)), float(d[f'{tag}_or'].quantile(0.75))],
        pct_OR_above_1=float((d[f'{tag}_or'] > 1).mean() * 100),
        n_p05=int((d[f'{tag}_p'] < 0.05).sum()),
        n_p05_expected=float(0.05 * len(d)),
        binomial_p=float(stats.binomtest(int((d[f'{tag}_p'] < 0.05).sum()), len(d), 0.05).pvalue),
        n_q05=q05,
        min_p=float(d[f'{tag}_p'].min()),
        species_min_p=d.loc[d[f'{tag}_p'].idxmin(), 'species'],
        meta_dl=meta_dl(d[f'{tag}_beta'].values, d[f'{tag}_se'].values),
    )
    b = d[d['species'].isin([k for k, v in block.items() if bool(v)])]
    summary[tag]['blocks_32'] = dict(
        n=len(b), n_p05=int((b[f'{tag}_p'] < 0.05).sum()),
        median_OR=float(b[f'{tag}_or'].median()),
        meta_dl=meta_dl(b[f'{tag}_beta'].values, b[f'{tag}_se'].values),
    )
    summary[tag]['candidates'] = {
        sp: {f'{tag}_or': float(r[f'{tag}_or']), f'{tag}_p': float(r[f'{tag}_p'])}
        for sp, r in d[d['species'].isin(['102057', '102438', '101378', '103694', '102580'])].set_index('species').iterrows()
    }

summary['n_species_total_accumulated'] = int(len(call))
summary['n_species_with_share'] = int(share.shape[0])
json.dump(summary, open(f'{OUT}/case_test_summary.json', 'w'), indent=2)

keepcols = ['species', 'n_sites', 'n_samples', 'n_case', 'n_ctrl',
            'm1_beta', 'm1_se', 'm1_or', 'm1_p', 'm1_q', 'm1_phi',
            'm2_beta', 'm2_se', 'm2_or', 'm2_p', 'm2_q', 'm2_phi', 'm2_beta_lg', 'm2_beta_lt',
            'm3_beta', 'm3_se', 'm3_or', 'm3_p', 'm3_q', 'm3_phi', 'm3_beta_lt']
res[keepcols].to_csv(f'{OUT}/case_test_species.tsv', sep='\t', index=False, float_format='%.6g')
open(f'{OUT}/case_test_log.txt', 'w').write('\n'.join(log_lines))
log('done', time.time() - t0)
print(json.dumps(summary, indent=2))
