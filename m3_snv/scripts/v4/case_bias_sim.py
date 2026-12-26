#!/usr/bin/env python3
"""case_bias_sim.py — does the residual case-callability disadvantage (OR ~0.92-0.96)
bias the species-level permutation statistic T?

Question (from the second reviewer/logic pass): the case-callability residual found by
case_callability_test.py is small (an eleven-fold read-share difference shifts calling
odds 45-fold; case status shifts them OR 0.96, i.e. ~2-6% of a read share decade). Does
such an imbalance make T (which weights sites by the harmonic mean of group called
counts) anti-conservative?

Design (count-level, no re-calling; Qin 237 primary runs, the 32 testable block species):
  For every QC-passing site (prevalence >= 0.10, MAF >= 0.05; same as Table S19) that is
  called in >= 5 cases and >= 5 controls we keep (nc, n0, p_hat), capped at MAXSITES per
  species (random 4000, as the main analysis).
  (A) null_unbiased : labels random -> NC ~ Hypergeom(nc+n0, n_case, n_total); genotypes
      drawn Binomial(2*NC, p_hat) in each group (no true difference).
  (B) null_biased   : case call odds multiplied by OR_target at each site relative to the
      observed control call rate: logit r_case' = logit(r_ctrl) + ln(OR_target);
      NC ~ Binom(n_case, r_case'), NC0 ~ Binom(n_ctrl, r_ctrl).
      Genotypes drawn as in (A) -> no true allele difference, only the callability gap.
  T is computed exactly as in the main analysis: per-site w = 2*NC*NC0/(NC+NC0), ok =
  (NC>=5)&(NC0>=5), p_g = S_g/(2*N_g), T = sum(w*(p1-p0)^2)/sum(w).

If the weighting self-normalises (w * [p(1-p)/(2NC) + p(1-p)/(2NC0)] = p(1-p) for any
NC,NC0), (B) should reproduce (A): same quantiles, empirical type I error ~ nominal.
Outputs results/v18_20261224/case_test/case_bias_sim.json and _species.tsv.
"""
import json
import os
import time

import numpy as np
import pandas as pd
from scipy.special import gammaln
from scipy.stats import hypergeom

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MAT = f'{ROOT}/results/qin_v1/lmm/qin_dosage.tsv.gz'
META = f'{ROOT}/metadata/qin_samplesheet.tsv'
T19 = f'{ROOT}/docs/revision_v4/tables/Table_S19_readshare_callability.tsv'
OUT = f'{ROOT}/results/v18_20261224/case_test'
MAXSITES = 1000
B = 1000
OR_GRID = [1.0, 0.96, 0.92, 0.80]
RNG = np.random.default_rng(20261224)

t0 = time.time()
logf = open(f'{OUT}/case_bias_sim_log.txt', 'w')


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    logf.write(s + '\n')
    logf.flush()


meta = pd.read_csv(META, sep='\t')
prim = meta.loc[meta['primary'] == 'yes'].copy()
runs = prim['run_id'].astype(str).tolist()
is_case = prim.set_index('run_id')['outcome_binary'].reindex(runs).to_numpy(dtype=int)
n_case = int(is_case.sum())
n_ctrl = len(runs) - n_case
log('primary runs', len(runs), 'cases', n_case, 'controls', n_ctrl)

t19 = pd.read_csv(T19, sep='\t', dtype={'species': str})
blocks = set(t19.loc[t19.block == True, 'species'])
log('block species', len(blocks))

# ---------------- stream the dosage matrix, keep per-site stats ----------------
keep_sites = {}  # species -> list of (nc, n0, phat)
col_order = None
nsite_seen = {}
with pd.read_csv(MAT, sep='\t', chunksize=40000, na_values=['NA'],
                 dtype={'site': str}) as it:
    for ch in it:
        if col_order is None:
            col_order = [c for c in ch.columns if c != 'site' and c in set(runs)]
            log('columns kept', len(col_order))
        P = ch[col_order].to_numpy(dtype=np.float32)
        M = ~np.isnan(P)
        nc_all = M.sum(1)
        smv = np.nansum(P, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            prev = np.where(nc_all > 0, (P > 0).sum(1) / nc_all, 0)
            maf = np.where(nc_all > 0, np.minimum(smv / nc_all, 1 - smv / nc_all), 0)
        sp = ch['site'].str.split('|', n=1).str[0].to_numpy()
        sel = np.isin(sp, list(blocks)) & (prev >= 0.10) & (maf >= 0.05) & (nc_all > 0)
        if not sel.any():
            continue
        Ps = P[sel]
        Ms = M[sel]
        nc = (Ms[:, is_case == 1]).sum(1)
        n0 = (Ms[:, is_case == 0]).sum(1)
        sm = np.nansum(Ps, 1)
        phat = sm / np.maximum(2 * (nc + n0), 1)
        sps = sp[sel]
        for s in np.unique(sps):
            m = sps == s
            keep_sites.setdefault(s, []).append(
                np.column_stack([nc[m], n0[m], phat[m]]).astype(np.float32))
log('stream done', round(time.time() - t0), 's')

rows = []
pooled = {orv: {'t_gt_q': [0, 0, 0], 'n': 0} for orv in OR_GRID}
for orv in OR_GRID:
    pooled[orv]['exceed'] = {}
for s in sorted(keep_sites):
    A = np.vstack(keep_sites[s])
    rng_s = np.random.default_rng(abs(hash(s)) % (2 ** 32) if False else int(s))
    if len(A) > MAXSITES:
        idx = rng_s.choice(len(A), MAXSITES, replace=False)
        A = A[idx]
    nc = A[:, 0].astype(int)
    n0 = A[:, 1].astype(int)
    ph = np.clip(A[:, 2], 1e-4, 1 - 1e-4)
    ok0 = (nc + n0 >= 10) & (nc + n0 < n_case + n_ctrl)
    nc, n0, ph = nc[ok0], n0[ok0], ph[ok0]
    ntot = nc + n0
    ns = len(nc)

    N1, N0 = n_case, n_ctrl

    def logC(n, k):
        return gammaln(n + 1) - gammaln(k + 1) - gammaln(n - k + 1)

    def draw_k(m_arr, OR):
        """k = number of called samples among cases, conditioned on m = total called.
        OR=1: central hypergeometric; OR<1: Fisher noncentral (odds of the case group)."""
        kk = np.arange(m_arr.max() + 1)
        valid = (kk[None, :] >= np.maximum(0, m_arr[:, None] - N0)) & (kk[None, :] <= np.minimum(N1, m_arr[:, None]))
        lp = logC(N1, kk)[None, :] + logC(N0, m_arr[:, None] - kk) + np.log(OR) * kk[None, :]
        lp = np.where(valid, lp, -np.inf)
        lp -= lp.max(1, keepdims=True)
        prob = np.exp(lp)
        cum = np.cumsum(prob, 1)
        cum = cum / cum[:, -1:]
        u = RNG.random((len(m_arr), B))
        idx = (cum[:, None, :] < u[:, :, None]).sum(-1)
        idx = np.minimum(idx, prob.shape[1] - 1)
        return idx.astype(np.int32)

    def T_from(NC, NC0, SC, SC0):
        ok = (NC >= 5) & (NC0 >= 5)
        w = np.where(ok, 2.0 * NC * NC0 / np.maximum(NC + NC0, 1), 0.0)
        p1 = np.divide(SC, 2.0 * NC, out=np.zeros_like(SC, dtype=float), where=NC > 0)
        p0 = np.divide(SC0, 2.0 * NC0, out=np.zeros_like(SC0, dtype=float), where=NC0 > 0)
        num = (w * (p1 - p0) ** 2).sum(0)
        den = w.sum(0)
        return np.divide(num, den, out=np.zeros_like(num), where=den > 0)

    m_arr = ntot
    SC_cache = None
    for orv in OR_GRID:
        k = draw_k(m_arr, orv)
        NC = k.astype(float)
        NC0 = (m_arr[:, None] - k).astype(float)
        SC = RNG.binomial(2 * k, ph[:, None])
        SC0 = RNG.binomial(2 * (m_arr[:, None] - k), ph[:, None])
        T_B = T_from(NC, NC0, SC.astype(float), SC0.astype(float))
        if orv == OR_GRID[0]:
            T_A = T_B
            q = {a: float(np.quantile(T_A, a)) for a in (0.95, 0.99, 0.999)}
            rec = dict(species=s, sites=ns, T_A_mean=float(T_A.mean()), T_A_q95=q[0.95],
                       T_A_q99=q[0.99], T_A_q999=q[0.999])
        else:
            e = [float((T_B > q[a]).mean()) for a in (0.95, 0.99, 0.999)]
            pooled[orv]['t_gt_q'][0] += int((T_B > q[0.95]).sum())
            pooled[orv]['t_gt_q'][1] += int((T_B > q[0.99]).sum())
            pooled[orv]['t_gt_q'][2] += int((T_B > q[0.999]).sum())
            pooled[orv]['n'] += B
        rec[f'ratio_q95_or{orv}'] = float(np.quantile(T_B, 0.95) / q[0.95])
        rec[f'ratio_q99_or{orv}'] = float(np.quantile(T_B, 0.99) / q[0.99])
        rec[f'ratio_mean_or{orv}'] = float(T_B.mean() / T_A.mean())
        if orv != OR_GRID[0]:
            rec[f'typeI_or{orv}'] = e
    rows.append(rec)
    log(s, 'sites', ns, 'q95', round(q[0.95], 5), 'ratios',
        {str(orv): round(rec[f'ratio_q95_or{orv}'], 3) for orv in OR_GRID})

df = pd.DataFrame(rows)
df.to_csv(f'{OUT}/case_bias_sim_species.tsv', sep='\t', index=False)
summary = {
    'design': dict(cohort='Qin', n_primary=len(runs), n_case=n_case, n_ctrl=n_ctrl,
                   block_species=len(df), sites_per_species=f'{int(df.sites.min())}-{int(df.sites.max())}',
                   reps=B, or_grid=OR_GRID, sites_capped=MAXSITES),
    'pooled': {str(orv): {'typeI_at_0.05': pooled[orv]['t_gt_q'][0] / max(pooled[orv]['n'], 1),
                          'typeI_at_0.01': pooled[orv]['t_gt_q'][1] / max(pooled[orv]['n'], 1),
                          'typeI_at_0.001': pooled[orv]['t_gt_q'][2] / max(pooled[orv]['n'], 1),
                          'n': pooled[orv]['n']} for orv in OR_GRID if pooled[orv]['n'] > 0},
    'median_ratio_q95': {str(orv): float(df[f'ratio_q95_or{orv}'].median()) for orv in OR_GRID},
    'median_ratio_q99': {str(orv): float(df[f'ratio_q99_or{orv}'].median()) for orv in OR_GRID},
    'median_ratio_mean': {str(orv): float(df[f'ratio_mean_or{orv}'].median()) for orv in OR_GRID},
    'q95_ratio_range': {str(orv): [float(df[f'ratio_q95_or{orv}'].min()), float(df[f'ratio_q95_or{orv}'].max())] for orv in OR_GRID},
}
json.dump(summary, open(f'{OUT}/case_bias_sim.json', 'w'), indent=1)
log('done', round(time.time() - t0), 's')
for k, v in summary['pooled'].items():
    log('OR', k, 'typeI', {a: round(b, 4) for a, b in v.items() if a != 'n'})
log('median ratio q95', summary['median_ratio_q95'])
