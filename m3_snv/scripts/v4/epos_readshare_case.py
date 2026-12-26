#!/usr/bin/env python3
"""epos_readshare_case.py — replication of the Qin case-callability quasi-binomial
GLM in EPoS (and its Illumina HiSeq 2500 subset).

Inputs (AWS):
  M/epos_dosage.tsv.gz, M/epos_samplesheet.tsv, M/epos/species_cov_epos.tsv (unused),
  M/results_epos/<run>.sites.tsv.gz (raw GT-Pro genotype counts),
  /home/ubuntu/m3extra/epos20k/epos_batch_meta.tsv (instrument + outcome).
Outputs (OUT):
  epos_reads_per_sample.tsv.gz, epos_case_species_epos.tsv, epos_case_species_hiseq.tsv,
  epos_case_summary.json
"""
import gzip
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
from scipy import sparse, stats
import statsmodels.api as sm
from patsy import dmatrix

M = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124'
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/ubuntu/m3v4/r2_extra/epos'
BATCH = '/home/ubuntu/m3extra/epos20k/epos_batch_meta.tsv'
os.makedirs(OUT, exist_ok=True)

log_lines = []


def log(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log_lines.append(s)


t0 = time.time()
bmeta = pd.read_csv(BATCH, sep='\t', dtype={'sample_id': str})
bmeta = bmeta[bmeta['outcome_binary'].isin([0, 1])].drop_duplicates('sample_id')
meta_map = bmeta.set_index('sample_id')['outcome_binary'].astype(float)
inst_map = bmeta.set_index('sample_id')['instrument_model']
runs_all = bmeta['sample_id'].tolist()
log('EPoS batch metadata samples', len(runs_all), 'cases', int(meta_map.sum()),
    'hiseq', int((inst_map == 'Illumina HiSeq 2500').sum()),
    'novaseq', int((inst_map == 'Illumina NovaSeq 6000').sum()))

# ---------------- read shares from raw GT-Pro output ----------------
reads_f = os.path.join(OUT, 'epos_reads_per_sample.tsv.gz')
if not os.path.exists(reads_f):
    have = [r for r in runs_all if os.path.exists(f'{M}/results_epos/{r}.sites.tsv.gz')]
    log('runs with sites.tsv.gz', len(have), 'missing', [r for r in runs_all if r not in have])
    tmp = os.path.join(OUT, 'reads_parts')
    os.makedirs(tmp, exist_ok=True)

    def one(r):
        outp = os.path.join(tmp, r + '.tsv')
        if os.path.exists(outp):
            return r
        cmd = (f"zcat {M}/results_epos/{r}.sites.tsv.gz | "
               f"nice -n 15 awk -F'\\t' '{{sp=substr($1,1,6); s[sp]+=$2; t+=$2}} "
               f"END{{for(k in s) print k\"\\t\"s[k]\"\\t\"t}}' > {outp}.part && mv {outp}.part {outp}")
        # awk is single-threaded; 2 workers max (CPU policy <=2).
        subprocess.run(cmd, shell=True, check=True, executable='/bin/bash')
        return r

    with ThreadPoolExecutor(max_workers=2) as ex:
        done = 0
        for r in ex.map(one, have):
            done += 1
            if done % 20 == 0:
                log(f'readshare {done}/{len(have)} t={time.time()-t0:.0f}s')
    rows = []
    for r in have:
        p = os.path.join(tmp, r + '.tsv')
        with open(p) as fh:
            for line in fh:
                sp, c, t = line.rstrip('\n').split('\t')
                c = int(c); t = int(t)
                rows.append((r, sp, c, t, c / t if t else 0.0))
    df = pd.DataFrame(rows, columns=['sample', 'species', 'reads', 'total', 'share'])
    df.to_csv(reads_f, sep='\t', index=False, compression='gzip')
    log('readshare table', df.shape)
else:
    df = pd.read_csv(reads_f, sep='\t', dtype={'sample': str, 'species': str})
    log('readshare table loaded', df.shape)

share = df.pivot_table(index='species', columns='sample', values='share',
                       aggfunc='sum', fill_value=0.0)
sample_total = df.groupby('sample')['total'].first()

# ---------------- eligible sites and per-sample callable counts ----------------
MAT = f'{M}/matrix/epos_dosage.tsv.gz'
acc = {}
nsite = {}
col_order = None
n_chunks = 0
chunk = 100000
reader = pd.read_csv(MAT, sep='\t', chunksize=chunk, na_values=['NA'],
                     dtype={'site': str}, low_memory=False)
for ch in reader:
    n_chunks += 1
    if col_order is None:
        cands = [c for c in ch.columns if c != 'site' and c in meta_map.index]
        col_order = cands
        run_y = meta_map.reindex(col_order).to_numpy(float)
        run_i = inst_map.reindex(col_order).astype(str).to_numpy()
        log('matrix columns', len(ch.columns) - 1, 'matched metadata', len(col_order),
            'cases', int(run_y.sum()))
    P = ch[col_order].to_numpy(dtype=np.float32)
    Msk = ~np.isnan(P)
    nc = Msk.sum(1)
    smv = np.nansum(P, 1)
    with np.errstate(invalid='ignore', divide='ignore'):
        prev = np.where(nc > 0, (P > 0).sum(1) / nc, 0)
        maf = np.where(nc > 0, np.minimum(smv / nc, 1 - smv / nc), 0)
    keep = (prev >= 0.10) & (maf >= 0.05) & (nc > 0)
    if not keep.any():
        continue
    Mk = Msk[keep]
    sp = ch['site'].str.split('|', n=1).str[0].to_numpy()[keep]
    codes, uniq = pd.factorize(sp)
    S = sparse.csr_matrix((np.ones(len(codes), dtype=np.float32),
                           (codes, np.arange(len(codes)))),
                          shape=(len(uniq), len(codes)))
    C = S @ Mk
    cnt = np.bincount(codes, minlength=len(uniq))
    for i, s in enumerate(uniq):
        if s in acc:
            acc[s] += C[i]
            nsite[s] += int(cnt[i])
        else:
            acc[s] = C[i].copy()
            nsite[s] = int(cnt[i])
    if n_chunks % 20 == 0:
        log(f'chunk {n_chunks} species {len(acc)} t={time.time()-t0:.0f}s')

call = pd.DataFrame({s: acc[s] for s in acc}, index=col_order).T
call = call[col_order]
nsite = pd.Series(nsite)
log('species with eligible sites', len(call), 'samples', call.shape[1],
    'total sites', int(nsite.sum()))


def bh(p):
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    out = np.full(len(p), np.nan)
    pp = p[ok]; n = len(pp)
    o = np.argsort(pp)
    q = pp[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty(n); qq[o] = np.minimum(q, 1.0)
    out[ok] = qq
    return out


def meta_dl(beta, se):
    ok = np.isfinite(beta) & np.isfinite(se) & (se > 0)
    b = np.asarray(beta)[ok]; s = np.asarray(se)[ok]
    w = 1.0 / s ** 2
    bf = np.sum(w * b) / np.sum(w)
    Q = np.sum(w * (b - bf) ** 2)
    dfree = len(b) - 1
    C = np.sum(w) - np.sum(w ** 2) / np.sum(w)
    tau2 = max(0.0, (Q - dfree) / C) if C > 0 else 0.0
    wr = 1.0 / (s ** 2 + tau2)
    br = np.sum(wr * b) / np.sum(wr)
    ser = np.sqrt(1.0 / np.sum(wr))
    p = 2 * stats.norm.sf(abs(br / ser))
    return dict(k=int(len(b)), beta=float(br), se=float(ser), OR=float(np.exp(br)),
                ci_low=float(np.exp(br - 1.96 * ser)), ci_high=float(np.exp(br + 1.96 * ser)),
                p=float(p), I2=float(max(0.0, (Q - dfree) / Q) if Q > 0 else 0.0), tau2=float(tau2))


def fit_subset(label, sel_inst=None):
    if sel_inst is None:
        sel_samples = col_order
    else:
        sel_samples = [s for s, i in zip(col_order, run_i) if i == sel_inst]
    log(f'{label}: {len(sel_samples)} samples, cases {int(meta_map.reindex(sel_samples).sum())}')
    rows = []
    for s in call.index:
        n_s = int(nsite[s])
        if n_s < 50 or s not in share.index:
            continue
        sh = share.loc[s].reindex(sel_samples).fillna(0.0).to_numpy(float)
        k = call.loc[s].reindex(sel_samples).to_numpy(float)
        sel = sh > 0
        if sel.sum() < 30:
            continue
        K = k[sel]
        NS = np.full(len(K), n_s, dtype=float)
        y = K / NS
        ca = meta_map.reindex(sel_samples).to_numpy(float)[sel]
        if ca.std() == 0 or y.std() == 0:
            continue
        lg = np.log10(sh[sel])
        lt = np.log10(sample_total.reindex(sel_samples).fillna(0.0).to_numpy(float)[sel])
        rec = dict(species=s, n_sites=n_s, n_samples=int(sel.sum()),
                   n_case=int(ca.sum()), n_ctrl=int((1 - ca).sum()))
        try:
            Bm = np.asarray(dmatrix('bs(lg, df=3, degree=3, include_intercept=False)', {'lg': lg}))
            X3 = np.column_stack([np.ones(len(ca)), ca, Bm, lt])
        except Exception:
            X3 = None
        fits = [('m2', np.column_stack([np.ones(len(ca)), ca, lg, lt]))]
        if X3 is not None:
            fits.append(('m3', X3))
        for tag, X in fits:
            try:
                r = sm.GLM(y, X, family=sm.families.Binomial(), freq_weights=NS).fit(scale=1.0, maxiter=200)
                b = float(r.params[1])
                mu = np.clip(np.asarray(r.fittedvalues, float), 1e-9, 1 - 1e-9)
                chi2 = float(np.sum(NS * (y - mu) ** 2 / (mu * (1 - mu))))
                phi = chi2 / max(len(y) - X.shape[1], 1)
                se = float(r.bse[1]) * np.sqrt(phi)
                z = b / se if se > 0 else np.nan
                rec[f'{tag}_beta'] = b
                rec[f'{tag}_se'] = se
                rec[f'{tag}_or'] = float(np.exp(np.clip(b, -30, 30)))
                rec[f'{tag}_p'] = float(2 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
                rec[f'{tag}_phi'] = float(phi)
                if tag == 'm2':
                    rec['m2_beta_lg'] = float(r.params[2])
                    rec['m2_beta_lt'] = float(r.params[3])
            except Exception as e:
                rec[f'{tag}_beta'] = np.nan; rec[f'{tag}_se'] = np.nan
                rec[f'{tag}_or'] = np.nan; rec[f'{tag}_p'] = np.nan; rec[f'{tag}_phi'] = np.nan
                log('fit fail', s, tag, type(e).__name__, str(e)[:80])
        rows.append(rec)
    res = pd.DataFrame(rows)
    if len(res) == 0:
        log(f'{label}: no species fitted')
        return res, {}
    out = {}
    for tag in ['m2', 'm3']:
        res[f'{tag}_q'] = bh(res[f'{tag}_p'].values)
        d = res[np.isfinite(res[f'{tag}_p'])]
        out[tag] = dict(
            n_species=int(len(d)),
            median_OR=float(d[f'{tag}_or'].median()),
            iqr_OR=[float(d[f'{tag}_or'].quantile(0.25)), float(d[f'{tag}_or'].quantile(0.75))],
            n_p05=int((d[f'{tag}_p'] < 0.05).sum()),
            n_q05=int((d[f'{tag}_q'] < 0.05).sum()),
            min_p=float(d[f'{tag}_p'].min()),
            species_min_p=str(d.loc[d[f'{tag}_p'].idxmin(), 'species']),
            meta_dl=meta_dl(d[f'{tag}_beta'].values, d[f'{tag}_se'].values),
            phi_median=float(d[f'{tag}_phi'].median()),
            phi_iqr=[float(d[f'{tag}_phi'].quantile(0.25)), float(d[f'{tag}_phi'].quantile(0.75))],
            candidates={str(r['species']): {f'{tag}_or': float(r[f'{tag}_or']), f'{tag}_p': float(r[f'{tag}_p'])}
                        for _, r in d[d['species'].astype(str).isin(['102057', '102438', '101378', '103694', '102580', '100041', '102545', '101300', '100271'])].iterrows()},
        )
        # sensitivity excluding |log OR| > 2
        sub = d[np.abs(np.log(d[f'{tag}_or'])) <= 2]
        out[tag]['sensitivity_excl_abslogOR_gt2'] = dict(
            n_species=int(len(sub)), excluded=int(len(d) - len(sub)),
            median_OR=float(sub[f'{tag}_or'].median()),
            n_q05=int((sub[f'{tag}_q'] < 0.05).sum()),
            meta_dl=meta_dl(sub[f'{tag}_beta'].values, sub[f'{tag}_se'].values))
    res.to_csv(os.path.join(OUT, f'epos_case_species_{label}.tsv'), sep='\t', index=False, float_format='%.6g')
    log(f'{label}: {len(res)} species; m2 median OR {out["m2"]["median_OR"]:.3f}; q05 {out["m2"]["n_q05"]}')
    return res, out


res_all, sum_all = fit_subset('epos')
res_hi, sum_hi = fit_subset('hiseq', sel_inst='Illumina HiSeq 2500')

summary = dict(n_samples_metadata=len(runs_all), epos=sum_all, hiseq2500=sum_hi)
json.dump(summary, open(os.path.join(OUT, 'epos_case_summary.json'), 'w'), indent=2)
open(os.path.join(OUT, 'epos_case_log.txt'), 'w').write('\n'.join(log_lines))
log('DONE', time.time() - t0)
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != 'candidates'} for k, v in summary.items() if isinstance(v, dict)}, indent=2)[:2500])
