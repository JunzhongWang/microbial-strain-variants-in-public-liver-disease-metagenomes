#!/usr/bin/env python3
"""extra_titration_full_v15.py — positive-control gradient titration on the FULL cohort
(all genotyped samples, no abundance matching; same design as the original Qin titration).
Usage: python3 extra_titration_full_v15.py <COHORT> <MAT> <META> <PREF> [NPERM]
Outputs: PREF_titration.tsv, PREF_draws.tsv, PREF.json, PREF_nullT.txt.gz
"""
import sys, csv, json, time, os
import numpy as np
import pandas as pd

COHORT, MAT, META, PREF = sys.argv[1:5]
NPERM = int(sys.argv[5]) if len(sys.argv) > 5 else 20000
SP = '102438'
FRACS = [0.00025, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.40]
NDRAW = 20
MAXSITES = 4000; MINN = 5
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'; print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

t0 = time.time()
meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    iid = hdr.index('run_id') if 'run_id' in hdr else hdr.index('sample_id')
    iy = hdr.index('outcome_binary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(iid, iy) and p[iy] in ('0', '1'):
            meta[p[iid]] = int(p[iy])
log(f'{COHORT}: meta={len(meta)}')

names = None; y = None; rows = []
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sc = ch['site'].to_numpy()
    col0 = [c for c in ch.columns if c != 'site']
    if names is None:
        names = [c for c in col0 if c in meta]
        y = np.array([meta[c] for c in names], dtype=np.int8)
        log(f'{COHORT}: samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
    m = np.array([s.split('|', 1)[0] == SP for s in sc])
    if m.any():
        rows.append(ch.loc[m, names].to_numpy(dtype=np.float32))
D = np.concatenate(rows) if rows else np.empty((0, len(names)))
log(f'read species {SP}: {D.shape[0]} sites ({time.time()-t0:.0f}s)')
M = ~np.isnan(D)
nc = M[:, y == 1].sum(1); nk = M[:, y == 0].sum(1)
sel = np.where((nc >= MINN) & (nk >= MINN))[0]
rng = np.random.default_rng(20261222)
if len(sel) > MAXSITES:
    sel = rng.choice(sel, MAXSITES, replace=False)
Ds = np.nan_to_num(D[sel]); Ms = M[sel].astype(np.float32)
nsites = Ds.shape[0]
log(f'sites eligible selected={nsites}')

def Tstat(Ds, Ms, Y):
    NC = Ms @ Y; SC = Ds @ Y
    N0 = Ms.sum(1, keepdims=True); S0 = Ds.sum(1, keepdims=True)
    NC0 = N0 - NC; SC0 = S0 - SC
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = p1 - p0
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    num = (w * d * d).sum(0); den = w.sum(0)
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)

def nullchunk(Ds, Ms, Y, step=2000):
    out = []
    for a in range(0, Y.shape[1], step):
        out.append(Tstat(Ds, Ms, Y[:, a:a + step]))
    return np.concatenate(out)

yf = y.astype(np.float32)[:, None]
T_before = float(Tstat(Ds, Ms, yf)[0])
Y = np.empty((len(y), NPERM), dtype=np.float32)
for k in range(NPERM):
    p_ = y.copy(); rng.shuffle(p_); Y[:, k] = p_
Tnull = nullchunk(Ds, Ms, Y)
null95 = float(np.quantile(Tnull, 0.95))
log(f'null done: T_before={T_before:.5f} null_p95={null95:.5f} ({time.time()-t0:.0f}s)')
rows_t = []; draws = []
cidx = np.where(y == 1)[0]
for f in FRACS:
    Ts = []; ps = []
    ninj = max(1, int(round(f * nsites)))
    for d in range(NDRAW):
        r = np.random.default_rng(int(round(f * 100000)) * 31 + d + 7)
        inj = r.choice(nsites, ninj, replace=False)
        Dmod = Ds.copy()
        sub = Dmod[np.ix_(inj, cidx)]
        sub[Ms[np.ix_(inj, cidx)] > 0] = 2.0
        Dmod[np.ix_(inj, cidx)] = sub
        T_inj = float(Tstat(Dmod, Ms, yf)[0])
        p_inj = (1 + int((Tnull >= T_inj).sum())) / (1 + NPERM)
        Ts.append(T_inj); ps.append(p_inj)
        draws.append(dict(cohort=COHORT, species=SP, frac_injected=f, draw=d, n_sites_injected=ninj,
                          T_injected=T_inj, delta_f=np.sqrt(T_inj), perm_p=p_inj))
    Ts = np.array(Ts); ps = np.array(ps)
    rows_t.append(dict(cohort=COHORT, species=SP, frac_injected=f, n_sites_injected=ninj, draws=NDRAW,
                       T_median=round(float(np.median(Ts)), 6),
                       delta_f_median=round(float(np.sqrt(np.median(Ts))), 4),
                       detection_frac_p05=round(float((ps < 0.05).mean()), 2),
                       detection_frac_p01=round(float((ps < 0.01).mean()), 2),
                       detection_frac_p001=round(float((ps < 0.001).mean()), 2),
                       min_p=float(ps.min())))
    log(f'{COHORT} frac={f} sites={ninj} Tmed={np.median(Ts):.5f} det05={rows_t[-1]["detection_frac_p05"]} det001={rows_t[-1]["detection_frac_p001"]}')

pd.DataFrame(rows_t).to_csv(PREF + '_titration.tsv', sep='\t', index=False)
pd.DataFrame(draws).to_csv(PREF + '_draws.tsv', sep='\t', index=False)
json.dump(dict(cohort=COHORT, species=SP, nperm=NPERM, draws=NDRAW, sites_used=nsites,
               samples=int(len(y)), cases=int((y == 1).sum()), ctrls=int((y == 0).sum()),
               T_before=T_before, null_p95_T=null95, null_p95_delta_f=float(np.sqrt(null95)),
               seed=20261222), open(PREF + '.json', 'w'), indent=1)
np.savetxt(PREF + '_nullT.txt.gz', Tnull, fmt='%.6g')
log(f'DONE {COHORT} ({time.time()-t0:.0f}s)')
