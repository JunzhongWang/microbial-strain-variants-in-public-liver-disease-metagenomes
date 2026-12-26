#!/usr/bin/env python3
"""cov_gate_pairs_filtered.py — Qin species-level permutation test under stricter coverage
gates, implemented as restriction of the canonical matched pairs to pairs whose BOTH members
have species mean coverage >= 5x (or >= 10x). Matching itself is unchanged from baseline.

Outputs results/v18_20261224/cov_gate/cov_gate_pairs_filtered.tsv
"""
import csv, os, time, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MAT = f'{ROOT}/results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv'
COV = f'{ROOT}/results/v17_primary/qin_cov_primary.tsv'
META = f'{ROOT}/metadata/qin_samplesheet.tsv'
OUT = f'{ROOT}/results/v18_20261224/cov_gate'
MINN = 5; MAXSITES = 4000; RELAX_SITES = 200; NPERM = 20000; NBON = 31
GATES = [5.0, 10.0]
LOG = open(f'{OUT}/cov_gate_filtered_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'; print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    iid = hdr.index('run_id'); iy = hdr.index('outcome_binary'); ip = hdr.index('primary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(iid, iy) and p[iy] in ('0', '1') and p[ip] == 'yes':
            meta[p[iid]] = int(p[iy])
cov = {}
with open(COV) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])

names = None; y = None; buf_order = []; buf = {}
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy(); cols = [c for c in ch.columns if c != 'site']
    if names is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8); keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]; y = yv[keep]
    arr = ch[names].to_numpy(dtype=np.float32)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in cov:
            m = inv == i
            if s not in buf:
                buf[s] = []; buf_order.append(s)
            buf[s].append(arr[m])
log(f'loaded samples={len(names)} species={len(buf_order)}')

def Tstat(Ds, Ms, Y):
    NC = Ms @ Y; SC = Ds @ Y
    N1 = Ms.sum(1, keepdims=True); S1 = Ds.sum(1, keepdims=True)
    NC0 = N1 - NC; SC0 = S1 - SC
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = p1 - p0
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    num = (w * d * d).sum(0); den = w.sum(0)
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)

def null_T(Ds, Ms, Y, step=2000):
    return np.concatenate([Tstat(Ds, Ms, Y[:, a:a + step]) for a in range(0, Y.shape[1], step)])

def match_pairs(cs, yy):
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < 60:
        return None
    lc = np.log10(np.where(okc, cs, np.nan)); cal = 0.25 * np.nanstd(lc)
    ci = np.where((yy == 1) & okc)[0]; ki = np.where((yy == 0) & okc)[0]
    ci = ci[np.argsort(lc[ci])]; ki = ki[np.argsort(lc[ki])]
    used = set(); pairs = []
    for i in ci:
        best = None; bd = 1e18
        for j in ki:
            if j in used: continue
            dd = abs(lc[i] - lc[j])
            if dd < bd: bd = dd; best = j
        if best is not None and bd <= cal:
            used.add(best); pairs.append((i, best))
    return pairs

rows = []
for s in buf_order:
    D = np.concatenate(buf[s])
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    pairs = match_pairs(cs, y)
    if pairs is None or len(pairs) < 20:
        continue
    n_case_hi = {g: int(((y == 1) & (cs >= g)).sum()) for g in GATES}
    n_ctl_hi = {g: int(((y == 0) & (cs >= g)).sum()) for g in GATES}
    for g in GATES:
        pp = [p for p in pairs if cs[p[0]] >= g and cs[p[1]] >= g]
        tag = f'ge{int(g)}x_filtered'
        if len(pp) < 5:
            rows.append(dict(species=s, gate=tag, pairs=len(pp), n_case_hi=n_case_hi[g], n_ctl_hi=n_ctl_hi[g],
                             eligible_sites=0, sites_used=0, T_obs=np.nan, perm_p=np.nan, status='too_few_pairs'))
            continue
        midx = np.array([x for p in pp for x in p]); ym = y[midx]
        Dm = D[:, midx]; Mm = ~np.isnan(Dm)
        nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
        elig = int(((nc >= MINN) & (nk >= MINN)).sum())
        if elig < RELAX_SITES:
            rows.append(dict(species=s, gate=tag, pairs=len(pp), n_case_hi=n_case_hi[g], n_ctl_hi=n_ctl_hi[g],
                             eligible_sites=elig, sites_used=0, T_obs=np.nan, perm_p=np.nan, status='too_few_sites'))
            continue
        sel = np.where((nc >= MINN) & (nk >= MINN))[0]
        rng = np.random.default_rng(991000 + int(s) * 10 + int(g))
        if len(sel) > MAXSITES:
            sel = rng.choice(sel, MAXSITES, replace=False)
        Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
        yf = ym.astype(np.float32)[:, None]
        T_obs = float(Tstat(Ds, Ms, yf)[0])
        Y = np.empty((len(ym), NPERM), dtype=np.float32)
        for k in range(NPERM):
            p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
        Tnull = null_T(Ds, Ms, Y)
        pv = float((1 + int((Tnull >= T_obs).sum())) / (1 + NPERM))
        rows.append(dict(species=s, gate=tag, pairs=len(pp), n_case_hi=n_case_hi[g], n_ctl_hi=n_ctl_hi[g],
                         eligible_sites=elig, sites_used=int(Ds.shape[0]),
                         T_obs=round(T_obs, 6), perm_p=round(pv, 6), status='ok'))
        log(f'{s} {tag}: pairs={len(pp)} hi_case={n_case_hi[g]} hi_ctl={n_ctl_hi[g]} T={T_obs:.5f} p={pv:.4g}')

df = pd.DataFrame(rows)
df.to_csv(f'{OUT}/cov_gate_pairs_filtered.tsv', sep='\t', index=False)
log(f'DONE rows={len(df)} tested={int((df.status=="ok").sum())}')
