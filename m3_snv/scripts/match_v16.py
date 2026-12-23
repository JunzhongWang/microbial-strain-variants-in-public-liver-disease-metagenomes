#!/usr/bin/env python3
"""match_v16.py — matching-scheme sensitivity for canonical species per cohort.

Alternative matchings (within the same species-level pipeline):
  ratio12 : 1 case : 2 controls, caliper 0.25 SD of log10(mean_cov)
  ratio13 : 1 case : 3 controls, caliper 0.25 SD
  cal10   : 1:1, caliper 0.10 SD
  cal50   : 1:1, caliper 0.50 SD

Each config: matched pairs, eligible sites (>=5 carriers per group), up to
MAXSITES sites, T_obs and 20,000 label permutations, signed delta.

Usage:
  match_v16.py COHORT MAT META COV SPECIES_LIST OUTPREFIX [NPERM] [NPROC]
Output: <OUTPREFIX>_matchsens.tsv
"""
import sys, csv, os, time
import numpy as np
import pandas as pd
import multiprocessing as mp

COHORT = sys.argv[1]
MAT, META, COV, SPEC, PREF = sys.argv[2:7]
NPERM = int(sys.argv[7]) if len(sys.argv) > 7 else 20000
NPROC = int(sys.argv[8]) if len(sys.argv) > 8 else 8
os.makedirs(os.path.dirname(PREF), exist_ok=True)
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

MAXSITES = 4000; MINN = 5
CAN_PAIRS = 30 if COHORT == 'qin' else 20
MIN_OKCOV = 100 if COHORT == 'qin' else 60
NBON = {'qin': 27, 'loomba': 69, 'epos': 203}[COHORT]
ALPHA_BON = 0.05 / NBON
CONFIGS = [
    ('ratio12', 2, 0.25),
    ('ratio13', 3, 0.25),
    ('cal10', 1, 0.10),
    ('cal50', 1, 0.50),
]

meta = {}
with open(META) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r.get('outcome_binary') in ('0', '1'):
            meta[r.get('run_id') or r.get('sample_id')] = int(r['outcome_binary'])
cov = {}
with open(COV) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(r['species'], {})[r['sample']] = float(r['mean_cov'])
target = [l.strip() for l in open(SPEC) if l.strip()]
log(f'{COHORT}: meta={len(meta)} cov_species={len(cov)} target={len(target)} NPERM={NPERM} NPROC={NPROC}')

buf = {s: [[], []] for s in target}
names = None; y = None; hdr = False
nrow = 0; t0 = time.time()
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if not hdr:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]; y = yv[keep]; hdr = True
        log(f'{COHORT}: samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
    arr = ch[names].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1, expand=True)[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(arr[m])
    if nrow % 2000000 < 100000:
        log(f'read {nrow} rows buffered={sum(1 for v in buf.values() if v[0])} ({time.time()-t0:.0f}s)')
log(f'matrix read: {nrow} rows ({time.time()-t0:.0f}s)')
data = {}
for s in target:
    if buf[s][0]:
        data[s] = np.concatenate(buf[s][0])
buf = None
log(f'buffered species with rows: {len(data)}')


def match_k(lc, yy, okc, k, cal_sd):
    cal = cal_sd * np.nanstd(lc)
    ci = np.where((yy == 1) & okc)[0]; ki = np.where((yy == 0) & okc)[0]
    ci = ci[np.argsort(lc[ci])]; ki = ki[np.argsort(lc[ki])]
    used = np.zeros(len(yy), dtype=bool); lck = lc[ki]
    pairs = []
    for i in ci:
        avail = ki[~used[ki]]
        if len(avail) < k:
            continue
        dd = np.abs(lc[avail] - lc[i])
        order = np.argsort(dd)[:k]
        sel = avail[order]
        if np.all(dd[order] <= cal):
            used[sel] = True
            pairs.append((i, sel))
    return pairs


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


def null_T(Ds, Ms, Y, step=1500):
    out = []
    Yf = Y.astype(np.float32, copy=False)
    for a in range(0, Y.shape[1], step):
        out.append(Tstat(Ds, Ms, Yf[:, a:a + step]))
    return np.concatenate(out)


def signed_delta_one(Ds, Ms, ym):
    Mc = Ms[:, ym == 1]; Mk = Ms[:, ym == 0]
    Dc = Ds[:, ym == 1]; Dk = Ds[:, ym == 0]
    NC = Mc.sum(1); SC = (Dc * Mc).sum(1)
    NC0 = Mk.sum(1); SC0 = (Dk * Mk).sum(1)
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    return float((w * (p1 - p0)).sum() / max(w.sum(), 1e-12))


def work(s):
    try:
        D = data[s]
        M = ~np.isnan(D)
        cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
        okc = ~np.isnan(cs) & (cs > 0)
        if okc.sum() < MIN_OKCOV:
            return [dict(cohort=COHORT, species=s, config='gate', note='okcov')]
        lc = np.log10(np.where(okc, cs, np.nan))
        rows = []
        seed = 880000 + (int(s) % 100000)
        for ci, (cfg, k, cal) in enumerate(CONFIGS):
            pairs = match_k(lc, y, okc, k, cal)
            P = len(pairs)
            if P < CAN_PAIRS:
                rows.append(dict(cohort=COHORT, species=s, config=cfg, k=k, caliper_sd=cal,
                                 pairs_matched=P, matched_samples=0, eligible_sites=0, sites_used=0,
                                 T_obs=np.nan, perm_p=np.nan, delta=np.nan))
                continue
            midx = np.array([int(x) for p in pairs for x in ([p[0]] + list(p[1]))])
            ym = y[midx]
            Dm = D[:, midx]; Mm = M[:, midx]
            nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
            elig = (nc >= MINN) & (nk >= MINN)
            sel = np.where(elig)[0]
            ne = int(len(sel))
            if ne < 1:
                rows.append(dict(cohort=COHORT, species=s, config=cfg, k=k, caliper_sd=cal,
                                 pairs_matched=P, matched_samples=len(ym), eligible_sites=0,
                                 sites_used=0, T_obs=np.nan, perm_p=np.nan, delta=np.nan))
                continue
            rng = np.random.default_rng(seed + 10 + ci)
            if ne > MAXSITES:
                sel = np.sort(rng.choice(sel, MAXSITES, replace=False))
            Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
            T_obs = float(Tstat(Ds, Ms, ym.astype(np.float32)[:, None])[0])
            delta = signed_delta_one(Ds, Ms, ym)
            Y = np.empty((len(ym), NPERM), dtype=np.float32)
            for t in range(NPERM):
                p_ = ym.copy(); rng.shuffle(p_); Y[:, t] = p_
            Tn = null_T(Ds, Ms, Y)
            pv = float((1 + int((Tn >= T_obs).sum())) / (1 + NPERM))
            rows.append(dict(cohort=COHORT, species=s, config=cfg, k=k, caliper_sd=cal,
                             pairs_matched=P, matched_samples=len(ym), eligible_sites=ne,
                             sites_used=int(len(sel)), T_obs=round(T_obs, 6),
                             perm_p=round(pv, 6), delta=round(delta, 6)))
        return rows
    except Exception as e:
        return [dict(cohort=COHORT, species=s, config='ERR', note=repr(e)[:300])]


pool_targets = [s for s in target if s in data]
if NPROC > 1:
    pool = mp.get_context('fork').Pool(NPROC)
    it = pool.imap_unordered(work, pool_targets, chunksize=1)
else:
    pool = None
    it = (work(s) for s in pool_targets)

rows = []
t1 = time.time()
for i, r in enumerate(it):
    if isinstance(r, dict):
        rows.append(r)
    else:
        rows.extend(r)
    if (i + 1) % 5 == 0:
        log(f'{i+1}/{len(pool_targets)} species done ({time.time()-t1:.0f}s) last={pool_targets[i]}')
if pool is not None:
    pool.close(); pool.join()
df = pd.DataFrame(rows)
df.to_csv(PREF + '_matchsens.tsv', sep='\t', index=False)
log(f'DONE rows={len(df)} ({time.time()-t1:.0f}s)')
