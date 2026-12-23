#!/usr/bin/env python3
"""plan_v16_dense.py — dense sample-size planning curve for species 102438.

For one cohort: subsample matched pairs at 10-11 fractions, 5 replicates each
(1 replicate at 100%), recompute T-null (20,000 label permutations), and record
pairs, eligible sites, q20, qbon, delta80.

Usage: plan_v16_dense.py COHORT MAT META COV OUTPREFIX [NPERM]
"""
import sys, csv, os, time
import numpy as np
import pandas as pd

COHORT = sys.argv[1]
MAT, META, COV, PREF = sys.argv[2:6]
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 20000
os.makedirs(os.path.dirname(PREF), exist_ok=True)
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

TARGET = '102438'
MAXSITES = 4000; MINN = 5; MIN_OKCOV = 60
NBON = {'qin': 27, 'loomba': 69, 'epos': 203}[COHORT]
ALPHA_BON = 0.05 / NBON
FRACS = {
    'qin':    [1.0, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20, 0.10],
    'loomba': [1.0, 0.85, 0.75, 0.65, 0.55, 0.45, 0.38],
    'epos':   [1.0, 0.90, 0.80, 0.70, 0.60, 0.50, 0.40, 0.30, 0.20, 0.12],
}[COHORT]
NREP = 5
OFF = {'qin': 6000000, 'loomba': 7000000, 'epos': 8000000}[COHORT]

meta = {}
with open(META) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r.get('outcome_binary') in ('0', '1'):
            meta[r.get('run_id') or r.get('sample_id')] = int(r['outcome_binary'])
cov = {}
with open(COV) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(r['species'], {})[r['sample']] = float(r['mean_cov'])

rows = []; names = None; y = None; hdr = False
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    cols = [c for c in ch.columns if c != 'site']
    if not hdr:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]; y = yv[keep]; hdr = True
    sp = ch['site'].str.split('|', n=1).str[0].to_numpy()
    m = sp == TARGET
    if m.any():
        rows.append(ch.loc[m, names].to_numpy(np.float32))
log(f'{COHORT}: target rows {sum(len(r) for r in rows)}, samples {len(names)}')
D = np.concatenate(rows); M = ~np.isnan(D)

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

cs = np.array([cov.get(TARGET, {}).get(nm, np.nan) for nm in names])
okc = ~np.isnan(cs) & (cs > 0)
lc = np.log10(np.where(okc, cs, np.nan))
cal = 0.25 * np.nanstd(lc)
cases = np.where((y == 1) & okc)[0]; ctrls = np.where((y == 0) & okc)[0]
cases = cases[np.argsort(lc[cases])]; ctrls = ctrls[np.argsort(lc[ctrls])]
used = set(); pairs = []
for i in cases:
    best = None; bd = 1e18
    for j in ctrls:
        if j in used: continue
        dd = abs(lc[i] - lc[j])
        if dd < bd: bd = dd; best = j
    if best is not None and bd <= cal:
        used.add(best); pairs.append((i, best))
P = len(pairs)
log(f'{COHORT}: matched pairs {P}')

out = []
for frac in FRACS:
    reps = 1 if frac >= 1.0 else NREP
    for rep in range(reps):
        rng = np.random.default_rng(OFF + int(round(frac * 1000)) * 10 + rep)
        k = P if frac >= 1.0 else max(6, int(round(P * frac)))
        if k < P:
            idx = np.sort(rng.choice(P, k, replace=False))
        else:
            idx = np.arange(P)
        pp = [pairs[t] for t in idx]
        midx = np.array([x for p in pp for x in p]); ym = y[midx]
        Dm = D[:, midx]; Mm = M[:, midx]
        nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
        elig = (nc >= MINN) & (nk >= MINN)
        sel = np.where(elig)[0]
        ne = int(len(sel))
        if ne < 50:
            out.append(dict(cohort=COHORT, frac=frac, rep=rep, pairs=k, eligible_sites=ne,
                            sites_used=0, d80=np.nan, q20=np.nan, qbon=np.nan))
            log(f'{COHORT} frac={frac} rep={rep} pairs={k} elig={ne} SKIP')
            continue
        if ne > MAXSITES:
            sel = np.sort(rng.choice(sel, MAXSITES, replace=False))
        Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
        Y = np.empty((len(ym), NPERM), dtype=np.float32)
        for t in range(NPERM):
            p_ = ym.copy(); rng.shuffle(p_); Y[:, t] = p_
        Tn = null_T(Ds, Ms, Y)
        q20 = float(np.quantile(Tn, 0.20)); qbon = float(np.quantile(Tn, 1 - ALPHA_BON))
        d80 = float(np.sqrt(max(qbon - q20, 0.0)))
        out.append(dict(cohort=COHORT, frac=frac, rep=rep, pairs=k, eligible_sites=ne,
                        sites_used=int(len(sel)), q20=round(q20, 6), qbon=round(qbon, 6), d80=round(d80, 5)))
        log(f'{COHORT} frac={frac} rep={rep} pairs={k} elig={ne} d80={d80:.4f}')

pd.DataFrame(out).to_csv(PREF + '_plan.tsv', sep='\t', index=False)
log('DONE')
