#!/usr/bin/env python3
# fst_probe_generic.py — 通用版「丰度匹配 + 种内等位基因频率分化」探针（用于独立队列复制）
# 用法：python3 fst_probe_generic.py <matrix.tsv.gz> <metadata.tsv> <cov.tsv> [NPERM] [OUTPREFIX]
import sys, csv, time
import numpy as np
import pandas as pd

MAT, META, COV = sys.argv[1], sys.argv[2], sys.argv[3]
NPERM = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
PREF = sys.argv[5] if len(sys.argv) > 5 else '/data/pipeline/fst_probe/loomba'
MAXSITES = 4000; MINN = 5; MINPAIRS = 20; MINSITES = 200

def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)

meta = {}
with open(META) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        if row['outcome_binary'] in ('0', '1'):
            meta[row['sample_id']] = int(row['outcome_binary'])
cov = {}
with open(COV) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])
log(f'meta={len(meta)} species_with_cov={len(cov)}')

names = None; y = None
buf = {}
t0 = time.time(); nrow = 0
for ch in pd.read_csv(MAT, sep='\t', chunksize=150000, na_values=['NA'],
                      dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if names is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
        log(f'samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
    arr = ch[names].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in cov:
            m = inv == i
            if s not in buf: buf[s] = [[], []]
            buf[s][0].append(sitecol[m]); buf[s][1].append(arr[m])
log(f'read {nrow} sites in {time.time()-t0:.0f}s, species buffered={len(buf)}')

rng = np.random.default_rng(9090)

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

rows = []
for s, (sl, al) in buf.items():
    D = np.concatenate(al); M = ~np.isnan(D)
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < 60: continue
    lc = np.log10(np.where(okc, cs, np.nan))
    cal = 0.25 * np.nanstd(lc)
    ci = np.where((y == 1) & okc)[0]; ki = np.where((y == 0) & okc)[0]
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
    if len(pairs) < MINPAIRS: continue
    midx = np.array([x for p in pairs for x in p]); ym = y[midx]
    Dm = D[:, midx]; Mm = M[:, midx]
    nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < MINSITES: continue
    if len(sel) > MAXSITES: sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
    Tobs = float(Tstat(Ds, Ms, ym.astype(np.float32)[:, None])[0])
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tn = Tstat(Ds, Ms, Y)
    pv = float((1 + (Tn >= Tobs).sum()) / (1 + NPERM))
    rows.append((s, len(pairs), len(sel), Tobs, pv))
    log(f'{s}: 匹配{len(pairs)}对 n={len(sel)} T={Tobs:.4f} p={pv:.4f}')

with open(f'{PREF}_summary.tsv', 'w') as f:
    f.write('species\tmatched_pairs\tsites_used\tT_obs\tperm_p\n')
    for r in sorted(rows, key=lambda x: x[4]):
        f.write('\t'.join(f'{v:.6f}' if isinstance(v, float) else str(v) for v in r) + '\n')
log(f'DONE {len(rows)} species')
