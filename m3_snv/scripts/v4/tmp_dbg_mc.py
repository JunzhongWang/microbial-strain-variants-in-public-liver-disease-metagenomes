import numpy as np, pandas as pd, csv, sys

s = sys.argv[1] if len(sys.argv) > 1 else '100022'
MAT = 'results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv'
META = 'results/v3_20261223/inputs/qin_meta_primary.tsv'
COV = 'results/v3_20261223/inputs/qin_cov_primary.tsv'
meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    iid = hdr.index('run_id'); iy = hdr.index('outcome_binary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(iid, iy) and p[iy] in ('0', '1'):
            meta[p[iid]] = int(p[iy])
cov = {}
with open(COV) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])
chunks = []
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sc = ch['site'].to_numpy(); sp = pd.Series(sc).str.split('|', n=1).str[0].to_numpy()
    m = sp == s
    if m.any():
        chunks.append(ch[m])
d = pd.concat(chunks); print(d.shape)
cols = [c for c in d.columns if c != 'site']
y = np.array([meta.get(c, -1) for c in cols]); keep = y >= 0
names = [c for c, k in zip(cols, keep) if k]; y = y[keep]
arr = d[names].to_numpy(dtype=np.float32)
print('samples', len(names), 'cases', (y == 1).sum())
cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
okc = ~np.isnan(cs) & (cs > 0); lc = np.log10(np.where(okc, cs, np.nan)); cal = 0.25 * np.nanstd(lc)
ci = np.where((y == 1) & okc)[0]; ki = np.where((y == 0) & okc)[0]
ci = ci[np.argsort(lc[ci])]; ki = ki[np.argsort(lc[ki])]
used = set(); pairs = []
for i in ci:
    best = None; bd = 1e18
    for j in ki:
        if j in used:
            continue
        dd = abs(lc[i] - lc[j])
        if dd < bd:
            bd = dd; best = j
    if best is not None and bd <= cal:
        used.add(best); pairs.append((i, best))
print('pairs', len(pairs))
midx = np.array([x for p in pairs for x in p]); ym = y[midx]
Mm = ~np.isnan(arr[:, midx]); nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
sel = np.where((nc >= 5) & (nk >= 5))[0]; print('elig', len(sel))
Dm = arr[:, midx][sel]
p0 = np.nan_to_num(Dm[:, ym == 0]).sum(1) / (2 * nk[sel]); p1obs = np.nan_to_num(Dm[:, ym == 1]).sum(1) / (2 * nc[sel])
w = 2.0 * nc[sel] * nk[sel] / (nc[sel] + nk[sel]); ws = w / w.sum()
print('p0 min/max', p0.min(), p0.max(), 'p1obs', p1obs.min(), p1obs.max())
Tobs = (ws * (p1obs - p0) ** 2).sum(); print('Tobs', Tobs)
rng = np.random.default_rng(1); Ts = []
for k in range(2000):
    yp = rng.permutation(ym)
    a = np.nan_to_num(Dm[:, yp == 1]).sum(1) / (2 * nc[sel]); b = np.nan_to_num(Dm[:, yp == 0]).sum(1) / (2 * nk[sel])
    Ts.append((ws * (a - b) ** 2).sum())
Ts = np.array(Ts); print('perm T mean sd q99.99', Ts.mean(), Ts.std(), np.quantile(Ts, 0.9998))
NREP = 500
K1 = rng.binomial(2 * nc[sel].astype(np.int64)[:, None], p0[:, None], size=(len(sel), NREP))
K0 = rng.binomial(2 * nk[sel].astype(np.int64)[:, None], p0[:, None], size=(len(sel), NREP))
dd = K1 / (2.0 * nc[sel])[:, None] - K0 / (2.0 * nk[sel])[:, None]
Tmc = (ws[:, None] * dd * dd).sum(0)
print('MC T mean sd q99.98', Tmc.mean(), Tmc.std(), np.quantile(Tmc, 0.9998))
print('n sites', len(sel), 'w range', float(w.min()), float(w.max()), 'ws sum', ws.sum())

def Tstat(Ds, Ms, Y):
    NC = Ms @ Y; SC = Ds @ Y
    N1 = Ms.sum(1, keepdims=True); S1 = Ds.sum(1, keepdims=True)
    NC0 = N1 - NC; SC0 = S1 - SC
    ok = (NC >= 5) & (NC0 >= 5)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0v = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = p1 - p0v
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    num = (w * d * d).sum(0); den = w.sum(0)
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)

Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
rng2 = np.random.default_rng(9090)
Y = np.empty((len(ym), 500), dtype=np.float32)
for k in range(500):
    p_ = ym.copy(); rng2.shuffle(p_); Y[:, k] = p_
T2 = Tstat(Ds, Ms, Y)
print('probe-style Tnull mean sd', T2.mean(), T2.std())
