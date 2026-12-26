#!/usr/bin/env python3
"""d80_mc.py — semi-synthetic Monte Carlo check of the analytic 80%-power
boundary delta80 = sqrt(q_{1-alpha_Bon}(T_null) - q_{0.20}(T_null)).

delta80 is obtained by inverting the permutation null of the species statistic
T = sum_s w_s d_s^2 / sum_s w_s (d_s = p_case - p_ctrl at site s) under the
assumption that a coherent, uniform shift delta adds delta^2 to T, i.e.
T_alt ~ delta^2 + T_null.  This ignores the cross-term 2*delta*M with
M = sum_s w_s d_s / sum_s w_s, the signed (null-fluctuation) mean difference.

The check here keeps the empirical null distribution of the real data: for
each species we draw 2,000 label permutations on its own matched-pair site set
(same 4,000-site cap and eligibility rule as the probe), giving (T_k, M_k)
pairs, and form the alternative statistic exactly as
    T_alt(k) = T_k + 2*delta*M_k + delta^2
for delta = m * delta80.  Because T_k and M_k come from the observed genotype
matrix, the overdispersion and site heterozygosity of the data are preserved.
The rejection rate P(T_alt >= qbon) is reported over the grid m.

Usage:
  python3 d80_mc.py <COHORT> <MAT> <META> <COV> <SPECIES_TSV> <OUT_TSV> [NPERM]
"""
import csv
import sys
import time
import numpy as np
import pandas as pd

COHORT, MAT, META, COV, SPEC, OUT = sys.argv[1:7]
NPERM = int(sys.argv[7]) if len(sys.argv) > 7 else 2000
MINN = 5
MIN_OKCOV = 60
MAXSITES = 4000
GRID = [0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0]

t0 = time.time()
def log(m):
    print(f'[{time.strftime("%H:%M:%S")}] {COHORT}: {m}', flush=True)

sp_tab = pd.read_csv(SPEC, sep='\t', dtype={'species': str})
sp_tab = sp_tab[(sp_tab['canonical'] == 1) & (sp_tab['d80'] > 0)].copy()
d80_of = dict(zip(sp_tab['species'], sp_tab['d80']))
qbon_of = dict(zip(sp_tab['species'], sp_tab['qbon']))
want = set(sp_tab['species'])
log(f'canonical species with d80>0: {len(want)}')

meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    iid = hdr.index('run_id') if 'run_id' in hdr else hdr.index('sample_id')
    iy = hdr.index('outcome_binary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(iid, iy) and p[iy] in ('0', '1'):
            meta[p[iid]] = int(p[iy])

cov = {}
with open(COV) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        if row['species'] in want:
            cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])

def match_pairs(cs, yy):
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < MIN_OKCOV:
        return None
    lc = np.log10(np.where(okc, cs, np.nan))
    cal = 0.25 * np.nanstd(lc)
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

names = None; y = None
buf = {}
buf_order = []
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'],
                      dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if names is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
    arr = ch[names].to_numpy(dtype=np.float32)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    for s in np.unique(sp):
        if s in want and s in cov:
            if s not in buf:
                buf[s] = []; buf_order.append(s)
            buf[s].append(arr[sp == s])
log(f'read done: buffered {len(buf)} species ({time.time()-t0:.0f}s)')

rng = np.random.default_rng(9090)
rows = []
for s in buf_order:
    D = np.concatenate(buf[s]); buf[s] = None
    M = ~np.isnan(D)
    Ds = np.nan_to_num(D)
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    pairs = match_pairs(cs, y)
    if pairs is None or len(pairs) < 20:
        continue
    midx = np.array([x for p in pairs for x in p])
    ym = y[midx]
    Dm = Ds[:, midx]; Mm = M[:, midx].astype(np.float32)
    nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < 200:
        continue
    if len(sel) > MAXSITES:
        sel = rng.choice(sel, MAXSITES, replace=False)
    Dm = Dm[sel]; Mm = Mm[sel]
    ns = Dm.shape[0]
    d80 = float(d80_of[s]); qbon = float(qbon_of[s])
    # permutation draws of (T_k, M_k)
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    N1 = Mm.sum(1, keepdims=True); S1 = Dm.sum(1, keepdims=True)
    Tk = np.empty(NPERM); Mk = np.empty(NPERM)
    step = 500
    for a in range(0, NPERM, step):
        Yc = Y[:, a:a + step]
        NC = Mm @ Yc; SC = Dm @ Yc
        NC0 = N1 - NC; SC0 = S1 - SC
        ok = (NC >= MINN) & (NC0 >= MINN)
        p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
        p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
        d = p1 - p0
        w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
        den = w.sum(0)
        Tk[a:a + step] = np.divide((w * d * d).sum(0), den, out=np.zeros_like(den), where=den > 0)
        Mk[a:a + step] = np.divide((w * d).sum(0), den, out=np.zeros_like(den), where=den > 0)
    # MC-calibrated boundary: per null draw k the shift delta_k at which draw k
    # first exceeds qbon solves delta^2 + 2 M_k delta + T_k - qbon = 0
    rk = np.where(Tk >= qbon, 0.0,
                  -Mk + np.sqrt(np.maximum(Mk * Mk + qbon - Tk, 0.0)))
    d_mc50, d_mc80, d_mc95 = np.quantile(rk, [0.50, 0.80, 0.95])
    for m in GRID:
        delta = m * d80
        Talt = Tk + 2.0 * delta * Mk + delta * delta
        rows.append(dict(cohort=COHORT, species=s, grid_m=m, delta=round(delta, 5),
                         nperm=NPERM, reject_rate=round(float((Talt >= qbon).mean()), 4),
                         d80=round(d80, 5), d80_mc=round(float(d_mc80), 5),
                         d50_mc=round(float(d_mc50), 5), d95_mc=round(float(d_mc95), 5),
                         ratio_mc=round(float(d_mc80 / d80), 4),
                         Mk_sd=round(float(Mk.std()), 5),
                         Tk_sd=round(float(Tk.std()), 6),
                         qbon=round(qbon, 6), n_sites=ns, pairs=len(pairs)))
    rr = [r['reject_rate'] for r in rows[-len(GRID):]]
    log(f'{s}: pairs={len(pairs)} sites={ns} d80={d80:.4f} d80_mc={d_mc80:.4f} '
        f'ratio={d_mc80/d80:.3f} ' + ' '.join(f'{g}:{v:.2f}' for g, v in zip(GRID, rr)))

out = pd.DataFrame(rows)
out.to_csv(OUT, sep='\t', index=False)
piv = out.pivot_table(index='species', columns='grid_m', values='reject_rate')
log(f'DONE species={len(piv)} rows={len(out)} ({time.time()-t0:.0f}s)')
rr = out[out.grid_m == 0].set_index('species')
if len(rr):
    log(f'  d80_mc/d80: median={rr.ratio_mc.median():.3f} q25={rr.ratio_mc.quantile(.25):.3f} '
        f'q75={rr.ratio_mc.quantile(.75):.3f} min={rr.ratio_mc.min():.3f} max={rr.ratio_mc.max():.3f} '
        f'frac>1={(rr.ratio_mc>1).mean():.2f}')
for m in GRID:
    if m in piv.columns:
        v = piv[m]
        log(f'  m={m}: n={v.notna().sum()} median={v.median():.3f} mean={v.mean():.3f} '
            f'q25={v.quantile(.25):.3f} q75={v.quantile(.75):.3f} '
            f'frac>=0.7={(v>=0.7).mean():.2f}')
