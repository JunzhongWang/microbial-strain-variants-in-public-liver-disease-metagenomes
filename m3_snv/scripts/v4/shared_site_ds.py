#!/usr/bin/env python3
"""shared_site_ds.py — per-site signed case-control allele-frequency difference
(Delta_s = p_case - p_ctrl) on the matched-pair analysis set of each shared
species, for the three cohorts.

Usage:
  python3 shared_site_ds.py <cohort> <matrix> <meta> <cov> <shared_species.txt> <out.tsv.gz>

The matched-pair construction reproduces extra_probe_canon (MIN_OKCOV=60,
caliper 0.25 SD, 1:1 nearest neighbour on log10 mean coverage).  Sites are
retained when >=5 genotyped samples per group (same as the species-level test).
"""
import csv
import gzip
import sys
import time
import numpy as np
import pandas as pd

COHORT, MAT, META, COV, SHARED, OUT = sys.argv[1:7]
MINN = 5
MIN_OKCOV = 60

t0 = time.time()
def log(m):
    print(f'[{time.strftime("%H:%M:%S")}] {COHORT}: {m}', flush=True)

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
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])

shared = set(x.strip() for x in open(SHARED) if x.strip())
log(f'meta={len(meta)} cov_species={len(cov)} shared={len(shared)}')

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

cols = [c for c in pd.read_csv(MAT, sep='\t', nrows=0).columns if c != 'site']
yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
keep = yv >= 0
names = [c for c, k in zip(cols, keep) if k]
y = yv[keep]
log(f'samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
pair_cols = {}
for s in shared:
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    pairs = match_pairs(cs, y)
    if pairs is None or len(pairs) < 20:
        pair_cols[s] = None
        continue
    mp = np.array([x for p in pairs for x in p])
    ym = y[mp]
    pair_cols[s] = (mp[ym == 1], mp[ym == 0])
log(f'species with >=20 pairs: {sum(1 for v in pair_cols.values() if v is not None)}/{len(shared)}')
universal = sorted(s for s, v in pair_cols.items() if v is not None)
log(f'universal species: {len(universal)}')

# per species accumulators
acc = {s: [] for s in universal}
nrow = 0
for ch in pd.read_csv(MAT, sep='\t', chunksize=200000, na_values=['NA'],
                      dtype={'site': str}, low_memory=False):
    site = ch['site'].to_numpy()
    arr = ch[names].to_numpy(dtype=np.float32)
    sp = pd.Series(site).str.split('|', n=1).str[0].to_numpy()
    for s in universal:
        idx = np.where(sp == s)[0]
        if len(idx) == 0:
            continue
        ci, ki = pair_cols[s]
        sub = arr[np.ix_(idx, ci)]
        m1 = ~np.isnan(sub); n1 = m1.sum(1); sc = np.where(m1, sub, 0.0).sum(1)
        sub0 = arr[np.ix_(idx, ki)]
        m0 = ~np.isnan(sub0); n0 = m0.sum(1); sk = np.where(m0, sub0, 0.0).sum(1)
        ok = (n1 >= MINN) & (n0 >= MINN)
        if ok.any():
            d = sc[ok] / (2.0 * n1[ok]) - sk[ok] / (2.0 * n0[ok])
            acc[s].append(pd.DataFrame({'site': site[idx][ok], 'ds': d.astype(np.float32),
                                        'n_case': n1[ok].astype(np.int16),
                                        'n_ctrl': n0[ok].astype(np.int16)}))
    nrow += len(site)
    if nrow % 2000000 < 200000:
        log(f'read {nrow} sites ({time.time()-t0:.0f}s)')

parts = []
for s in universal:
    if acc[s]:
        d = pd.concat(acc[s], ignore_index=True)
        d.insert(0, 'species', s)
        parts.append(d)
        acc[s] = None
out = pd.concat(parts, ignore_index=True)
out.to_csv(OUT, sep='\t', index=False, compression='gzip')
log(f'DONE rows={len(out)} species={out.species.nunique()} ({time.time()-t0:.0f}s)')
