#!/usr/bin/env python3
"""cov_gate_sensitivity.py — Qin species-level matched-pair permutation test under
stricter species-coverage gates (>=5x and >=10x).

Design (mirrors scripts/v4/probe_canon_bse2000.py):
  baseline   : all carriers (sample species mean_cov > 0), 1:1 matched on log10 mean_cov
  >=5x, >=10x: sample pool restricted to species mean_cov >= gate, then 1:1 matched
               within the restricted pool (same caliper 0.25 SD of log10 coverage)
  per gate   : sites with >=5 genotyped calls per group; up to 4,000 sites (random draw);
               T = weighted mean squared case-control difference; 20,000 label permutations
Also records intermediate-dosage (0.2 < d < 0.8) call fraction by coverage bin as an
error-rate proxy at the single-species level.

Outputs (OUT = results/v18_20261224/cov_gate):
  cov_gate_species.tsv   per species x gate (baseline, 5x, 10x)
  cov_gate_het.tsv       intermediate-dosage call fraction by coverage bin
  cov_gate_log.txt
"""
import csv, os, time, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MAT = f'{ROOT}/results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv'
COV = f'{ROOT}/results/v17_primary/qin_cov_primary.tsv'
META = f'{ROOT}/metadata/qin_samplesheet.tsv'
OUT = f'{ROOT}/results/v18_20261224/cov_gate'
os.makedirs(OUT, exist_ok=True)

MINN = 5
MAXSITES = 4000
RELAX_PAIRS = 20
RELAX_SITES = 200
NPERM = 20000
NBON = 31
ALPHA_BON = 0.05 / NBON
GATES = [5.0, 10.0]

LOG = open(f'{OUT}/cov_gate_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

t0 = time.time()
meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    iid = hdr.index('run_id') if 'run_id' in hdr else hdr.index('sample_id')
    iy = hdr.index('outcome_binary')
    ip = hdr.index('primary') if 'primary' in hdr else None
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(iid, iy) and p[iy] in ('0', '1'):
            if ip is not None and p[ip] != 'yes':
                continue
            meta[p[iid]] = int(p[iy])
log(f'meta primary: {len(meta)} cases={sum(meta.values())}')

cov = {}
with open(COV) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])

# ---- read matrix, buffer species (order of first appearance) ----
names = None; y = None
buf_order = []; buf = {}
nrow = 0
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'],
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
            if s not in buf:
                buf[s] = []; buf_order.append(s)
            buf[s].append(arr[m])
log(f'read done: {nrow} sites species={len(buf_order)}')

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
    out = []
    for a in range(0, Y.shape[1], step):
        out.append(Tstat(Ds, Ms, Y[:, a:a + step]))
    return np.concatenate(out)

def match_pairs(cs, yy):
    """1:1 greedy match on log10 species coverage; cs NaN / <=0 excluded."""
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < 60:
        return None
    lc = np.log10(np.where(okc, cs, np.nan))
    cal = 0.25 * np.nanstd(lc)
    ci = np.where((yy == 1) & okc)[0]; ki = np.where((yy == 0) & okc)[0]
    if len(ci) == 0 or len(ki) == 0:
        return []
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

def run_test(D, pairs, seed, nperm=NPERM):
    if pairs is None or len(pairs) < 5:
        return None
    midx = np.array([x for p in pairs for x in p])
    ym = y[midx]
    M = ~np.isnan(D)
    nc = M[:, midx][:, ym == 1].sum(1); nk = M[:, midx][:, ym == 0].sum(1)
    elig = int(((nc >= MINN) & (nk >= MINN)).sum())
    if elig < RELAX_SITES:
        return dict(pairs=len(pairs), eligible_sites=elig, sites_used=0,
                    T_obs=float('nan'), perm_p=float('nan'), status='too_few_sites')
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    rng = np.random.default_rng(seed)
    if len(sel) > MAXSITES:
        sel = rng.choice(sel, MAXSITES, replace=False)
    Dm = D[:, midx]
    Ds = np.nan_to_num(Dm[sel]); Ms = (~np.isnan(Dm[sel])).astype(np.float32)
    yf = ym.astype(np.float32)[:, None]
    T_obs = float(Tstat(Ds, Ms, yf)[0])
    Y = np.empty((len(ym), nperm), dtype=np.float32)
    for k in range(nperm):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tnull = null_T(Ds, Ms, Y)
    pv = float((1 + int((Tnull >= T_obs).sum())) / (1 + nperm))
    return dict(pairs=len(pairs), eligible_sites=elig, sites_used=int(Ds.shape[0]),
                T_obs=round(T_obs, 6), perm_p=round(pv, 6), status='ok')

# ---- baseline reproduction (canonical rng stream; do not alter) ----
rows = []
rng0 = np.random.default_rng(9090)
base = {}
for si, s in enumerate(buf_order):
    D = np.concatenate(buf[s])
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    pairs = match_pairs(cs, y)
    if pairs is None or len(pairs) < RELAX_PAIRS:
        continue
    midx = np.array([x for p in pairs for x in p])
    ym = y[midx]
    M = ~np.isnan(D[:, midx])
    nc = M[:, ym == 1].sum(1); nk = M[:, ym == 0].sum(1)
    elig = int(((nc >= MINN) & (nk >= MINN)).sum())
    if elig < RELAX_SITES:
        continue
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) > MAXSITES:
        sel = rng0.choice(sel, MAXSITES, replace=False)
    Dm = D[:, midx]
    Ds = np.nan_to_num(Dm[sel]); Ms = (~np.isnan(Dm[sel])).astype(np.float32)
    yf = ym.astype(np.float32)[:, None]
    T_obs = float(Tstat(Ds, Ms, yf)[0])
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng0.shuffle(p_); Y[:, k] = p_
    Tnull = null_T(Ds, Ms, Y)
    pv = float((1 + int((Tnull >= T_obs).sum())) / (1 + NPERM))
    base[s] = dict(pairs=len(pairs), T_obs=round(T_obs, 6), perm_p=round(pv, 6))
    rows.append(dict(species=s, gate='all', pairs=len(pairs), eligible_sites=elig,
                     sites_used=int(Ds.shape[0]), T_obs=round(T_obs, 6),
                     perm_p=round(pv, 6), status='ok'))
    log(f'baseline {s}: pairs={len(pairs)} elig={elig} T={T_obs:.5f} p={pv:.4g} ({time.time()-t0:.0f}s)')

log(f'baseline done {len(base)} species ({time.time()-t0:.0f}s)')
json.dump(base, open(f'{OUT}/cov_gate_baseline.json', 'w'), indent=1)

# ---- coverage-gated runs (fresh rng per species x gate) ----
for s in buf_order:
    D = np.concatenate(buf[s])
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    for g in GATES:
        csg = np.where(cs >= g, cs, np.nan)
        pairs = match_pairs(csg, y)
        if pairs is None or len(pairs) < 5:
            rows.append(dict(species=s, gate=f'ge{int(g)}x', pairs=0 if pairs is None else len(pairs),
                             eligible_sites=0, sites_used=0, T_obs=float('nan'),
                             perm_p=float('nan'), status='too_few_pairs'))
            log(f'{s} ge{g:g}x: pairs={0 if pairs is None else len(pairs)} skipped')
            continue
        res = run_test(D, pairs, seed=771000 + int(s) * 10 + int(g))
        rows.append(dict(species=s, gate=f'ge{int(g)}x', **res))
        log(f'{s} ge{g:g}x: pairs={res["pairs"]} elig={res["eligible_sites"]} T={res["T_obs"]} p={res["perm_p"]} {res["status"]} ({time.time()-t0:.0f}s)')

df = pd.DataFrame(rows)
df.to_csv(f'{OUT}/cov_gate_species.tsv', sep='\t', index=False)
log(f'gated runs done rows={len(df)} ({time.time()-t0:.0f}s)')

# ---- intermediate-dosage (0.2 < d < 0.8) call fraction by coverage bin ----
het_rows = []
for s in ['102438', '102057']:
    if s not in buf:
        continue
    D = np.concatenate(buf[s])
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    M = ~np.isnan(D)
    for lo, hi, tag in [(0, 5, '<5x'), (5, 10, '5-10x'), (10, 1e9, '>=10x')]:
        sel = (cs >= lo) & (cs < hi)
        if sel.sum() == 0:
            continue
        Ds = D[:, sel]; Ms = M[:, sel]
        called = Ms.sum()
        if called == 0:
            continue
        het = ((Ds > 0.2) & (Ds < 0.8) & Ms).sum()
        het_rows.append(dict(species=s, cov_bin=tag, samples=int(sel.sum()),
                             called_calls=int(called), intermediate_calls=int(het),
                             intermediate_frac=round(float(het / called), 5)))
        log(f'het {s} {tag}: samples={sel.sum()} called={called} intermediate_frac={het/called:.4f}')
pd.DataFrame(het_rows).to_csv(f'{OUT}/cov_gate_het.tsv', sep='\t', index=False)
log('ALL DONE')
