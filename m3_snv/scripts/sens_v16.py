#!/usr/bin/env python3
"""sens_v16.py — v1.6 robustness layers for canonical species, per cohort:
  (1) spatial thinning of sites (one site per 5 kb and per 1 kb window per contig)
  (2) within-pair restricted permutation (swap case/ctrl inside matched pairs)
  (3) coverage-residualised dosage (per site, dosage regressed on log10 mean_cov)

Usage:
  sens_v16.py COHORT MAT META COV SPECIES_LIST POSFILE OUTPREFIX [NPERM] [NPROC]

Output: <OUTPREFIX>_sens.tsv
Columns: cohort, species, pairs, eligible_sites, sites_used, T_obs, perm_p,
         delta, se, d80, q_bon, n_thin5, T_thin5, p_thin5, n_thin1, T_thin1, p_thin1,
         p_restricted, T_adj, p_adj
"""
import sys, csv, os, json, time
import numpy as np
import pandas as pd

COHORT = sys.argv[1]
MAT, META, COV, SPEC, POSF, PREF = sys.argv[2:8]
NPERM = int(sys.argv[8]) if len(sys.argv) > 8 else 20000
NPROC = int(sys.argv[9]) if len(sys.argv) > 9 else 8
OUTDIR = os.path.dirname(PREF)
os.makedirs(OUTDIR, exist_ok=True)
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

MAXSITES = 4000; MINN = 5
CAN_PAIRS, CAN_SITES = (30, 50) if COHORT == 'qin' else (20, 200)
MIN_OKCOV = {'qin': 60, 'loomba': 60, 'epos': 60}[COHORT]
if COHORT == 'qin':
    MIN_OKCOV = 100  # original qin_fst_abund gate
NBON = {'qin': 27, 'loomba': 69, 'epos': 203}[COHORT]
ALPHA_BON = 0.05 / NBON
BSE = 200


def match_pairs(cs, yy, min_okcov=MIN_OKCOV):
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < min_okcov:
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


def make_perm(ym, nperm, rng):
    n = len(ym)
    Y = np.empty((n, nperm), dtype=np.float32)
    for k in range(nperm):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    return Y


def signed_bootstrap(Ds, Ms, rng_b):
    P = Ds.shape[1] // 2
    Mc = Ms[:, 0::2]; Mk = Ms[:, 1::2]
    Dc = Ds[:, 0::2]; Dk = Ds[:, 1::2]
    NC = Mc.sum(1); SC = (Dc * Mc).sum(1)
    NC0 = Mk.sum(1); SC0 = (Dk * Mk).sum(1)
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    delta = float((w * (p1 - p0)).sum() / max(w.sum(), 1e-12))
    B = rng_b.multinomial(P, np.full(P, 1.0 / P), size=BSE).astype(np.float32)
    NCb = Mc @ B.T; SCb = (Dc * Mc) @ B.T
    NC0b = Mk @ B.T; SC0b = (Dk * Mk) @ B.T
    okb = (NCb >= MINN) & (NC0b >= MINN)
    p1b = np.divide(SCb, 2 * NCb, out=np.zeros_like(SCb), where=NCb > 0)
    p0b = np.divide(SC0b, 2 * NC0b, out=np.zeros_like(SC0b), where=NC0b > 0)
    wb = (2 * NCb * NC0b / np.maximum(NCb + NC0b, 1)) * okb
    num = (wb * (p1b - p0b)).sum(0); den = wb.sum(0)
    d_b = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    return delta, float(np.std(d_b, ddof=1))


# ---------- read metadata / coverage ----------
meta = {}
with open(META) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r.get('outcome_binary') in ('0', '1'):
            key = r.get('run_id') or r.get('sample_id')
            meta[key] = int(r['outcome_binary'])
cov = {}
with open(COV) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(r['species'], {})[r['sample']] = float(r['mean_cov'])
target = [l.strip() for l in open(SPEC) if l.strip()]
log(f'{COHORT}: meta={len(meta)} cov_species={len(cov)} target={len(target)} NPERM={NPERM} NPROC={NPROC}')

# ---------- read dosage matrix, buffer only target species ----------
buf = {s: [[], []] for s in target}   # species -> [rows, globpos list]
names = None; y = None; hdr = False
nrow = 0; t0 = time.time()
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'],
                      dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if not hdr:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
        log(f'{COHORT}: samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
        hdr = True
    arr = ch[names].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    parts = pd.Series(sitecol).str.split('|', n=2, expand=True)
    sp = parts[0].to_numpy()
    gp = parts[1].astype(np.int64).to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(arr[m])
            buf[s][1].append(gp[m])
    if nrow % 2000000 < 100000:
        log(f'read {nrow} rows buffered={sum(1 for v in buf.values() if v[0])} ({time.time()-t0:.0f}s)')
log(f'matrix read: {nrow} rows ({time.time()-t0:.0f}s)')

data = {}
for s in target:
    if buf[s][0]:
        data[s] = (np.concatenate(buf[s][0]), np.concatenate(buf[s][1]))
buf = None
log(f'buffered species with rows: {len(data)}')

# positions
pos = {}   # species -> (globpos array, contig array, contig_pos array)
posdf = pd.read_csv(POSF, sep='\t', names=['species', 'globpos', 'contig', 'contig_pos'],
                    dtype={'species': str, 'contig': str})
posdf = posdf[posdf.species.isin(set(target))]
for s, g in posdf.groupby('species', sort=False):
    pos[s] = (g.globpos.to_numpy(np.int64), g.contig.to_numpy(), g.contig_pos.to_numpy(np.int64))
log(f'positions for {len(pos)} species')

def thin_idx(sel_gp, sel_Ds, sel_Ms, posmap, window):
    gp, contig, cpos = posmap
    mp_ = dict(zip(gp.tolist(), zip(contig.tolist(), cpos.tolist())))
    win = {}
    maf = sel_Ds.sum(1) / (2.0 * np.maximum(sel_Ms.sum(1), 1.0))
    for i, g in enumerate(sel_gp):
        w = mp_.get(int(g))
        if w is None:
            continue
        key = (w[0], int(w[1]) // window)
        if key not in win or maf[i] > win[key][1]:
            win[key] = (i, maf[i])
    idx = sorted(v[0] for v in win.values())
    return np.array(idx, dtype=int)


def work(s):
    try:
        D, gp = data[s]
        M = ~np.isnan(D)
        cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
        pairs = match_pairs(cs, y)
        if pairs is None:
            return dict(cohort=COHORT, species=s, note='cov')
        midx = np.array([x for p in pairs for x in p])
        ym = y[midx]
        mpairs = len(pairs)
        Dm = D[:, midx]; Mm = M[:, midx]
        nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
        eligmask = (nc >= MINN) & (nk >= MINN)
        elig = int(eligmask.sum())
        if mpairs < CAN_PAIRS or elig < CAN_SITES:
            return dict(cohort=COHORT, species=s, note=f'gate pairs={mpairs} elig={elig}')
        sel = np.where(eligmask)[0]
        seed = 880000 + (int(s) % 100000)
        rng = np.random.default_rng(seed)
        if len(sel) > MAXSITES:
            sel = np.sort(rng.choice(sel, MAXSITES, replace=False))
        Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
        nsites = int(Ds.shape[0])
        yf = ym.astype(np.float32)[:, None]
        T_obs = float(Tstat(Ds, Ms, yf)[0])
        Y = make_perm(ym, NPERM, np.random.default_rng(seed + 1))
        Tn = null_T(Ds, Ms, Y)
        pv = float((1 + int((Tn >= T_obs).sum())) / (1 + NPERM))
        qbon = float(np.quantile(Tn, 1 - ALPHA_BON))
        q20 = float(np.quantile(Tn, 0.20)); q50 = float(np.quantile(Tn, 0.50))
        d80 = float(np.sqrt(max(qbon - q20, 0.0)))
        delta, se = signed_bootstrap(Ds, Ms, np.random.default_rng(seed + 2))

        # ---- thinning ----
        out = dict(cohort=COHORT, species=s, pairs=mpairs, eligible_sites=elig,
                   sites_used=nsites, T_obs=round(T_obs, 6), perm_p=round(pv, 6),
                   delta=round(delta, 6), se=round(se, 6), d80=round(d80, 5),
                   q_bon=round(qbon, 6))
        posmap = pos.get(s)
        for tag, win in [('thin5', 5000), ('thin1', 1000)]:
            if posmap is None:
                out[f'n_{tag}'] = 0; out[f'T_{tag}'] = ''; out[f'p_{tag}'] = ''
                continue
            selg = gp[sel]
            ii = thin_idx(selg, Ds, Ms, posmap, win)
            out[f'n_{tag}'] = int(len(ii))
            if len(ii) < 20:
                out[f'T_{tag}'] = ''; out[f'p_{tag}'] = ''
                continue
            dt = Ds[ii]; mt = Ms[ii]
            Tt = float(Tstat(dt, mt, yf)[0])
            pn = null_T(dt, mt, Y)
            out[f'T_{tag}'] = round(Tt, 6)
            out[f'p_{tag}'] = round(float((1 + int((pn >= Tt).sum())) / (1 + NPERM)), 6)

        # ---- within-pair restricted permutation ----
        P = mpairs
        rngr = np.random.default_rng(seed + 3)
        Bflip = rngr.integers(0, 2, size=(P, NPERM), dtype=np.int8)
        Yr = np.empty((2 * P, NPERM), dtype=np.float32)
        Yr[0::2, :] = Bflip
        Yr[1::2, :] = 1 - Bflip
        Tr = null_T(Ds, Ms, Yr)
        out['p_restricted'] = round(float((1 + int((Tr >= T_obs).sum())) / (1 + NPERM)), 6)
        out['n_restricted_ge'] = int((Tr >= T_obs).sum())

        # ---- coverage-residualised dosage ----
        x = np.log10(np.maximum(cs[midx], 1e-6))
        x = x - x.mean()
        xv = x[None, :]
        Mf = Ms.astype(np.float32)
        n_s = Mf.sum(1); sx = (Mf * xv).sum(1); sxx = (Mf * xv * xv).sum(1)
        yv = np.nan_to_num(Dm[sel]).sum(1); sxy = (np.nan_to_num(Dm[sel]) * xv).sum(1)
        det = n_s * sxx - sx * sx
        det = np.where(np.abs(det) < 1e-12, 1e-12, det)
        b1 = (n_s * sxy - sx * yv) / det
        b0 = (yv - b1 * sx) / n_s
        Dr = Dm[sel] - (b0[:, None] + b1[:, None] * xv)
        Dr = np.where(Mm[sel], Dr, 0.0).astype(np.float32)
        Ta = float(Tstat(Dr, Ms, yf)[0])
        Tna = null_T(Dr, Ms, Y)
        out['T_adj'] = round(Ta, 6)
        out['p_adj'] = round(float((1 + int((Tna >= Ta).sum())) / (1 + NPERM)), 6)
        return out
    except Exception as e:
        return dict(cohort=COHORT, species=s, note='ERR:' + repr(e)[:200])


import multiprocessing as mp
if NPROC <= 1:
    mp_pool = None
else:
    mp_pool = mp.get_context('fork').Pool(NPROC)

rows = []
t1 = time.time()
if mp_pool is None:
    it = (work(s) for s in target if s in data)
else:
    it = mp_pool.imap_unordered(work, [s for s in target if s in data], chunksize=1)
for i, r in enumerate(it):
    rows.append(r)
    if (i + 1) % 10 == 0:
        log(f'{i+1}/{len([s for s in target if s in data])} done ({time.time()-t1:.0f}s) last={r.get("species")} {r.get("note","")}')
if mp_pool is not None:
    mp_pool.close(); mp_pool.join()
df = pd.DataFrame(rows)
df.to_csv(PREF + '_sens.tsv', sep='\t', index=False)
log(f'DONE rows={len(df)} ({time.time()-t1:.0f}s)')
