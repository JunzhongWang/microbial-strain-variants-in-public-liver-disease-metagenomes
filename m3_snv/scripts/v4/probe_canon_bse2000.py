#!/usr/bin/env python3
"""extra_probe_canon.py — v1.5 canonical reproduction (gates 20/200, rng 9090 only for canonical) for meta-analysis,
threshold sensitivity, detection boundaries (null quantiles) and per-cohort titration.

Usage:
  python3 extra_probe_v15.py <COHORT> <MAT> <META> <COV> <OUTPREFIX> [NPERM]

Outputs (OUTPREFIX = e.g. /home/ubuntu/m3extra/v15/qin20k_relax):
  <OUTPREFIX>_species.tsv        per-species: pairs, sites, T, p, signed delta, se, null quantiles, d80
  <OUTPREFIX>_102438_titration.tsv / _draws.tsv / _titration.json
  <OUTPREFIX>_102438_maf_bins.tsv
  <OUTPREFIX>_102438_nullT.txt.gz
  <OUTPREFIX>_log.txt
"""
import csv, sys, os, json, time
import numpy as np
import pandas as pd

COHORT = sys.argv[1]
MAT, META, COV, PREF = sys.argv[2:6]
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 20000
OUTDIR = os.path.dirname(PREF)
os.makedirs(OUTDIR, exist_ok=True)
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'
    print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

MAXSITES = 4000; MINN = 5
MIN_OKCOV = 60
RELAX_PAIRS = 20; RELAX_SITES = 200
CAN_PAIRS = 20; CAN_SITES = 200
NBON = {'qin': 31, 'loomba': 69, 'epos': 203}[COHORT]
ALPHA_BON = 0.05 / NBON
TARGET = '102438'
FRACS = [0.00025, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.40]
NDRAW = 20
BSE = 2000

t0 = time.time()
# ---- metadata ----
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

cov = {}
with open(COV) as f:
    r = csv.DictReader(f, delimiter='\t')
    for row in r:
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])
log(f'{COHORT}: species_with_cov={len(cov)}')

# ---- read matrix, buffer species ----
names = None; y = None
buf_order = []
buf = {}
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
        log(f'{COHORT}: samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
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
    if nrow % 2000000 < 100000:
        log(f'read {nrow} sites buffered={len(buf)} ({time.time()-t0:.0f}s)')
log(f'read done: {nrow} sites buffered={len(buf)} ({time.time()-t0:.0f}s)')

rng = np.random.default_rng(9090)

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

def null_T(Ds, Ms, Y):
    """chunked over permutation columns to limit memory"""
    out = []
    step = 2000
    for a in range(0, Y.shape[1], step):
        out.append(Tstat(Ds, Ms, Y[:, a:a + step]))
    return np.concatenate(out)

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

def signed_bootstrap(Ds, Ms, ym, pairs_ord, rng_b):
    """signed weighted mean diff + pair-bootstrap SE. columns ordered case,ctrl per pair"""
    n2 = Ds.shape[1]
    P = n2 // 2
    Mc = Ms[:, 0::2]; Mk = Ms[:, 1::2]
    Dc = Ds[:, 0::2]; Dk = Ds[:, 1::2]
    # naive
    NC = Mc.sum(1); SC = (Dc * Mc).sum(1)
    NC0 = Mk.sum(1); SC0 = (Dk * Mk).sum(1)
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    delta = float((w * (p1 - p0)).sum() / max(w.sum(), 1e-12))
    # multiply by random bootstrap weights over pairs
    B = rng_b.multinomial(P, np.full(P, 1.0 / P), size=BSE).astype(np.float32)  # B x P
    NCb = Mc @ B.T; SCb = (Dc * Mc) @ B.T
    NC0b = Mk @ B.T; SC0b = (Dk * Mk) @ B.T
    okb = (NCb >= MINN) & (NC0b >= MINN)
    p1b = np.divide(SCb, 2 * NCb, out=np.zeros_like(SCb), where=NCb > 0)
    p0b = np.divide(SC0b, 2 * NC0b, out=np.zeros_like(SC0b), where=NC0b > 0)
    wb = (2 * NCb * NC0b / np.maximum(NCb + NC0b, 1)) * okb
    num = (wb * (p1b - p0b)).sum(0); den = wb.sum(0)
    d_b = np.divide(num, den, out=np.zeros_like(num), where=den > 0)
    se = float(np.std(d_b, ddof=1))
    return delta, se

rows = []
tit_rows = []; tit_draws = []; maf_rows = []
null_saved = False

for si, s in enumerate(buf_order):
    D = np.concatenate(buf[s]); buf[s] = None
    M = ~np.isnan(D)
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    pairs = match_pairs(cs, y)
    if pairs is None:
        continue
    mp = len(pairs)
    if mp < RELAX_PAIRS:
        continue
    midx = np.array([x for p in pairs for x in p])
    ym = y[midx]
    Dm = D[:, midx]; Mm = M[:, midx]
    nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
    elig = int(((nc >= MINN) & (nk >= MINN)).sum())
    if elig < RELAX_SITES:
        continue
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) > MAXSITES:
        sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
    nsites = int(Ds.shape[0])
    yf = ym.astype(np.float32)[:, None]
    T_obs = float(Tstat(Ds, Ms, yf)[0])
    # permutations
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tnull = null_T(Ds, Ms, Y)
    pv = float((1 + int((Tnull >= T_obs).sum())) / (1 + NPERM))
    qs = np.quantile(Tnull, [0.05, 0.20, 0.50, 0.80, 0.95])
    tn_mean = float(Tnull.mean()); tn_sd = float(Tnull.std())
    d_rms = float(np.sqrt(max(T_obs - tn_mean, 0.0)))
    qbon = float(np.quantile(Tnull, 1 - ALPHA_BON))
    d80 = float(np.sqrt(max(qbon - qs[1], 0.0)))
    d50 = float(np.sqrt(max(qbon - qs[2], 0.0)))
    d95 = float(np.sqrt(max(qbon - qs[0], 0.0)))
    delta = se = float('nan')
    if mp >= CAN_PAIRS and elig >= CAN_SITES:
        rng_b = np.random.default_rng(4242 + si)
        delta, se = signed_bootstrap(Ds, Ms, ym, pairs, rng_b)
    car = int(sum(1 for v in cs if (not np.isnan(v)) and v >= 3.0))
    medcov = float(np.nanmedian(cs))
    rows.append(dict(cohort=COHORT, species=s, pairs=mp, eligible_sites=elig, sites_used=nsites,
                     carriers_ge3=car, median_cov=round(medcov, 3),
                     T_obs=round(T_obs, 6), perm_p=round(pv, 6),
                     delta=round(delta, 6) if not np.isnan(delta) else '',
                     se=round(se, 6) if not np.isnan(se) else '',
                     q20=round(float(qs[1]), 6), q50=round(float(qs[2]), 6),
                     qbon=round(qbon, 6), d80=round(d80, 5), d50=round(d50, 5),
                     T_null_mean=round(tn_mean, 6), T_null_sd=round(tn_sd, 6),
                     delta_rms=round(d_rms, 6),
                     canonical=int(mp >= CAN_PAIRS and elig >= CAN_SITES)))
    if (si + 1) % 10 == 0:
        log(f'{si+1}/{len(buf_order)} species done; last {s} pairs={mp} elig={elig} T={T_obs:.4f} p={pv:.4g} ({time.time()-t0:.0f}s)')

    # ---- titration / MAF bins for target species ----
    if s == TARGET:
        rng_t = np.random.default_rng(20261222)
        cidx = np.where(ym == 1)[0]
        null95 = float(np.quantile(Tnull, 0.95))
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
                tit_draws.append(dict(cohort=COHORT, species=TARGET, frac_injected=f, draw=d,
                                      n_sites_injected=ninj, T_injected=T_inj,
                                      delta_f=np.sqrt(T_inj), perm_p=p_inj))
            Ts = np.array(Ts); ps = np.array(ps)
            tit_rows.append(dict(cohort=COHORT, species=TARGET, frac_injected=f, n_sites_injected=ninj,
                                 draws=NDRAW, T_median=round(float(np.median(Ts)), 6),
                                 delta_f_median=round(float(np.sqrt(np.median(Ts))), 4),
                                 detection_frac_p05=round(float((ps < 0.05).mean()), 2),
                                 detection_frac_p01=round(float((ps < 0.01).mean()), 2),
                                 detection_frac_p001=round(float((ps < 0.001).mean()), 2),
                                 min_p=float(ps.min())))
            log(f'{COHORT} titration frac={f} sites={ninj} Tmed={np.median(Ts):.5f} '
                f'det05={tit_rows[-1]["detection_frac_p05"]} det001={tit_rows[-1]["detection_frac_p001"]}')
        info = dict(cohort=COHORT, species=TARGET, nperm=NPERM, draws=NDRAW, sites_used=nsites,
                    samples=int(len(ym)), cases=int((ym == 1).sum()), ctrls=int((ym == 0).sum()),
                    T_before=T_obs, perm_p=pv, null_p95_T=null95,
                    null_p95_delta_f=float(np.sqrt(null95)), alpha_bon=ALPHA_BON,
                    q20=float(qs[1]), q50=float(qs[2]), qbon=qbon,
                    d80=d80, d50=d50, d95=d95)
        json.dump(info, open(PREF + '_titration.json', 'w'), indent=1)
        # MAF bins
        maf = Ds.sum(1) / (2.0 * np.maximum(Ms.sum(1), 1.0))
        bins = [('low_0.05_0.15', 0.05, 0.15), ('mid_0.15_0.30', 0.15, 0.30), ('high_0.30_0.50', 0.30, 0.51)]
        for bname, lo, hi in bins:
            bi = np.where((maf >= lo) & (maf < hi))[0]
            if len(bi) < 20:
                continue
            Tb_null = null_T(Ds[bi], Ms[bi], Y)
            qb = np.quantile(Tb_null, [0.20, 0.50, 0.95])
            qbbon = float(np.quantile(Tb_null, 1 - ALPHA_BON))
            maf_rows.append(dict(cohort=COHORT, species=TARGET, maf_bin=bname, n_sites=int(len(bi)),
                                 q20=round(float(qb[0]), 6), q50=round(float(qb[1]), 6),
                                 q95=round(float(qb[2]), 6), qbon=round(qbbon, 6),
                                 d80=round(float(np.sqrt(max(qbbon - qb[0], 0))), 5),
                                 d50=round(float(np.sqrt(max(qbbon - qb[1], 0))), 5)))
            log(f'{COHORT} maf bin {bname}: n={len(bi)} qbon={qbbon:.5f} d80={maf_rows[-1]["d80"]}')
        np.savetxt(PREF + '_102438_nullT.txt.gz', Tnull, fmt='%.6g')
        null_saved = True

pd.DataFrame(rows).to_csv(PREF + '_species.tsv', sep='\t', index=False)
if tit_rows:
    pd.DataFrame(tit_rows).to_csv(PREF + '_102438_titration.tsv', sep='\t', index=False)
    pd.DataFrame(tit_draws).to_csv(PREF + '_102438_titration_draws.tsv', sep='\t', index=False)
if maf_rows:
    pd.DataFrame(maf_rows).to_csv(PREF + '_102438_maf_bins.tsv', sep='\t', index=False)
log(f'DONE {COHORT}: species_rows={len(rows)} titration_rows={len(tit_rows)} null_saved={null_saved} ({time.time()-t0:.0f}s)')
