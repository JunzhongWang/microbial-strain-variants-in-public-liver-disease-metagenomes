#!/usr/bin/env python3
"""extra_qin_probe27_v15.py — Qin species-level 20k probe on the 27 LMM blocks
(exact clone of qin_fst_abund.py flow + signed delta, pair-bootstrap SE, null quantiles,
 MAF-bin null quantiles and null-T save for species 102438)."""
import sys, csv, json, time
import numpy as np
import pandas as pd

MAT, META, COV, BLOCKS, PREF = sys.argv[1:6]
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 20000
MAXSITES = 4000; MINN = 5; NBON = 27; ALPHA_BON = 0.05 / NBON; BSE = 200
OUTDIR = __import__('os').path.dirname(PREF)
__import__('os').makedirs(OUTDIR, exist_ok=True)
LOG = open(PREF + '_log.txt', 'w')
def log(m):
    s = f'[{time.strftime("%H:%M:%S")}] {m}'; print(s, flush=True); LOG.write(s + '\n'); LOG.flush()

target = [l.split('\t')[0] for l in open(BLOCKS).read().splitlines()[1:] if l.strip()]
log(f'target species={len(target)} NPERM={NPERM}')
meta = {}
with open(META) as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['outcome_binary'] in ('0', '1'): meta[r['run_id']] = int(r['outcome_binary'])
cov = {}
with open(COV) as f:
    f.readline()
    for line in f:
        s, sp, v = line.rstrip('\n').split('\t')
        cov.setdefault(sp, {})[s] = float(v)

hdr = None; keep = None; y = None; names = None
buf = {s: [[], []] for s in target}
t0 = time.time(); nrow = 0
for ch in pd.read_csv(MAT, sep='\t', chunksize=150000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if hdr is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
        log(f'samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
        hdr = 1
    arr = ch[names].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(arr[m])
log(f'read {nrow} sites in {time.time()-t0:.0f}s')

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

rng = np.random.default_rng(4242)
rows = []; maf_rows = []
for s in target:
    al = buf.pop(s, [[], []])[0]
    if not al: continue
    D = np.concatenate(al); M = ~np.isnan(D)
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    ok_cov = ~np.isnan(cs) & (cs > 0)
    if ok_cov.sum() < 100:
        log(f'{s}: 覆盖度缺失过多，跳过'); continue
    lc = np.log10(np.where(ok_cov, cs, np.nan))
    cal = 0.25 * np.nanstd(lc)
    cases = np.where((y == 1) & ok_cov)[0]; ctrls = np.where((y == 0) & ok_cov)[0]
    cases = cases[np.argsort(lc[cases])]; ctrls = ctrls[np.argsort(lc[ctrls])]
    used = set(); pairs = []
    for i in cases:
        best = None; bd = 1e18
        for j in ctrls:
            if j in used: continue
            d = abs(lc[i] - lc[j])
            if d < bd: bd = d; best = j
        if best is not None and bd <= cal:
            used.add(best); pairs.append((i, best))
    if len(pairs) < 30:
        log(f'{s}: 丰度重叠不足（{len(pairs)} 对），跳过'); continue
    midx = np.array([x for p in pairs for x in p]); ym = y[midx]
    Dm = D[:, midx]; Mm = M[:, midx]
    nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < 50:
        log(f'{s}: 可用位点不足 ({len(sel)})，跳过'); continue
    if len(sel) > MAXSITES: sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
    Tobs = float(Tstat(Ds, Ms, ym.astype(np.float32)[:, None])[0])
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tn = Tstat(Ds, Ms, Y)
    pv = float((1 + (Tn >= Tobs).sum()) / (1 + NPERM))
    # 20 random-split baselines (consume rng exactly as original)
    base = []
    for _ in range(20):
        p_ = ym.copy(); rng.shuffle(p_)
        base.append(float(Tstat(Ds, Ms, p_.astype(np.float32)[:, None])[0]))
    qs = np.quantile(Tn, [0.05, 0.20, 0.50, 0.80, 0.95])
    qbon = float(np.quantile(Tn, 1 - ALPHA_BON))
    d80 = float(np.sqrt(max(qbon - qs[1], 0.0)))
    d50 = float(np.sqrt(max(qbon - qs[2], 0.0)))
    # signed delta + pair bootstrap SE
    P = len(pairs)
    Mc = Ms[:, 0::2]; Mk = Ms[:, 1::2]; Dc = Ds[:, 0::2]; Dk = Ds[:, 1::2]
    NC = Mc.sum(1); SC = (Dc * Mc).sum(1); NC0 = Mk.sum(1); SC0 = (Dk * Mk).sum(1)
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    delta = float((w * (p1 - p0)).sum() / max(w.sum(), 1e-12))
    rb = np.random.default_rng(4242 + len(rows) + 1)
    B = rb.multinomial(P, np.full(P, 1.0 / P), size=BSE).astype(np.float32)
    NCb = Mc @ B.T; SCb = (Dc * Mc) @ B.T; NC0b = Mk @ B.T; SC0b = (Dk * Mk) @ B.T
    okb = (NCb >= MINN) & (NC0b >= MINN)
    p1b = np.divide(SCb, 2 * NCb, out=np.zeros_like(SCb), where=NCb > 0)
    p0b = np.divide(SC0b, 2 * NC0b, out=np.zeros_like(SC0b), where=NC0b > 0)
    wb = (2 * NCb * NC0b / np.maximum(NCb + NC0b, 1)) * okb
    db = np.divide((wb * (p1b - p0b)).sum(0), wb.sum(0), out=np.zeros_like(wb.sum(0)), where=wb.sum(0) > 0)
    se = float(np.std(db, ddof=1))
    car = int(sum(1 for v in cs if (not np.isnan(v)) and v >= 3.0))
    rows.append(dict(cohort='qin', species=s, pairs=P, eligible_sites=int(len(sel)), sites_used=int(len(sel)),
                     carriers_ge3=car, median_cov=round(float(np.nanmedian(cs)), 3),
                     T_obs=round(Tobs, 6), perm_p=round(pv, 6), delta=round(delta, 6), se=round(se, 6),
                     q20=round(float(qs[1]), 6), q50=round(float(qs[2]), 6), qbon=round(qbon, 6),
                     d80=round(d80, 5), d50=round(d50, 5), canonical=1))
    log(f'{s}: 匹配{P}对 n={len(sel)} T={Tobs:.4f} p={pv:.4f} delta={delta:.4f} se={se:.4f} d80={d80:.3f}')
    if s == '102438':
        maf = Ds.sum(1) / (2.0 * np.maximum(Ms.sum(1), 1.0))
        for bname, lo, hi in [('low_0.05_0.15', 0.05, 0.15), ('mid_0.15_0.30', 0.15, 0.30), ('high_0.30_0.50', 0.30, 0.51)]:
            bi = np.where((maf >= lo) & (maf < hi))[0]
            if len(bi) < 20: continue
            Tb = Tstat(Ds[bi], Ms[bi], Y)
            qb = np.quantile(Tb, [0.20, 0.50, 0.95]); qbb = float(np.quantile(Tb, 1 - ALPHA_BON))
            maf_rows.append(dict(cohort='qin', species='102438', maf_bin=bname, n_sites=int(len(bi)),
                                 q20=round(float(qb[0]), 6), q50=round(float(qb[1]), 6),
                                 q95=round(float(qb[2]), 6), qbon=round(qbb, 6),
                                 d80=round(float(np.sqrt(max(qbb - qb[0], 0))), 5),
                                 d50=round(float(np.sqrt(max(qbb - qb[1], 0))), 5)))
            log(f'qin maf bin {bname}: n={len(bi)} qbon={qbb:.5f} d80={maf_rows[-1]["d80"]}')
        json.dump(dict(cohort='qin', species='102438', nperm=NPERM, draws=20, sites_used=len(sel),
                       samples=int(len(ym)), cases=int((ym == 1).sum()), ctrls=int((ym == 0).sum()),
                       T_before=Tobs, perm_p=pv, null_p95_T=float(qs[4]),
                       null_p95_delta_f=float(np.sqrt(qs[4])), alpha_bon=ALPHA_BON,
                       q20=float(qs[1]), q50=float(qs[2]), qbon=qbon, d80=d80, d50=d50,
                       d95=float(np.sqrt(max(qbon - qs[0], 0)))), open(PREF + '_102438_boundary.json', 'w'), indent=1)
        np.savetxt(PREF + '_102438_nullT.txt.gz', Tn, fmt='%.6g')

pd.DataFrame(rows).to_csv(PREF + '_species.tsv', sep='\t', index=False)
if maf_rows: pd.DataFrame(maf_rows).to_csv(PREF + '_102438_maf_bins.tsv', sep='\t', index=False)
log(f'DONE rows={len(rows)}')
