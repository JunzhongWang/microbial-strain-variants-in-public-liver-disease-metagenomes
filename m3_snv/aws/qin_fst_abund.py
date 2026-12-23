#!/usr/bin/env python3
# qin_fst_abund.py — M3 命题的正面检验：在物种丰度匹配的条件下，株系是否仍不同
#   每个物种：按该物种 mean_cov（丰度代理）做 1:1 匹配 → 匹配子集内重算 T + 置换
#   同时给出"同数据集随机二分"的无标签基线 T，用于判断 T 的量级是否只反映数据结构
# 用法：python3 qin_fst_abund.py [NPERM]
import sys, csv, time
import numpy as np
import pandas as pd

P = '/data/pipeline'
NPERM = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
MAXSITES = 4000
MINN = 5

def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)

target = [l.split('\t')[0] for l in open(f'{P}/lmm_qin_v4/blocks_summary.tsv').read().splitlines()[1:] if l.strip()]
meta = {}
with open(f'{P}/metadata/qin_samplesheet.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['outcome_binary'] in ('0', '1'): meta[r['run_id']] = int(r['outcome_binary'])
cov = {}   # species -> sample -> mean_cov
with open(f'{P}/matrix/qin/species_cov_qin.tsv') as f:
    f.readline()
    for line in f:
        s, sp, v = line.rstrip('\n').split('\t')
        cov.setdefault(sp, {})[s] = float(v)

hdr = None; keep = None; y = None; names = None
buf = {s: [[], []] for s in target}
t0 = time.time(); nrow = 0
for ch in pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=150000,
                      na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if hdr is None:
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
        if s in buf:
            m = inv == i
            buf[s][0].append(sitecol[m]); buf[s][1].append(arr[m])
log(f'read {nrow} sites in {time.time()-t0:.0f}s')

rng = np.random.default_rng(4242)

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
for s in target:
    sl, al = buf.pop(s, ([], []))
    if not sl: continue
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
        log(f'{s}: 丰度重叠不足（{len(pairs)} 对），跳过'); 
        rows.append((s, len(pairs), np.nan, np.nan, np.nan, np.nan, np.nan)); continue
    midx = np.array([x for p in pairs for x in p]); ym = y[midx]
    Dm = D[:, midx]; Mm = M[:, midx]
    nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < 50: 
        rows.append((s, len(pairs), np.nan, np.nan, np.nan, np.nan, np.nan)); continue
    if len(sel) > MAXSITES: sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(Dm[sel]); Ms = Mm[sel].astype(np.float32)
    Tobs = float(Tstat(Ds, Ms, ym.astype(np.float32)[:, None])[0])
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tn = Tstat(Ds, Ms, Y)
    pv = float((1 + (Tn >= Tobs).sum()) / (1 + NPERM))
    # 无标签基线：随机二分（20 次）
    base = []
    for _ in range(20):
        p_ = ym.copy(); rng.shuffle(p_)
        base.append(float(Tstat(Ds, Ms, p_.astype(np.float32)[:, None])[0]))
    b95 = float(np.percentile(base, 95))
    rows.append((s, len(pairs), len(sel), Tobs, b95, pv, float(np.median(cs[midx]))))
    log(f'{s}: 匹配{len(pairs)}对 n={len(sel)} T={Tobs:.4f} 随机二分95%={b95:.4f} p={pv:.4f}')

with open(f'{P}/fst_probe/fst_abund_summary.tsv', 'w') as f:
    f.write('species\tmatched_pairs\tsites_used\tT_obs\trand_split_p95\tperm_p\tmedian_cov\n')
    for r in sorted(rows, key=lambda x: (x[5] if x[5] == x[5] else 9)):
        f.write('\t'.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in r) + '\n')
log(f'DONE {len(rows)} species')
