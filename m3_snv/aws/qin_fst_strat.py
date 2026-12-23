#!/usr/bin/env python3
# qin_fst_strat.py — 对 Fst 探针做两项决定性对照
#   A. 广度分层置换：按"每样本在該物种内被调用位点数"分层，仅在层内置换标签
#      → 若信号来自病例/对照测序广度差异，分层后应消失
#   B. 阳性对照：人为注入已知分化（10% 位点病例全部改为 alt 纯合）
#      → 验证该统计量在本数据上确有检出能力
# 用法：python3 qin_fst_strat.py [NPERM]
import sys, csv, time
import numpy as np
import pandas as pd

P = '/data/pipeline'
NPERM = int(sys.argv[1]) if len(sys.argv) > 1 else 500
MAXSITES = 4000
MINN = 5
NSTRATA = 4
POS_SP = '102438'      # 阳性对照物种（样本最多）

def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)

target = [l.split('\t')[0] for l in open(f'{P}/lmm_qin_v4/blocks_summary.tsv').read().splitlines()[1:] if l.strip()]
meta = {}
with open(f'{P}/metadata/qin_samplesheet.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['outcome_binary'] in ('0', '1'): meta[r['run_id']] = int(r['outcome_binary'])
log(f'target={len(target)} NPERM={NPERM}')

hdr = None; keep = None; y = None
buf = {s: [[], []] for s in target}
t0 = time.time(); nrow = 0
for ch in pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=150000,
                      na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if hdr is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        cols = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
        log(f'samples={len(cols)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
    arr = ch[cols].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(sitecol[m]); buf[s][1].append(arr[m])
log(f'read {nrow} sites in {time.time()-t0:.0f}s')

rng = np.random.default_rng(1122)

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
    sites = np.concatenate(sl); D = np.concatenate(al)
    M = ~np.isnan(D)
    nc = M[:, y == 1].sum(1); nk = M[:, y == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < 50: continue
    if len(sel) > MAXSITES: sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(D[sel]); Ms = M[sel].astype(np.float32)
    breadth = Ms.sum(0)                      # 每样本该物种内被调用位点数
    strata = np.digitize(breadth, np.percentile(breadth, np.linspace(0, 100, NSTRATA + 1)[1:-1]))

    # 观测值
    Tobs = float(Tstat(Ds, Ms, y.astype(np.float32)[:, None])[0])

    # A1 未分层置换
    Y1 = np.empty((len(y), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = y.copy(); rng.shuffle(p_); Y1[:, k] = p_
    T1 = Tstat(Ds, Ms, Y1)
    p_unstrat = float((1 + (T1 >= Tobs).sum()) / (1 + NPERM))

    # A2 分层置换（层内打乱）
    Y2 = np.empty((len(y), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = y.copy()
        for st in np.unique(strata):
            idx = np.where(strata == st)[0]
            p_[idx] = rng.permutation(y[idx])
        Y2[:, k] = p_
    T2 = Tstat(Ds, Ms, Y2)
    p_strat = float((1 + (T2 >= Tobs).sum()) / (1 + NPERM))

    # B 阳性对照：注入 10% 位点病例全为 alt 纯合
    if s == POS_SP:
        Dmod = Ds.copy(); Mmod = Ms.copy()
        inj = rng.choice(Ds.shape[0], max(20, int(0.10 * Ds.shape[0])), replace=False)
        Dmod[np.ix_(inj, y == 1)] = np.where(Mmod[np.ix_(inj, y == 1)] > 0, 2.0, 0.0)
        Mmod[np.ix_(inj, y == 1)] = np.where(Ms[np.ix_(inj, y == 1)] > 0, 1.0, 0.0)
        Tpos = float(Tstat(Dmod, Mmod, y.astype(np.float32)[:, None])[0])
        T2pos = Tstat(Dmod, Mmod, Y2)
        p_pos = float((1 + (T2pos >= Tpos).sum()) / (1 + NPERM))
        log(f'[阳性对照 {s}] 注入后 T={Tpos:.4f} vs 注入前 {Tobs:.4f} → p={p_pos:.4f}')

    b1 = breadth[y == 1].mean(); b0 = breadth[y == 0].mean()
    rows.append((s, len(sel), b1, b0, b1 / b0 if b0 else np.nan, Tobs, p_unstrat, p_strat))
    log(f'{s}: n={len(sel)} 广度 病{b1:.0f}/对{b0:.0f}  p_unstrat={p_unstrat:.4f}  p_strat={p_strat:.4f}')

with open(f'{P}/fst_probe/fst_strat_summary.tsv', 'w') as f:
    f.write('species\tsites_used\tbreadth_case\tbreadth_ctrl\tbreadth_ratio\tT_obs\tp_unstrat\tp_stratified\n')
    for r in sorted(rows, key=lambda x: x[7]):
        f.write('\t'.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in r) + '\n')
log(f'DONE {len(rows)} species')
