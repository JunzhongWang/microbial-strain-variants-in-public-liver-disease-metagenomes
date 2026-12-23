#!/usr/bin/env python3
# qin_fst_match.py — 决定性对照：文库大小 1:1 匹配 + 分化方向性检验
#   1) 按样本"全物种总调用位点数"（文库复杂度代理）做 1:1 匹配，仅用匹配后子集重跑
#   2) 报告每个物种的"有符号"平均分化 delta：若绝大多数位点同向偏负 →
#      GT-Pro 低深度参考偏好（技术假象），而非真实株系置换
# 用法：python3 qin_fst_match.py [NPERM]
import sys, csv, time
import numpy as np
import pandas as pd

P = '/data/pipeline'
NPERM = int(sys.argv[1]) if len(sys.argv) > 1 else 500
MAXSITES = 4000
MINN = 5

def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)

target = [l.split('\t')[0] for l in open(f'{P}/lmm_qin_v4/blocks_summary.tsv').read().splitlines()[1:] if l.strip()]
meta = {}
with open(f'{P}/metadata/qin_samplesheet.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['outcome_binary'] in ('0', '1'): meta[r['run_id']] = int(r['outcome_binary'])

hdr = None; keep = None; y = None
total_calls = None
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
        y = yv[keep]; total_calls = np.zeros(len(y), dtype=np.int64)
        log(f'samples={len(cols)} cases={int((y==1).sum())} ctrls={int((y==0).sum())}')
    arr = ch[cols].to_numpy(dtype=np.float32)
    total_calls += (~np.isnan(arr)).sum(0)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(sitecol[m]); buf[s][1].append(arr[m])
log(f'read {nrow} sites in {time.time()-t0:.0f}s')

# --- 文库大小 1:1 匹配（贪心最近邻，caliper=0.2 SD）
tc = total_calls.astype(float)
log(f'文库大小(总调用位点数): 病例中位={np.median(tc[y==1]):.0f} 对照中位={np.median(tc[y==0]):.0f} '
    f'比值={np.median(tc[y==1])/np.median(tc[y==0]):.2f}')
cal = 0.2 * tc.std()
ci = np.where(y == 1)[0]; ki = np.where(y == 0)[0]
ci = ci[np.argsort(tc[ci])]; ki = ki[np.argsort(tc[ki])]
used = set(); pairs = []
for i in ci:
    best = None; bd = 1e18
    for j in ki:
        if j in used: continue
        d = abs(tc[i] - tc[j])
        if d < bd: bd = d; best = j
        if tc[j] > tc[i] + cal: break
    if best is not None and bd <= cal:
        used.add(best); pairs.append((i, best))
m_idx = np.array([x for p in pairs for x in p])
ym = y[m_idx]
log(f'匹配成功 {len(pairs)} 对 → 子集 n={len(m_idx)} 病例={int((ym==1).sum())} 对照={int((ym==0).sum())} '
    f'匹配后文库中位 病={np.median(tc[m_idx][ym==1]):.0f} 对={np.median(tc[m_idx][ym==0]):.0f}')

rng = np.random.default_rng(777)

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
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0), w, d

rows = []
for s in target:
    sl, al = buf.pop(s, ([], []))
    if not sl: continue
    D = np.concatenate(al)[:, m_idx]
    M = ~np.isnan(D)
    nc = M[:, ym == 1].sum(1); nk = M[:, ym == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < 50: continue
    if len(sel) > MAXSITES: sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(D[sel]); Ms = M[sel].astype(np.float32)
    yobs = ym.astype(np.float32)[:, None]
    Tobs, w0, d0 = Tstat(Ds, Ms, yobs)
    Tobs = float(Tobs[0]); d0 = d0[:, 0]; w0 = w0[:, 0]
    Y = np.empty((len(ym), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tn, _, _ = Tstat(Ds, Ms, Y)
    pv = float((1 + (Tn >= Tobs).sum()) / (1 + NPERM))
    # 有符号方向性（加权）
    dm = float((w0 * d0).sum() / w0.sum())
    frac_neg = float((d0 < 0).mean())
    rows.append((s, len(sel), Tobs, pv, dm, frac_neg))
    log(f'{s}: n={len(sel)} T={Tobs:.4f} p_match={pv:.4f} 加权delta={dm:+.4f} 负向位点占比={frac_neg:.2f}')

with open(f'{P}/fst_probe/fst_match_summary.tsv', 'w') as f:
    f.write('species\tsites_used\tT_obs\tp_matched\tweighted_delta\tfrac_negative\n')
    for r in sorted(rows, key=lambda x: x[3]):
        f.write('\t'.join(f'{v:.4f}' if isinstance(v, float) else str(v) for v in r) + '\n')
log(f'DONE {len(rows)} species')
