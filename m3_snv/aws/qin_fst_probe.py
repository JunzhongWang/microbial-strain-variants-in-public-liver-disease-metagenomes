#!/usr/bin/env python3
# qin_fst_probe.py — 种内等位基因频率分化探针（M3 路径 D 的可行性检验）
# 思路：放弃逐位点 LMM，改为「每站点只用有覆盖的样本估计组内等位基因频率」，
#       在全物种位点集上汇总分化统计量 T = Σw(p_case-p_ctrl)^2 / Σw，
#       用样本标签置换构造零分布。w 取两组调协样本量的倒数（有效样本量）。
# 用法：python3 qin_fst_probe.py [NPERM] [MAXSITES]
import sys, csv, time
import numpy as np
import pandas as pd

P = '/data/pipeline'
NPERM = int(sys.argv[1]) if len(sys.argv) > 1 else 200
MAXSITES = int(sys.argv[2]) if len(sys.argv) > 2 else 4000
MINN = 5          # 每组至少 5 个样本在该位点有基因型
MIN_SITES = 50    # 可用位点少于此数则跳过该物种

def log(msg):
    print(f'[{time.strftime("%H:%M:%S")}] {msg}', flush=True)

target = [l.split('\t')[0] for l in open(f'{P}/lmm_qin_v4/blocks_summary.tsv').read().splitlines()[1:] if l.strip()]
log(f'target species={len(target)} NPERM={NPERM} MAXSITES={MAXSITES}')

meta = {}
with open(f'{P}/metadata/qin_samplesheet.tsv') as f:
    for r in csv.DictReader(f, delimiter='\t'):
        if r['outcome_binary'] in ('0', '1'):
            meta[r['run_id']] = int(r['outcome_binary'])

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
        log(f'samples={len(cols)} cases={int((y == 1).sum())} ctrls={int((y == 0).sum())}')
    arr = ch[cols].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in buf:
            m = inv == i
            buf[s][0].append(sitecol[m]); buf[s][1].append(arr[m])
    if nrow % 1000000 < 150000:
        log(f'read {nrow} sites ({time.time()-t0:.0f}s)')
log(f'read done: {nrow} sites in {time.time()-t0:.0f}s')

rng = np.random.default_rng(20261122)
res = []; tops = []
for s in target:
    sites_list, arr_list = buf.pop(s, ([], []))
    if not sites_list:
        continue
    sites = np.concatenate(sites_list); D = np.concatenate(arr_list)
    M = ~np.isnan(D)
    nc = M[:, y == 1].sum(1); nk = M[:, y == 0].sum(1)
    sel = np.where((nc >= MINN) & (nk >= MINN))[0]
    if len(sel) < MIN_SITES:
        res.append((s, len(sites), len(sel), np.nan, np.nan, np.nan, np.nan, 1.0))
        log(f'{s}: 位点{len(sites)} 可用{len(sel)} → 跳过')
        continue
    if len(sel) > MAXSITES:
        sel = rng.choice(sel, MAXSITES, replace=False)
    Ds = np.nan_to_num(D[sel]); Ms = M[sel].astype(np.float32)
    idx1 = (y == 1); idx0 = (y == 0)

    def stat(Ymat):
        NC = Ms @ Ymat
        SC = Ds @ Ymat
        N0 = Ms.sum(1, keepdims=True); S0 = Ds.sum(1, keepdims=True)
        NC0 = N0 - NC; SC0 = S0 - SC
        ok = (NC >= MINN) & (NC0 >= MINN)
        p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
        p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
        d = p1 - p0
        w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
        num = (w * d * d).sum(0); den = w.sum(0)
        return np.divide(num, den, out=np.zeros_like(num), where=den > 0)

    yobs = y.astype(np.float32)   # 必须与 Ms/Ds 的列顺序一致（即 cols 过滤后的顺序）
    # 观测值（用真实标签，不依赖置换矩阵）
    NC = Ms @ yobs[:, None]; SC = Ds @ yobs[:, None]
    N0 = Ms.sum(1, keepdims=True); S0 = Ds.sum(1, keepdims=True)
    NC0 = N0 - NC; SC0 = S0 - SC
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = (p1 - p0)[:, 0]
    w = (2 * NC[:, 0] * NC0[:, 0] / (NC[:, 0] + NC0[:, 0]))
    Tobs = float((w * d * d).sum() / w.sum())

    Y = np.empty((len(y), NPERM), dtype=np.float32)
    for k in range(NPERM):
        perm = y.copy(); rng.shuffle(perm); Y[:, k] = perm
    Tnull = stat(Y)
    pval = float((1 + (Tnull >= Tobs).sum()) / (1 + NPERM))

    # 位点级 outlier（仅用于看方向，不做推断）
    n1 = NC[:, 0]; n0 = NC0[:, 0]; pb = (p1[:, 0] + p0[:, 0]) / 2
    se = np.sqrt(np.maximum(pb * (1 - pb) * (1 / (2 * n1) + 1 / (2 * n0)), 1e-12))
    z = d / se
    order = np.argsort(-np.abs(z))[:20]
    for k in order:
        tops.append((s, sites[sel][k], int(n1[k]), int(n0[k]), float(p1[k, 0]), float(p0[k, 0]), float(z[k])))
    res.append((s, len(sites), len(sel), float(np.median(n1)), float(np.median(n0)),
                Tobs, float(np.percentile(Tnull, 95)), pval))
    log(f'{s}: 位点{len(sites)} 可用{len(sel)} Tobs={Tobs:.4f} 置换95%={np.percentile(Tnull,95):.4f} p={pval:.3f}')

with open(f'{P}/fst_probe/fst_probe_summary.tsv', 'w') as f:
    f.write('species\tsites_total\tsites_used\tmedian_n_case\tmedian_n_control\tT_obs\tnull_p95\tperm_p\n')
    for r in sorted(res, key=lambda x: (x[7] if x[7] == x[7] else 1)):
        f.write('\t'.join('NA' if (isinstance(v, float) and v != v) else str(v) for v in r) + '\n')
with open(f'{P}/fst_probe/fst_probe_outliers.tsv', 'w') as f:
    f.write('species\tsite\tn_case\tn_control\tp_case\tp_control\tz\n')
    for r in tops:
        f.write('\t'.join(str(v) for v in r) + '\n')
log(f'DONE: {len(res)} species written')
