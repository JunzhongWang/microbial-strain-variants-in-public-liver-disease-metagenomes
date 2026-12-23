#!/usr/bin/env python3
# extra_positive_titration.py — 点3：Qin 阳性对照梯度滴定（物种 102438，probe 设计，不变换匹配）
# 设计沿用 qin_fst_strat.py 的阳性对照（B 项）：病例组在选定比例位点上被置为 alt 纯合（dosage=2）
# 输出：T、√T（≈RMS 等位基因频率差 δf）、20,000 次标签置换 p；扫描注入比例 0.5%–40%
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from extra_common import (Dosage, EXTRA, log, select_sites, tstat_chunked, tstat)

SP = '102438'
NPERM = 20000
FRACS = [0.00025, 0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.10, 0.20, 0.40]
NDRAW = 20   # 每个注入比例随机抽位点 NDRAW 次，报告检出率


def main():
    t0 = time.time()
    dz = Dosage()
    log(f'dosage loaded: {dz.D.shape[0]} sites, {dz.D.shape[1]} samples, {time.time()-t0:.0f}s')
    sites, D = dz.species(SP)
    y = dz.y
    M = ~np.isnan(D)
    rng = np.random.default_rng(20261222)
    sel = select_sites(D, M, y, rng)
    log(f'species {SP}: raw sites={len(sites)}, eligible selected={len(sel)}')
    Ds = np.nan_to_num(D[sel])
    Ms = M[sel].astype(np.float32)
    nsites = Ds.shape[0]
    yf = y.astype(np.float32)[:, None]
    T_before = float(tstat(Ds, Ms, yf)[0])

    # null distribution (label permutation)
    Y = np.empty((len(y), NPERM), dtype=np.float32)
    for k in range(NPERM):
        p_ = y.copy()
        rng.shuffle(p_)
        Y[:, k] = p_
    Tnull = tstat_chunked(Ds, Ms, Y)
    log(f'null done: T_before={T_before:.5f} null_p95={np.percentile(Tnull,95):.5f} ({time.time()-t0:.0f}s)')

    rows = []
    draws = []
    null95 = float(np.percentile(Tnull, 95))
    cidx = np.where(y == 1)[0]
    for f in FRACS:
        Ts = []
        ps = []
        for d in range(NDRAW):
            r = np.random.default_rng(int(round(f * 100000)) * 31 + d + 7)
            ninj = max(1, int(round(f * nsites)))
            inj = r.choice(nsites, ninj, replace=False)
            Dmod = Ds.copy()
            sub = Dmod[np.ix_(inj, cidx)]
            sub[Ms[np.ix_(inj, cidx)] > 0] = 2.0
            Dmod[np.ix_(inj, cidx)] = sub
            T_inj = float(tstat(Dmod, Ms, yf)[0])
            p_inj = (1 + int((Tnull >= T_inj).sum())) / (1 + NPERM)
            Ts.append(T_inj); ps.append(p_inj)
            draws.append(dict(species=SP, frac_injected=f, draw=d, n_sites_injected=ninj,
                              T_injected=T_inj, delta_f=np.sqrt(T_inj), perm_p=p_inj))
        Ts = np.array(Ts); ps = np.array(ps)
        rows.append(dict(species=SP, frac_injected=f, n_sites_injected=max(1, int(round(f * nsites))),
                         draws=NDRAW, T_median=round(float(np.median(Ts)), 6),
                         T_min=round(float(Ts.min()), 6), T_max=round(float(Ts.max()), 6),
                         delta_f_median=round(float(np.sqrt(np.median(Ts))), 4),
                         delta_f_min=round(float(np.sqrt(Ts.min())), 4),
                         delta_f_max=round(float(np.sqrt(Ts.max())), 4),
                         detection_frac_p05=round(float((ps < 0.05).sum()) / NDRAW, 2),
                         detection_frac_p01=round(float((ps < 0.01).sum()) / NDRAW, 2),
                         detection_frac_p001=round(float((ps < 0.001).sum()) / NDRAW, 2),
                         min_p=float(ps.min())))
        log(f'frac={f:.4g} sites_inj={max(1,int(round(f*nsites)))} T_med={np.median(Ts):.5f} '
            f'delta_f={np.sqrt(np.median(Ts)):.4f} det@0.05={rows[-1]["detection_frac_p05"]:.2f} '
            f'min_p={ps.min():.3g}')

    import pandas as pd
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(EXTRA, 'qin_positive_titration.tsv'), sep='\t', index=False)
    pd.DataFrame(draws).to_csv(os.path.join(EXTRA, 'qin_positive_titration_draws.tsv'), sep='\t', index=False)
    info = dict(species=SP, nperm=NPERM, draws=NDRAW, sites_used=int(nsites),
                samples=int(len(y)), cases=int((y == 1).sum()),
                ctrls=int((y == 0).sum()), T_before=T_before,
                null_p95_T=float(np.percentile(Tnull, 95)),
                null_p95_delta_f=float(np.sqrt(np.percentile(Tnull, 95))),
                seed=20261222)
    json.dump(info, open(os.path.join(EXTRA, 'qin_positive_titration.json'), 'w'), indent=1)
    # 保存 null 的抽样分位数供图用
    np.savetxt(os.path.join(EXTRA, 'qin_positive_titration_null_T.txt.gz'), Tnull, fmt='%.6g')
    log(f'DONE ({time.time()-t0:.0f}s)')


if __name__ == '__main__':
    main()
