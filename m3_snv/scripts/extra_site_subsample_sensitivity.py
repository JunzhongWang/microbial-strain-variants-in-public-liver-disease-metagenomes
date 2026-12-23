#!/usr/bin/env python3
# extra_site_subsample_sensitivity.py — 物种级 T 的位点抽样稳健性（诊断）
# 对 Qin top 物种：在 1:1 丰度匹配子集内
#   - 10 个不同随机种子的 4,000 位点子样本 → 观察 p 的波动
#   - 若位点总数不大，再用全部合位点跑一次（no subsample）
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from extra_common import (EXTRA, log, Dosage, load_cov, match_pairs, tstat, tstat_chunked)

NPERM = 20000
SP = ['102580', '101378', '103694', '101300', '100562', '102545']


def perm_p(Ds, Ms, y, nperm, seed):
    rng = np.random.default_rng(seed)
    yf = y.astype(np.float32)[:, None]
    Tobs = float(tstat(Ds, Ms, yf)[0])
    Y = np.empty((len(y), nperm), dtype=np.float32)
    for k in range(nperm):
        p_ = y.copy(); rng.shuffle(p_); Y[:, k] = p_
    Tn = tstat_chunked(Ds, Ms, Y)
    return Tobs, (1 + int((Tn >= Tobs).sum())) / (1 + nperm)


def main():
    t0 = time.time()
    dz = Dosage(); cov = load_cov()
    names, y = dz.cols, dz.y
    rows = []
    for s in SP:
        sites, D = dz.species(s)
        M = ~np.isnan(D)
        pairs = match_pairs(cov.get(s, {}), names, y)
        midx = np.array([x for p in pairs for x in p])
        ym = y[midx]
        Dm = D[:, midx]; Mm = M[:, midx]
        nc = Mm[:, ym == 1].sum(1); nk = Mm[:, ym == 0].sum(1)
        elig = np.where((nc >= 5) & (nk >= 5))[0]
        # 10 subsamples of 4000 (if eligible>4000) else all
        draw_ps, draw_Ts = [], []
        for sd in range(10):
            if len(elig) > 4000:
                rr = np.random.default_rng(1000 + sd * 7 + int(s))
                sel = rr.choice(elig, 4000, replace=False)
            else:
                sel = elig
            T, p = perm_p(np.nan_to_num(Dm[sel]), Mm[sel].astype(np.float32), ym, NPERM, 900 + sd)
            draw_Ts.append(T); draw_ps.append(p)
        rows.append(dict(species=s, pairs=len(pairs), sites_eligible=len(elig), n_subsample=len(sel),
                         T_sd_median=round(float(np.median(draw_Ts)), 6),
                         T_sd_min=round(float(min(draw_Ts)), 6), T_sd_max=round(float(max(draw_Ts)), 6),
                         p_median=round(float(np.median(draw_ps)), 5),
                         p_min=round(float(min(draw_ps)), 5), p_max=round(float(max(draw_ps)), 5),
                         frac_p_lt_00185=float(np.mean(np.array(draw_ps) < 0.05 / 27))))
        log(f'{s}: eligible={len(elig)} p across 10 draws: median={np.median(draw_ps):.5g} '
            f'range=({min(draw_ps):.4g},{max(draw_ps):.4g}) [{time.time()-t0:.0f}s]')
    pd.DataFrame(rows).to_csv(os.path.join(EXTRA, 'qin_site_subsample_sensitivity.tsv'), sep='\t', index=False)
    log('DONE')


if __name__ == '__main__':
    main()
