#!/usr/bin/env python3
# extra_covariate_adjust.py — 点6：Qin 物种级统计的协变量敏感性分析
# 在 qin_fst_abund 的 1:1 丰度匹配子集内，分别用
#   (a) 简单标签置换 (unstratified) 与 (b) sex × age(中位) × BMI(中位) 层内标签置换 (stratified)
# 构造 20,000 次零分布，比较 p 值；并报告匹配子集内的协变量标准化均值差 (SMD)
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from extra_common import (BASE, EXTRA, log, Dosage, load_cov, match_pairs,
                          select_sites, tstat, tstat_chunked, tstat_signed, QIN20K)

NPERM = 20000


def strata_labels(meta_subset, ym):
    sex = np.array([m['sex'] == 'male' for m in meta_subset], dtype=int)
    age = np.array([m['age'] for m in meta_subset], dtype=float)
    bmi = np.array([m['bmi'] for m in meta_subset], dtype=float)
    a = (age > np.median(age)).astype(int)
    b = (bmi > np.median(bmi)).astype(int)
    st = sex * 4 + a * 2 + b
    return st, sex, age, bmi


def smd_cov(meta_subset, ym):
    out = {}
    for key, arr, fn in [('age', 'age', lambda m: m['age']),
                         ('bmi', 'bmi', lambda m: m['bmi']),
                         ('male', 'sex', lambda m: 1.0 if m['sex'] == 'male' else 0.0)]:
        v = np.array([fn(m) for m in meta_subset], dtype=float)
        v1, v0 = v[ym == 1], v[ym == 0]
        s = np.sqrt((v1.var(ddof=1) + v0.var(ddof=1)) / 2)
        out['smd_' + key] = float((v1.mean() - v0.mean()) / s) if s > 0 else float('nan')
    return out


def perm_stratified(ym, st, nperm, rng):
    Y = np.empty((len(ym), nperm), dtype=np.float32)
    idx_by = [np.where(st == v)[0] for v in np.unique(st)]
    for k in range(nperm):
        p_ = ym.copy()
        for idx in idx_by:
            if len(idx) > 1:
                p_[idx] = ym[rng.permutation(idx)]
        Y[:, k] = p_
    return Y


def main():
    t0 = time.time()
    dz = Dosage()
    cov = load_cov()
    blocks = pd.read_csv(os.path.join(BASE, 'results/v15_20261222/canon/qin_species.tsv'), sep='\t')
    target = blocks['species'].astype(str).tolist()
    q20 = pd.read_csv(QIN20K, sep='\t', dtype={'species': str}).set_index('species')
    log(f'loaded: {dz.D.shape}, target species={len(target)}')

    rows = []
    for si, s in enumerate(target):
        sites, D = dz.species(s)
        M = ~np.isnan(D)
        names, y = dz.cols, dz.y
        pairs = match_pairs(cov.get(s, {}), names, y)
        if len(pairs) < 20:
            log(f'{s}: pairs={len(pairs)} -> skip')
            continue
        midx = np.array([x for p in pairs for x in p])
        ym = y[midx]
        meta_sub = [dz.meta[i] for i in midx]
        Dm = D[:, midx]
        Mm = M[:, midx]

        rng = np.random.default_rng(20261222 + si)
        sel = select_sites(Dm, Mm, ym, rng)
        if len(sel) < 50:
            log(f'{s}: sites={len(sel)} -> skip')
            continue
        Ds = np.nan_to_num(Dm[sel])
        Ms = Mm[sel].astype(np.float32)
        yf = ym.astype(np.float32)[:, None]
        T_obs = float(tstat(Ds, Ms, yf)[0])
        d_obs = float(tstat_signed(Ds, Ms, yf)[0])

        # unstratified null
        rng1 = np.random.default_rng(111)
        Yr = np.empty((len(ym), NPERM), dtype=np.float32)
        for k in range(NPERM):
            p_ = ym.copy()
            rng1.shuffle(p_)
            Yr[:, k] = p_
        Tr = tstat_chunked(Ds, Ms, Yr)
        p_un = (1 + int((Tr >= T_obs).sum())) / (1 + NPERM)

        # stratified null
        st, sex, age, bmi = strata_labels(meta_sub, ym)
        rng2 = np.random.default_rng(222)
        Ys = perm_stratified(ym, st, NPERM, rng2)
        Ts = tstat_chunked(Ds, Ms, Ys)
        p_st = (1 + int((Ts >= T_obs).sum())) / (1 + NPERM)

        sm = smd_cov(meta_sub, ym)
        row = dict(species=s, matched_pairs=len(pairs), sites_used=int(len(sel)),
                   T_obs=round(T_obs, 6), sqrt_T_obs=round(np.sqrt(T_obs), 5),
                   d_signed=round(d_obs, 5),
                   p_unstrat_20k=p_un, p_stratified_cov_20k=p_st,
                   p_qin20k_reference=float(q20.loc[s, 'perm_p']) if s in q20.index else np.nan,
                   n_strata=int(len(np.unique(st))),
                   null_p95_unstrat=round(float(np.percentile(Tr, 95)), 6),
                   null_p95_strat=round(float(np.percentile(Ts, 95)), 6),
                   **{k: round(v, 3) for k, v in sm.items()})
        rows.append(row)
        log(f'{s}: pairs={len(pairs)} sites={len(sel)} T={T_obs:.4f} p_un={p_un:.4g} p_strat={p_st:.4g} '
            f'(ref20k={row["p_qin20k_reference"]:.4g}) [{time.time()-t0:.0f}s]')

    df = pd.DataFrame(rows).sort_values('p_stratified_cov_20k')
    df.to_csv(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.tsv'), sep='\t', index=False)
    info = dict(nperm=NPERM, n_species=len(df),
                n_p_unstrat_lt05=int((df.p_unstrat_20k < 0.05).sum()),
                n_p_strat_lt05=int((df.p_stratified_cov_20k < 0.05).sum()),
                n_p_ref_lt05=int((df.p_qin20k_reference < 0.05).sum()),
                spearman_p=np.round(float(df[['p_unstrat_20k', 'p_stratified_cov_20k']].corr(method='spearman').iloc[0, 1]), 3))
    json.dump(info, open(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.json'), 'w'), indent=1)
    log('DONE ' + json.dumps(info))


if __name__ == '__main__':
    main()
