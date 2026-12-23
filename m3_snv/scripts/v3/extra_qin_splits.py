#!/usr/bin/env python3
# extra_qin_splits.py — 点2（Qin 部分）：技术结构量化 + 队列内复现检验
#   A. 批次/技术结构：样本编码前缀 × 结局、run 号顺序 × 结局（块卡方、AUC）、Discovery/Validation × 结局
#   B. Discovery vs Validation 两个设计子集：各自做 1:1 丰度匹配 + 20,000 次置换
#   C. 匹配对的随机对半（R=20 次）：每半 2,000 次置换，看半间 T 秩相关、方向一致率、top8 复现率
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, spearmanr
from extra_common import (BASE, EXTRA, log, Dosage, load_cov, load_meta, match_pairs,
                          select_sites, tstat, tstat_chunked, tstat_signed, QIN20K)

NPERM_SUBSET = 20000
R_SPLITS = 20
NPERM_HALF = 2000


def batch_structure():
    q = pd.read_csv(os.path.join(BASE, 'metadata/qin_samplesheet.tsv'), sep='\t')
    q = q[q.primary == 'yes'].reset_index(drop=True)
    q['prefix'] = q.sample_code.str.extract(r'^([A-Z]+)')
    q['run_n'] = q.run_id.str.extract(r'(\d+)').astype(int)
    q = q.sort_values('run_n').reset_index(drop=True)
    out = dict(n=len(q), cases=int((q.outcome_binary == 1).sum()), ctrls=int((q.outcome_binary == 0).sum()))
    out['prefix_table'] = pd.crosstab(q.prefix, q.outcome_binary).to_dict()
    out['subset_table'] = pd.crosstab(q['subset'], q.outcome_binary).to_dict()
    out['prefix_by_subset'] = pd.crosstab(q.prefix, q['subset']).to_dict()
    out['run_median_case'] = int(q[q.outcome_binary == 1].run_n.median())
    out['run_median_ctrl'] = int(q[q.outcome_binary == 0].run_n.median())
    blk = q.index // 40
    tab = pd.crosstab(blk, q.outcome_binary)
    out['block_table'] = {str(k): [int(r.get(0, 0)), int(r.get(1, 0))] for k, r in tab.iterrows()}
    out['block_chi2_p'] = float(chi2_contingency(tab)[1])
    # AUC of run_n predicting outcome
    r1 = q[q.outcome_binary == 1].run_n.to_numpy()
    r0 = q[q.outcome_binary == 0].run_n.to_numpy()
    auc = np.mean([(a > b) + 0.5 * (a == b) for a in r1 for b in r0])
    out['run_auc'] = float(auc)
    # subset-specific run-number separation
    sub_stats = {}
    for sname in ['Discovery', 'Validation']:
        qs = q[q['subset'] == sname]
        a1 = qs[qs.outcome_binary == 1].run_n
        a0 = qs[qs.outcome_binary == 0].run_n
        sub_stats[sname] = dict(case_median=int(a1.median()), ctrl_median=int(a0.median()),
                                case_min=int(a1.min()), ctrl_max=int(a0.max()))
    out['subset_run_stats'] = sub_stats
    json.dump(out, open(os.path.join(EXTRA, 'qin_batch_structure.json'), 'w'), indent=1, default=str)
    return out


def main():
    t0 = time.time()
    bs = batch_structure()
    log('batch structure: block_chi2_p=%.3g run_auc=%.3f' % (bs['block_chi2_p'], bs['run_auc']))

    dz = Dosage()
    cov = load_cov()
    names, y = dz.cols, dz.y
    meta = dz.meta
    blocks = pd.read_csv(os.path.join(BASE, 'results/v3_20261223/ec2/qin_lmm_v3_blocks_summary.tsv'), sep='\t')
    target = blocks['species'].astype(str).tolist()
    q20 = pd.read_csv(QIN20K, sep='\t', dtype={'species': str}).set_index('species')
    top8 = q20[q20.perm_p < 0.05].index.tolist()
    log(f'target={len(target)} top8={top8}')

    rows_sub = []      # Discovery / Validation
    rows_half = []     # random split-half

    for si, s in enumerate(target):
        sites, D = dz.species(s)
        M = ~np.isnan(D)
        # ---------- B: Discovery vs Validation ----------
        for sub in ['Discovery', 'Validation']:
            smask = np.array([m['subset'] == sub for m in meta])
            names_s = [n for n, k in zip(names, smask) if k]
            y_s = y[smask]
            D_s = D[:, smask]
            pairs = match_pairs(cov.get(s, {}), names_s, y_s)
            if len(pairs) < 20:
                rows_sub.append(dict(species=s, subset=sub, n_samples=len(y_s), pairs=len(pairs),
                                     sites_used=0, T_obs=np.nan, sqrt_T=np.nan, d_signed=np.nan,
                                     perm_p_20k=np.nan))
                continue
            midx = np.array([x for p in pairs for x in p])
            ym = y_s[midx]
            Dm = D_s[:, midx]
            Mm = (~np.isnan(Dm))
            rng = np.random.default_rng(30000 + si * 2 + (sub == 'Validation'))
            sel = select_sites(Dm, Mm, ym, rng)
            if len(sel) < 50:
                rows_sub.append(dict(species=s, subset=sub, n_samples=len(y_s), pairs=len(pairs),
                                     sites_used=len(sel), T_obs=np.nan, sqrt_T=np.nan, d_signed=np.nan,
                                     perm_p_20k=np.nan))
                continue
            Ds = np.nan_to_num(Dm[sel])
            Ms = Mm[sel].astype(np.float32)
            yf = ym.astype(np.float32)[:, None]
            T_obs = float(tstat(Ds, Ms, yf)[0])
            d_sig = float(tstat_signed(Ds, Ms, yf)[0])
            Y = np.empty((len(ym), NPERM_SUBSET), dtype=np.float32)
            for k in range(NPERM_SUBSET):
                p_ = ym.copy()
                rng.shuffle(p_)
                Y[:, k] = p_
            Tn = tstat_chunked(Ds, Ms, Y)
            p_ = (1 + int((Tn >= T_obs).sum())) / (1 + NPERM_SUBSET)
            rows_sub.append(dict(species=s, subset=sub, n_samples=len(y_s), pairs=len(pairs),
                                 sites_used=int(len(sel)), T_obs=round(T_obs, 6),
                                 sqrt_T=round(np.sqrt(T_obs), 5), d_signed=round(d_sig, 5),
                                 perm_p_20k=p_))
        # ---------- C: random split-half of matched pairs ----------
        pairs = match_pairs(cov.get(s, {}), names, y)
        if len(pairs) < 20:
            continue
        pair_arr = np.array(pairs)
        midx = pair_arr.reshape(-1)
        ym0 = y[midx]
        Dm = D[:, midx]
        Mm = ~np.isnan(Dm)
        rng = np.random.default_rng(40000 + si)
        sel = select_sites(Dm, Mm, ym0, rng)
        if len(sel) < 50:
            continue
        Ds = np.nan_to_num(Dm[sel])
        Ms = Mm[sel].astype(np.float32)
        yf0 = ym0.astype(np.float32)[:, None]
        T_full = float(tstat(Ds, Ms, yf0)[0])
        # columns within midx order: pairs flattened as [case0, ctrl0, case1, ctrl1, ...]
        P = len(pairs)
        col_case = np.where(ym0 == 1)[0]
        col_ctrl = np.where(ym0 == 0)[0]
        nA = P // 2
        for r in range(R_SPLITS):
            rngs = np.random.default_rng(50000 + si * 100 + r)
            ordr = rngs.permutation(P)
            for half, take in [('A', ordr[:nA]), ('B', ordr[nA:])]:
                cols = np.concatenate([col_case[take], col_ctrl[take]])
                ym = ym0[cols]
                Dh = Ds[:, cols]
                Mh = Ms[:, cols]
                # keep only sites with >=5 called per group in this half
                ok = (Dh.shape[0] > 0)
                Th = float(tstat(Dh, Mh, ym.astype(np.float32)[:, None])[0])
                dh = float(tstat_signed(Dh, Mh, ym.astype(np.float32)[:, None])[0])
                rngp = np.random.default_rng(60000 + si * 100 + r)
                Yh = np.empty((len(ym), NPERM_HALF), dtype=np.float32)
                for k in range(NPERM_HALF):
                    p_ = ym.copy()
                    rngp.shuffle(p_)
                    Yh[:, k] = p_
                Tn = tstat_chunked(Dh, Mh, Yh)
                ph = (1 + int((Tn >= Th).sum())) / (1 + NPERM_HALF)
                rows_half.append(dict(species=s, split=r, half=half, pairs=len(take),
                                      T_obs=round(Th, 6), sqrt_T=round(np.sqrt(Th), 5),
                                      d_signed=round(dh, 5), perm_p_2k=ph))
        log(f'{s}: pairs={P} full_T={T_full:.4f} [{time.time()-t0:.0f}s]')

    df_sub = pd.DataFrame(rows_sub)
    df_sub.to_csv(os.path.join(EXTRA, 'qin_split_discovery_validation.tsv'), sep='\t', index=False)
    df_half = pd.DataFrame(rows_half)
    df_half.to_csv(os.path.join(EXTRA, 'qin_split_half.tsv'), sep='\t', index=False)

    # ---------- summaries ----------
    sumd = {}
    # Discovery vs Validation: overlap, direction concordance (robust to empty subsets)
    subD = df_sub[df_sub.subset == 'Discovery'].set_index('species')
    subV = df_sub[df_sub.subset == 'Validation'].set_index('species')
    common = [x for x in subD.index.intersection(subV.index)
              if np.isfinite(subD.loc[x, 'd_signed']) and np.isfinite(subV.loc[x, 'd_signed'])]
    sumd['n_species_tested_both'] = int(len(common))
    sumd['n_species_discovery_any'] = int(np.isfinite(subD['d_signed']).sum())
    sumd['n_species_validation_any'] = int(np.isfinite(subV['d_signed']).sum())
    if len(common) > 0:
        dA = subD.loc[common, 'd_signed']
        dB = subV.loc[common, 'd_signed']
        sumd['dir_concordance_discovery_validation'] = float((np.sign(dA) == np.sign(dB)).mean())
        sumd['spearman_T_discovery_validation'] = float(spearmanr(subD.loc[common, 'T_obs'], subV.loc[common, 'T_obs']).correlation)
        sumd['n_discovery_p05'] = int((subD.loc[common, 'perm_p_20k'] < 0.05).sum())
        sumd['n_validation_p05'] = int((subV.loc[common, 'perm_p_20k'] < 0.05).sum())
        sumd['n_p05_both'] = int(((subD.loc[common, 'perm_p_20k'] < 0.05) & (subV.loc[common, 'perm_p_20k'] < 0.05)).sum())
        t8 = [x for x in top8 if x in common]
        sumd['top8_in_both'] = t8
        sumd['top8_dir_concordant'] = int((np.sign(dA[t8]) == np.sign(dB[t8])).sum())
        sumd['top8_discovery_p05'] = int((subD.loc[t8, 'perm_p_20k'] < 0.05).sum())
        sumd['top8_validation_p05'] = int((subV.loc[t8, 'perm_p_20k'] < 0.05).sum())
    # random split-half
    if len(df_half):
        rhos = []
        sign_match = []
        p05both = []
        top8_any = []
        for r in range(R_SPLITS):
            A = df_half[(df_half.split == r) & (df_half.half == 'A')].set_index('species')
            B = df_half[(df_half.split == r) & (df_half.half == 'B')].set_index('species')
            common = A.index.intersection(B.index)
            rhos.append(float(spearmanr(A.loc[common, 'T_obs'], B.loc[common, 'T_obs']).correlation))
            sign_match.append(float((np.sign(A.loc[common, 'd_signed']) == np.sign(B.loc[common, 'd_signed'])).mean()))
            p05both.append([int((A.loc[common, "perm_p_2k"] < 0.05).sum()),
                            int((B.loc[common, "perm_p_2k"] < 0.05).sum()),
                            int(((A.loc[common, "perm_p_2k"] < 0.05) & (B.loc[common, "perm_p_2k"] < 0.05)).sum())])
            t8c = [x for x in top8 if x in common]
            top8_any.append([len(t8c),
                             int((A.loc[t8c, 'perm_p_2k'] < 0.05).sum()),
                             int((B.loc[t8c, 'perm_p_2k'] < 0.05).sum()),
                             int((np.sign(A.loc[t8c, 'd_signed']) == np.sign(B.loc[t8c, 'd_signed'])).sum())])
        sumd['split_half_R'] = R_SPLITS
        sumd['split_half_mean_spearman_T'] = float(np.mean(rhos))
        sumd['split_half_spearman_T_range'] = [float(np.min(rhos)), float(np.max(rhos))]
        sumd['split_half_mean_sign_concordance'] = float(np.mean(sign_match))
        sumd['split_half_p05_counts_mean_AB_both'] = np.mean(p05both, 0).tolist()
        sumd['split_half_top8_mean_n_A_p05_B_p05_A&B_p05_dirconc'] = np.mean(top8_any, 0).tolist()
    json.dump(sumd, open(os.path.join(EXTRA, 'qin_splits_summary.json'), 'w'), indent=1)
    log('DONE ' + json.dumps(sumd, default=str)[:800])


if __name__ == '__main__':
    main()
