#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
M3 路线 1：物种级 SNV 聚合分析 + 丰度增量检验
=============================================
科学问题：菌群基因组层面变异（株系多样性/SNV）能否在物种丰度之外
         额外解释肝病状态（"丰度正常但 SNV 异常"）。

三个分析模块：
  A. 物种内多样性特征 × 肝病（逐物种 BH-FDR 校正）
     特征（每样本×每物种）：
       - pi        核苷酸多样性 π = mean(2f(1-f))，f=位点 alt 剂量（0-1）
       - poly_frac 多态位点比例（0.1<=f<=0.9 的位点占比）→ 株系混合度
       - burden    平均 alt 剂量（携带株系 vs 参考的偏离）
  B. 增量预测检验（M3 论文核心）
       M1 = 丰度（物种 log 覆盖度）+ 协变量（age/sex/bmi 可用时）
       M2 = M1 + 菌株特征（π/poly_frac，跨所有可检物种）
       ΔAUC（bootstrap 95%CI）+ 似然比检验（M2 vs M1 嵌套模型近似，
       用 LR on logistic 重新拟合）
  C. 结果表输出（TSV），含物种名映射。

用法（Qin 主队列）：
  python3 m3_route1_analysis.py \
    --cov species_cov.tsv --samplesheet qin_samplesheet.tsv \
    --species-map species_taxonomy_ext.tsv --cohort Qin2014 --out out_route1/
  （Loomba 复制队列同参数换输入；剂量矩阵直接用 parsed/ 时加 --dosage-dir）

输入格式：
  species_cov.tsv: 列 = sample_id + 各物种覆盖度（GT-Pro matrix/species_cov.tsv）
  samplesheet:     列含 sample_id(=run_id), outcome_binary, [age, sex, bmi]
  dosage(可选):    parsed/<run>.dos.tsv.gz 行 = "species|pos|ref>alt\\tdosage\\tcov"
"""
import argparse, glob, gzip, json, os, sys, math
import numpy as np
import pandas as pd

MIN_COV = 3.0        # 位点进入株系特征的最低覆盖度
MIN_SITES = 200      # 物种进入检验的最低位点数（样本内）
MIN_CARRIER = 15     # 物种进入检验的最低携带样本数
PI_SITES_MAX = 5000  # 每物种随机抽取计算 π 的位点上限（加速）
RNG = np.random.default_rng(20261118)


def log(msg):
    print(f"[{__import__('time').strftime('%H:%M:%S')}] {msg}", flush=True)


def load_cov(cov_path):
    """物种覆盖度表：sample × species(列)。返回 (samples_df, species_ids)。"""
    df = pd.read_csv(cov_path, sep='\t', index_col=0)
    # 若存在重复表头行（拼接产物），去重
    df = df[~df.index.astype(str).str.contains('sample', case=False, na=False)]
    df = df.groupby(level=0).first()
    df.columns = [c.split('|')[0].strip() for c in df.columns]
    agg = df.groupby(level=0, axis=1).first() if df.columns.duplicated().any() else df
    return agg


def load_dosage(dosage_dir, samples, species_ids):
    """从 parsed/*.dos.tsv.gz 读 alt 剂量，只保留 cov 表中出现过的样本。
    返回 {species_id: DataFrame[sample × site]}（稀疏物种跳过）。"""
    out = {}
    files = sorted(glob.glob(os.path.join(dosage_dir, '*.dos.tsv.gz')))
    log(f"dosage files: {len(files)}")
    buf = {}
    for fp in files:
        run = os.path.basename(fp).replace('.dos.tsv.gz', '')
        if run not in samples:
            continue
        with gzip.open(fp, 'rt') as f:
            for line in f:
                p = line.rstrip('\n').split('\t')
                sp = p[0].split('|')[0]
                if sp not in species_ids:
                    continue
                try:
                    d = float(p[1]); c = float(p[2])
                except (ValueError, IndexError):
                    continue
                if c < MIN_COV or d < 0 or d > 1:
                    continue
                buf.setdefault(sp, {}).setdefault(run, []).append(d)
    for sp, d in buf.items():
        out[sp] = pd.DataFrame(d)
        if len(out[sp]) < MIN_CARRIER or out[sp].shape[1] < MIN_SITES:
            del out[sp]
    log(f"species with usable dosage: {len(out)}")
    return out


def strain_features(mat):
    """样本×位点 alt 剂量矩阵 → 每样本特征 (pi, poly_frac, burden, n_sites)。"""
    n = mat.shape[1]
    pi = (2 * mat * (1 - mat)).mean(axis=1)
    poly = ((mat >= 0.1) & (mat <= 0.9)).mean(axis=1)
    burden = mat.mean(axis=1)
    return pd.DataFrame({'pi': pi, 'poly_frac': poly, 'burden': burden,
                         'n_sites': n})


def fit_logit(X, y):
    """稳健 logistic：先 statsmodels，失败回退 sklearn L2。"""
    try:
        import statsmodels.api as sm
        m = sm.Logit(y, sm.add_constant(X)).fit(disp=0, maxiter=200)
        return m
    except Exception:
        from sklearn.linear_model import LogisticRegression
        lr = LogisticRegression(C=1.0, max_iter=2000).fit(X, y)
        class _P:
            def predict(self, Z):
                Z = np.asarray(Z, float)
                return lr.predict_proba(Z)[:, 1]
            def llf(self, X_, y_):
                p = np.clip(self.predict(X_), 1e-9, 1 - 1e-9)
                return float(np.sum(y_ * np.log(p) + (1 - y_) * np.log(1 - p)))
        return _P()


def auc(y, p):
    from sklearn.metrics import roc_auc_score
    return roc_auc_score(y, p)


def module_a(cov, dosage, meta, spmap):
    """逐物种株系特征 ~ 肝病，控制丰度+协变量；BH-FDR。"""
    from scipy import stats
    rows = []
    log(f"module A: {len(dosage)} species")
    for i, (sp, mat) in enumerate(sorted(dosage.items())):
        feats = strain_features(mat)
        spcov = np.log10(cov.loc[feats.index, sp].clip(lower=1e-4) + 1)
        df = meta.loc[feats.index].copy()
        y = df['outcome_binary'].astype(float).values
        if len(set(y)) < 2 or len(y) < 40:
            continue
        Xc = pd.DataFrame({'log_abund': spcov.values})
        for c in ('age', 'bmi'):
            if c in df and df[c].notna().all():
                Xc[c] = df[c].astype(float).values
        if 'sex' in df and df['sex'].isin(['male', 'female']).all():
            Xc['sex_m'] = (df['sex'] == 'male').astype(int).values
        for feat in ('pi', 'poly_frac', 'burden'):
            X = Xc.copy(); X[feat] = feats[feat].values
            m0 = fit_logit(Xc.values, y)
            m1 = fit_logit(X.values, y)
            p1 = m1.predict(X.values)
            lr = 2 * (m1.llf - m0.llf) if hasattr(m1, 'llf') else np.nan
            pv = stats.chi2.sf(lr, 1) if np.isfinite(lr) else np.nan
            rows.append({'species_id': sp,
                         'species_name': spmap.get(sp, sp),
                         'feature': feat, 'n': int(len(y)),
                         'n_sites': int(mat.shape[1]),
                         'cases': int(y.sum()),
                         'lr_stat': round(lr, 3) if np.isfinite(lr) else '',
                         'p_lrt': pv,
                         'auc_with': round(auc(y, p1), 3)})
        if (i + 1) % 20 == 0:
            log(f"  tested {i+1}/{len(dosage)}")
    res = pd.DataFrame(rows)
    for feat, g in res.groupby('feature'):
        valid = g['p_lrt'].dropna()
        bh = pd.Series(stats.false_discovery_control(valid.values)
                       if hasattr(stats, 'false_discovery_control')
                       else _bh(valid.values), index=valid.index)
        res.loc[valid.index, 'p_bh'] = bh
    return res


def _bh(p):
    p = np.asarray(p, float); n = len(p)
    o = np.argsort(p); ps = p[o]
    q = np.minimum.accumulate((ps * n / np.arange(1, n + 1))[::-1])[::-1]
    out = np.empty(n); out[o] = np.clip(q, 0, 1)
    return out


def module_b(cov, dosage, meta, n_boot=500):
    """增量预测：M1(丰度+协变量) vs M1+菌株特征(π,poly_frac)。"""
    from sklearn.metrics import roc_auc_score
    feats_all, sp_list = [], []
    for sp, mat in sorted(dosage.items()):
        f = strain_features(mat)[['pi', 'poly_frac']]
        f.columns = [f'{sp}|pi', f'{sp}|poly']
        feats_all.append(f); sp_list.append(sp)
    F = pd.concat(feats_all, axis=1)
    # 丰度：log 覆盖度，取方差前 50 物种 + 前 3 个 PC
    logcov = np.log10(cov.loc[F.index].clip(lower=1e-4) + 1)
    top = logcov.var().sort_values(ascending=False).head(50).index
    Xa = logcov[top].values
    from sklearn.decomposition import PCA
    pcs = PCA(n_components=3).fit_transform(logcov.values)
    df = meta.loc[F.index]
    Xc = [pcs]
    for c in ('age', 'bmi'):
        if c in df and df[c].notna().all():
            Xc.append(df[c].astype(float).values[:, None])
    if 'sex' in df and df['sex'].isin(['male', 'female']).all():
        Xc.append((df['sex'] == 'male').astype(int).values[:, None])
    Xc = np.hstack(Xc)
    y = df['outcome_binary'].astype(float).values
    X1 = np.hstack([Xc, Xa])
    X2 = np.hstack([X1, F.values])
    m1, m2 = fit_logit(X1, y), fit_logit(X2, y)
    a1, a2 = auc(y, m1.predict(X1)), auc(y, m2.predict(X2))
    # bootstrap ΔAUC CI + LR
    d = np.zeros(n_boot)
    for b in range(n_boot):
        idx = RNG.choice(len(y), len(y), replace=True)
        if len(set(y[idx])) < 2:
            d[b] = np.nan; continue
        try:
            b1 = fit_logit(X1[idx], y[idx]); b2 = fit_logit(X2[idx], y[idx])
            d[b] = auc(y[idx], b2.predict(X2[idx])) - auc(y[idx], b1.predict(X1[idx]))
        except Exception:
            d[b] = np.nan
    from scipy import stats
    lr = 2 * (m2.llf - m1.llf) if hasattr(m2, 'llf') else np.nan
    pv = stats.chi2.sf(lr, F.shape[1]) if np.isfinite(lr) else np.nan
    return {'cohort': meta.attrs.get('cohort', ''),
            'n': int(len(y)), 'n_species_strain': len(sp_list),
            'auc_abundance': round(a1, 3), 'auc_abund_plus_strain': round(a2, 3),
            'delta_auc': round(a2 - a1, 4),
            'delta_auc_ci95': [round(np.nanpercentile(d, 2.5), 4),
                               round(np.nanpercentile(d, 97.5), 4)],
            'lr_stat': round(lr, 2) if np.isfinite(lr) else '',
            'p_lr': pv}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--cov', required=True, help='species_cov.tsv')
    ap.add_argument('--samplesheet', required=True)
    ap.add_argument('--dosage-dir', default=None, help='parsed/*.dos.tsv.gz 目录')
    ap.add_argument('--species-map', required=True, help='GT-Pro species_taxonomy_ext.tsv')
    ap.add_argument('--cohort', default='cohort')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)

    cov = load_cov(a.cov)
    ss = pd.read_csv(a.samplesheet, sep='\t', dtype=str)
    # 路线1 用 primary 样本（多 run 取碱基最大）：
    if 'primary' in ss.columns:
        ss = ss[ss['primary'] == 'yes']
    ss['sample_id'] = ss['sample_id'] if 'sample_id' in ss else ss['run_id']
    ss = ss.set_index('run_id' if 'run_id' in ss.columns else 'sample_id')
    common = cov.index.intersection(ss.index)
    cov, ss = cov.loc[common], ss.loc[common]
    ss.attrs['cohort'] = a.cohort
    log(f"samples with cov+meta: {len(common)}; cases={int(ss.outcome_binary.astype(float).sum())}")

    spmap = {}
    for line in open(a.species_map):
        p = line.rstrip('\n').split('\t')
        if len(p) >= 3:
            tax = p[2].split(';')[-1].replace('s__', '')
            spmap[p[1]] = tax

    dosage = (load_dosage(a.dosage_dir, set(common), set(cov.columns))
              if a.dosage_dir else {})
    if not dosage:
        log("WARN: 无 dosage 目录 —— 模块 A/B 需要 parsed 剂量文件")

    res_a = module_a(cov, dosage, ss, spmap) if dosage else None
    if res_a is not None:
        res_a.to_csv(os.path.join(a.out, f'{a.cohort}_species_strain_assoc.tsv'),
                     sep='\t', index=False)
        sig = res_a[(res_a.get('p_bh', 1) < 0.05)]
        log(f"module A: {len(res_a)} tests, BH-sig: {len(sig)}")
    inc = module_b(cov, dosage, ss) if dosage else None
    if inc:
        with open(os.path.join(a.out, f'{a.cohort}_increment.json'), 'w') as f:
            json.dump(inc, f, indent=2, ensure_ascii=False)
        log(f"module B: ΔAUC={inc['delta_auc']} CI={inc['delta_auc_ci95']} p={inc['p_lr']}")


if __name__ == '__main__':
    main()
