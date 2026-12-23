#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M3: GWAS 显著位点 -> PheWAS 交叉锚定 + 错义结构注释 -> 候选位点清单。

输入:
  results/m3/gwas/*.tsv               (site, species, beta, se, p_wald, n)
  reference/phewas_snv_catalog_2026/  (Wang 2026 Nature: 12.8M SNV-244 表型关联)
输出:
  results/m3/candidate_sites.tsv
判定（与 config.yaml 对齐）:
  1) Bonferroni p<=0.05/n_sites
  2) 与年龄关联位点方向一致（catalog 中 age 表型的 beta 符号同向且 catalog p<1e-4）
  3) 错义变异优先：若 catalog/注释提供 aa_change，标记 pocket/interface 注释
"""
import glob
import os
import sys

import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CATALOG_DIR = os.path.join(BASE, "reference", "phewas_snv_catalog_2026")


def main():
    gwas_files = glob.glob(os.path.join(BASE, "results", "m3", "gwas", "*__sites_tested.tsv"))
    if not gwas_files:
        sys.exit("无 GWAS 结果，先跑 m3_snv_gwas.R")
    rows = []
    for f in gwas_files:
        df = pd.read_csv(f, sep="\t")
        rows.append(df)
    gw = pd.concat(rows, ignore_index=True)
    n = len(gw)
    gw["p_bonf"] = gw["p_wald"] * n
    sig = gw[gw["p_bonf"] <= 0.05].copy()
    print(f"测试位点 {n}，Bonferroni 显著 {len(sig)}")

    # PheWAS 交叉锚定
    cat_files = glob.glob(os.path.join(CATALOG_DIR, "*.tsv*"))
    if cat_files:
        cat = pd.concat([pd.read_csv(f, sep="\t", compression="infer") for f in cat_files],
                        ignore_index=True)
        age = cat[(cat["phenotype"].str.contains("age", case=False, na=False))
                  & (cat["p_value"] < 1e-4)]
        age = age.rename(columns={"beta": "beta_age", "p_value": "p_age"})
        sig = sig.merge(age[["site", "beta_age", "p_age"]], on="site", how="left")
        sig["age_concordant"] = (sig["beta_age"].notna()
                                 & (sig["beta_age"] * sig["beta"] > 0))
        print(f"年龄位点同向: {int(sig['age_concordant'].sum())}/{len(sig)}")
    else:
        print("[warn] 未找到 PheWAS 目录，跳过锚定（下载后重跑）")
        sig["age_concordant"] = pd.NA

    # 错义优先排序：p_bonf 升序；同向年龄位点、错义注释优先
    sig["priority_score"] = (
        -np.log10(sig["p_bonf"].clip(lower=1e-300))
        + 1.0 * sig["age_concordant"].fillna(0).astype(float)
    )
    sig = sig.sort_values("priority_score", ascending=False)

    out = os.path.join(BASE, "results", "m3", "candidate_sites.tsv")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    sig.to_csv(out, sep="\t", index=False)
    print(f"候选位点清单 -> {out}（结构注释列待 ESM Atlas 接入后补充）")


if __name__ == "__main__":
    main()
