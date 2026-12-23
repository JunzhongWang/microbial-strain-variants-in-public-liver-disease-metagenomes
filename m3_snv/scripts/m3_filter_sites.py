#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M3: GT-Pro 输出 -> 位点过滤（流行率>10%, MAF>5%, 双等位）-> 剂量矩阵（样本 x 位点）。

用法: python3 m3_filter_sites.py <study_id> [--metadata samplesheet.tsv]
输入: results/m3/<study_id>/gtpro/*.tsv (GT-Pro 每样本位点表)
输出: results/m3/dosage/<study_id>__dosage.tsv(.gz) + <study_id>__site_qc.tsv
"""
import argparse
import glob
import os
import sys

import numpy as np
import pandas as pd

MIN_PREV = 0.10
MIN_MAF = 0.05


def load_gtpro(path):
    """GT-Pro TSV -> DataFrame [sample, species, contig, pos, ref, alt, ad_ref, ad_alt]"""
    df = pd.read_csv(path, sep="\t", compression="infer")
    df.columns = [c.lower() for c in df.columns]
    df["sample"] = os.path.basename(path).rsplit(".", 1)[0]
    return df


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("study")
    ap.add_argument("--base", default=os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    ap.add_argument("--min-prevalence", type=float, default=MIN_PREV)
    ap.add_argument("--min-maf", type=float, default=MIN_MAF)
    args = ap.parse_args()

    gt_dir = os.path.join(args.base, "results", "m3", args.study, "gtpro")
    files = sorted(glob.glob(os.path.join(gt_dir, "*.tsv")))
    if not files:
        sys.exit(f"无 GT-Pro 输出: {gt_dir}")
    print(f"{args.study}: {len(files)} 样本")

    frames = [load_gtpro(f) for f in files]
    long = pd.concat(frames, ignore_index=True)

    # 双等位过滤：GT-Pro 已按面板等位输出，此处保守保留 ref/alt 二元位点
    long = long[long["alt"].notna() & (long["alt"] != long["ref"])]

    # 剂量 = alt 深度 / (ref+alt)，缺失=NaN（不填 0，避免稀释流行率）
    dp = long.get("ad_ref", pd.Series([np.nan] * len(long))) + long.get("ad_alt", pd.Series([np.nan] * len(long)))
    long["dosage"] = long["ad_alt"] / dp.replace(0, np.nan)
    long["site"] = long["species"].astype(str) + "|" + long["contig"].astype(str) + ":" + long["pos"].astype(str) + long["ref"].astype(str) + ">" + long["alt"].astype(str)

    # MAF 与流行率（按有基因型的样本计）
    grp = long.dropna(subset=["dosage"]).groupby("site")["dosage"]
    qc = pd.DataFrame({
        "n_genotyped": grp.size(),
        "prevalence": grp.apply(lambda s: (s > 0).mean()),   # alt 携带率
        "maf": grp.apply(lambda s: min(s.mean(), 1 - s.mean())),
    })
    keep = qc[(qc["prevalence"] >= args.min_prevalence) & (qc["maf"] >= args.min_maf)].index
    qc["pass_filter"] = qc.index.isin(keep)
    print(f"位点: {len(qc)} 总数 -> {len(keep)} 通过过滤 (prev>={args.min_prevalence}, MAF>={args.min_maf})")

    wide = long[long["site"].isin(keep)].pivot_table(
        index="sample", columns="site", values="dosage", aggfunc="mean")

    out_dir = os.path.join(args.base, "results", "m3", "dosage")
    os.makedirs(out_dir, exist_ok=True)
    wide.to_csv(os.path.join(out_dir, f"{args.study}__dosage.tsv.gz"), compression="gzip")
    qc.to_csv(os.path.join(out_dir, f"{args.study}__site_qc.tsv"), sep="\t")
    print(f"剂量矩阵: {wide.shape[0]} 样本 x {wide.shape[1]} 位点 -> {out_dir}/{args.study}__dosage.tsv.gz")


if __name__ == "__main__":
    main()
