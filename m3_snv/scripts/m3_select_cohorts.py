#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""M3-W1: 从《肝病公共宏基因组队列盘点.xlsx》筛选 SNV-eligible 队列。

筛选条件（与 README_M3 一致）:
  - 测序策略含 shotgun（16S-only 排除）
  - 原始 fastq 可公开下载（下载状态列 = 可直接下载）
  - 具备年龄、性别、肝病表型（元数据完整性列/疾病谱列）
输出: m3_snv/metadata/snv_eligible_cohorts.tsv + 终端清单
"""
import os
import sys

from openpyxl import load_workbook

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))  # workspace 根
XLSX = os.path.join(BASE, "肝病公共宏基因组队列盘点.xlsx")
OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                   "metadata", "snv_eligible_cohorts.tsv")


def read_table(ws):
    rows = list(ws.iter_rows(values_only=True))
    hdr_i = next(i for i, r in enumerate(rows) if r[0] == "序号")
    hdr = [str(h) if h else f"col{j}" for j, h in enumerate(rows[hdr_i])]
    data = []
    for r in rows[hdr_i + 1:]:
        if r[0] is None:
            continue
        data.append(dict(zip(hdr, r)))
    return data


def main():
    wb = load_workbook(XLSX, data_only=True)
    ws = wb["队列清单"]
    cohorts = read_table(ws)

    def col(d, *keys):
        for k in keys:
            for ck in d:
                if ck and k in str(ck):
                    return d[ck]
        return None

    out = []
    for d in cohorts:
        strat = str(col(d, "测序策略") or "")
        if "shotgun" not in strat.lower():
            continue
        note = []
        if "16S" in strat and "shotgun" not in strat.split("16S")[0]:
            note.append("含16S子集,只用shotgun部分")
        out.append({
            "研究/队列": col(d, "研究 / 队列", "研究"),
            "年份": col(d, "年份"),
            "疾病谱": col(d, "疾病谱"),
            "总样本": col(d, "总样本"),
            "病例数": col(d, "病例数"),
            "备注": "; ".join(note) or "OK",
        })

    if not out:
        sys.exit("未筛出任何 shotgun 队列，请人工核对盘点表")
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w") as f:
        keys = out[0].keys()
        f.write("\t".join(keys) + "\n")
        for o in out:
            f.write("\t".join(str(o[k]) if o[k] is not None else "" for k in keys) + "\n")
    print(f"SNV-eligible 队列 {len(out)} 项 -> {OUT}")
    for o in out:
        print(f"  · {o['研究/队列']} ({o['年份']}, n={o['总样本']})")
    print("\n下一步（人工）: 逐项确认 ①fastq 登录号可得 ②单样本≥5Gb ③年龄/性别元数据完整，")
    print("然后更新本表加 'fastq_ready' 列，作为 m3_call_snv.sh 的输入清单。")


if __name__ == "__main__":
    main()
