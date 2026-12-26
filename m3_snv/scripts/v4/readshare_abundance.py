#!/usr/bin/env python3
"""GT-Pro read-share abundance for Qin primary 237 runs.

For each primary run's raw GT-Pro genotype output
(results/<run>.sites.tsv.gz; lines: <10-14 digit genotype id>\t<count>),
the first 6 digits of the id are the species id and the 7th digit is allele
type (0 ref, 1 alt).  We sum counts over both allele types per species to get
the number of GT-Pro-assigned reads at catalog variant sites, and express it
as the species' share of the sample's total assigned reads.

Outputs (in /home/ubuntu/m3v4/readshare/):
  reads_per_sample.tsv.gz      sample, species, reads
  share_summary.tsv            species, n_samples, median_pct, mean_pct, iqr...
"""
import gzip
import os
import sys
import numpy as np
import pandas as pd

M = "/mnt/vol250r/opt/m3/salvaged_data1000g_20261124"
S = "/home/ubuntu/m3v4"
OUT = f"{S}/readshare"
os.makedirs(OUT, exist_ok=True)

meta = pd.read_csv(f"{S}/qin_meta_primary.tsv", sep="\t", dtype={"run_id": str})
runs = meta["run_id"].tolist()
print("runs", len(runs), flush=True)

rows = []
missing = []
for i, r in enumerate(runs):
    f = f"{M}/results/{r}.sites.tsv.gz"
    if not os.path.exists(f):
        missing.append(r)
        continue
    sp_sum = {}
    n_line = 0
    with gzip.open(f, "rt") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            p = line.split()
            if len(p) < 2:
                continue
            gid = p[0]
            c = int(p[1])
            sp = gid[:6]
            sp_sum[sp] = sp_sum.get(sp, 0) + c
            n_line += 1
    tot = sum(sp_sum.values())
    for sp, c in sp_sum.items():
        rows.append((r, sp, c, c / tot if tot else 0.0))
    if (i + 1) % 20 == 0:
        print(f"{i+1}/{len(runs)} {r} lines={n_line} species={len(sp_sum)} tot={tot}", flush=True)

df = pd.DataFrame(rows, columns=["sample", "species", "reads", "share"])
df.to_csv(f"{OUT}/reads_per_sample.tsv.gz", sep="\t", index=False, compression="gzip")

# summary across samples
g = df.groupby("species")["share"]
summ = pd.DataFrame({
    "n_samples": g.size(),
    "median_pct": (g.median() * 100).round(6),
    "mean_pct": (g.mean() * 100).round(6),
    "p25_pct": (g.quantile(0.25) * 100).round(6),
    "p75_pct": (g.quantile(0.75) * 100).round(6),
})
summ.to_csv(f"{OUT}/share_summary.tsv", sep="\t")
pd.Series(missing).to_csv(f"{OUT}/missing_runs.txt", header=False, index=False)
print("DONE", df.shape, "species", df.species.nunique(), "missing", len(missing), flush=True)
