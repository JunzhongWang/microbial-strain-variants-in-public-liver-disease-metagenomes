#!/usr/bin/env python3
"""Fig 1B/C 复核：每物种每可调用位点的可调用样本数分布（Qin, 308 样本）。

输出（results/qin_v4/）：
  site_callable_per_species.tsv  species, n_sites, p25, median, p75, p95, min, max
  site_callable_hist.tsv         bin(可调用样本数), count  (全体 6.48M 位点)
  site_callable_overall.json     分位数汇总
"""
import json
import numpy as np
import pandas as pd

P = ('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/'
     'm3_snv/results/qin_v1/lmm/qin_dosage.tsv.gz')
OUT = ('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/'
       'm3_snv/results/qin_v4/')

acc = {}
hist = np.zeros(310, dtype=np.int64)
nsite = 0
with pd.read_csv(P, sep='\t', chunksize=40000, na_values=['NA'], dtype={'site': str}) as it:
    for ch in it:
        cols = [c for c in ch.columns if c != 'site']
        cnt = (~np.isnan(ch[cols].to_numpy(dtype=np.float32))).sum(1).astype(np.int16)
        np.add.at(hist, cnt, 1)
        sp = pd.Series(ch['site'].str.split('|', n=1).str[0].to_numpy())
        for s, v in pd.Series(cnt).groupby(sp).groups.items():
            acc.setdefault(s, []).append(cnt[v])
        nsite += len(ch)
print('sites', nsite, flush=True)

rows = []
for s, lst in acc.items():
    a = np.concatenate(lst)
    q = np.percentile(a, [25, 50, 75, 95])
    rows.append((s, len(a), q[0], q[1], q[2], q[3], int(a.min()), int(a.max())))
df = pd.DataFrame(rows, columns=['species', 'n_sites', 'p25', 'median', 'p75', 'p95', 'min', 'max'])
df.to_csv(OUT + 'site_callable_per_species.tsv', sep='\t', index=False)
pd.DataFrame({'n_callable_samples': np.arange(len(hist)), 'n_sites': hist}).to_csv(
    OUT + 'site_callable_hist.tsv', sep='\t', index=False)
allc = np.repeat(np.arange(len(hist)), hist)
summary = {
    'n_sites_total': int(nsite), 'n_samples': 308,
    'percentiles': {str(q): float(np.percentile(allc, q)) for q in (0, 1, 5, 25, 50, 75, 95, 99, 100)},
    'frac_sites_ge30': float((allc >= 30).mean()),
    'frac_sites_ge60': float((allc >= 60).mean()),
    'n_species': int(len(df)),
    'species_median_range': [float(df['median'].min()), float(df['median'].max())],
    'species_median_median': float(df['median'].median()),
}
json.dump(summary, open(OUT + 'site_callable_overall.json', 'w'), indent=2)
print(json.dumps(summary, indent=2))
