#!/usr/bin/env python3
"""LD (dosage Pearson r) among the ten strongest candidate sites of species 102057
(Qin, 237 primary subjects); same rules as extra_ld_equiv_tax_v16.py."""
import numpy as np, pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
t = pd.read_csv(f'{ROOT}/docs/submission/tables/Table_S10_102057_candidate.tsv', sep='\t')
sites = t['site'].tolist()
dct = pd.read_csv(f'{ROOT}/results/v18_20261224/dict_102057_top10.tsv', sep='\t', header=None,
                  names=['species', 'pos', 'contig', 'local_pos', 'ref', 'alt'],
                  dtype={'species': str, 'contig': str, 'ref': str, 'alt': str})
dct['site'] = dct.species + '|' + dct.pos.astype(str) + '|' + dct.ref + '>' + dct.alt
meta = dct.set_index('site')
rows = []
chunks = []
for ch in pd.read_csv(f'{ROOT}/results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv',
                      sep='\t', chunksize=20000, na_values=['NA'], dtype={'site': str}):
    keep = ch['site'].isin(sites)
    if keep.any():
        chunks.append(ch[keep].set_index('site'))
D = pd.concat(chunks).loc[sites].astype(float)
for i in range(len(sites)):
    for j in range(i + 1, len(sites)):
        x = D.loc[sites[i]].values; y = D.loc[sites[j]].values
        ok = ~np.isnan(x) & ~np.isnan(y); n = int(ok.sum())
        r = float(np.corrcoef(x[ok], y[ok])[0, 1]) if n >= 10 and np.std(x[ok]) > 0 and np.std(y[ok]) > 0 else np.nan
        same = meta.loc[sites[i], 'contig'] == meta.loc[sites[j], 'contig']
        dist = float(meta.loc[sites[j], 'pos'] - meta.loc[sites[i], 'pos']) if same else np.nan
        rows.append(dict(species='102057', site1=sites[i], site2=sites[j],
                         contig1=meta.loc[sites[i], 'contig'], contig2=meta.loc[sites[j], 'contig'],
                         dist_bp=dist, r=round(r, 3) if np.isfinite(r) else np.nan,
                         n_shared=n, same_contig=bool(same)))
ld = pd.DataFrame(rows)
ld.to_csv(f'{ROOT}/results/v18_20261224/ld_102057_v4.tsv', sep='\t', index=False)
absr = ld.r.abs()
print(ld.to_string(index=False))
print('pairs', len(ld), 'same_contig', int(ld.same_contig.sum()))
print('max|r|', absr.max(), 'median|r|', absr.median(), 'n |r|>=0.8', int((absr >= 0.8).sum()),
      'sites involved', ld.loc[absr >= 0.8, ['site1', 'site2']].stack().nunique())
cl = []
for cg, g in meta.loc[sites].groupby('contig'):
    pos = sorted(g.pos.tolist()); cur = [pos[0]]; c = []
    for p in pos[1:]:
        if p - cur[-1] <= 1000: cur.append(p)
        else: c.append(len(cur)); cur = [p]
    c.append(len(cur)); cl.append(dict(contig=cg, n=len(g), clusters=c, positions=pos))
print(cl)
