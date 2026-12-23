#!/usr/bin/env python3
"""extra_ld_equiv_tax_v16.py — regenerate three v1.6 auxiliary analyses locally.

  (1) equivalence bounds: 95% CI of signed delta vs species-specific delta80
      (input: docs/submission/tables/Table_S1_per_species_three_cohorts.tsv)
  (2) dosage LD among the eight strongest LMM sites of each Qin candidate
      (inputs: evidence/annotation_v15/annotation_top_sites.tsv,
               results/qin_extra_20261222/qin_targets_dosage.tsv)
  (3) taxonomy of the 71 shared species and the four candidate species
      (inputs: results/qin_v1/lmm/species_taxonomy_ext.tsv, Table S1)

Outputs: results/v16/{equivalence_bounds.tsv,equivalence_summary.json,
                     ld_top_sites.tsv,ld_top_sites.json,
                     taxonomy_shared.tsv,taxonomy_candidates.tsv,taxonomy_summary.json}
         docs/submission/tables/{Table_S12_taxonomy.tsv}
"""
import os, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')
CO = ['qin', 'loomba', 'epos']

# ------------------------------------------------------------------ (1) equivalence
s1 = pd.read_csv(f'{T}/Table_S1_per_species_three_cohorts.tsv', sep='\t', dtype={'species_id': str})
s1['species'] = s1['species_id']
s1['cohort'] = s1['cohort'].str.lower()
rows = []
for _, r in s1.iterrows():
    d, se, d80 = float(r['delta']), float(r['se_delta']), float(r['delta80'])
    lo, hi = d - 1.96 * se, d + 1.96 * se
    cmax = max(abs(lo), abs(hi))
    rows.append(dict(cohort=r['cohort'], species=r['species'], pairs=int(r['matched_pairs']),
                     sites_used=int(r['sites_used']), delta=d, se=se, ci_lo=lo, ci_hi=hi, d80=d80,
                     perm_p=float(r['perm_p']), ci_max_abs=cmax,
                     ratio_abs_delta_to_d80=abs(d) / d80, within_bound=bool(cmax < d80)))
eq = pd.DataFrame(rows)
eq.to_csv(f'{V}/equivalence_bounds.tsv', sep='\t', index=False)
esum = {}
for co in CO:
    x = eq[eq.cohort == co]
    esum[co] = dict(n=int(len(x)), frac_ci_within_d80=round(float(x.within_bound.mean()), 3),
                    n_not_within=int((~x.within_bound).sum()),
                    median_ci_max_abs=round(float(x.ci_max_abs.median()), 4),
                    median_d80=round(float(x.d80.median()), 4))
json.dump(esum, open(f'{V}/equivalence_summary.json', 'w'), indent=1)

# ------------------------------------------------------------------ (2) LD
ann = pd.read_csv(os.path.join(ROOT, 'evidence/annotation_v15/annotation_top_sites.tsv'), sep='\t')
ann = ann[['species', 'site', 'contig', 'pos1']].copy()
ann['species'] = ann['species'].astype(str)
want = ann['site'].tolist()

blocks = []
for chunk in pd.read_csv(os.path.join(ROOT, 'results/qin_extra_20261222/qin_targets_dosage.tsv'),
                         sep='\t', index_col=0, chunksize=4000):
    keep = chunk.index.astype(str).isin(want)
    if keep.any():
        blocks.append(chunk.loc[keep])
D = pd.concat(blocks)

ld_rows, ld_sum, mats = [], {}, {}
for sp in ['101378', '102580', '103694']:
    a = ann[ann.species == sp].sort_values('pos1').reset_index(drop=True)
    sites = a['site'].tolist()
    sub = D.loc[sites].astype(float)
    mats[sp] = {}
    n_strong = set()
    for i in range(len(sites)):
        for j in range(i + 1, len(sites)):
            x = sub.loc[sites[i]].values.astype(float); y = sub.loc[sites[j]].values.astype(float)
            ok = ~np.isnan(x) & ~np.isnan(y)
            n = int(ok.sum())
            r = float(np.corrcoef(x[ok], y[ok])[0, 1]) if n >= 10 and np.std(x[ok]) > 0 and np.std(y[ok]) > 0 else np.nan
            same = a.contig[i] == a.contig[j]
            dist = float(a.pos1[j] - a.pos1[i]) if same else np.nan
            ld_rows.append(dict(species=sp, site1=sites[i], site2=sites[j], contig1=a.contig[i],
                                contig2=a.contig[j], dist_bp=dist, r=round(r, 3) if np.isfinite(r) else np.nan,
                                n_shared=n, same_contig=bool(same)))
            if np.isfinite(r) and abs(r) >= 0.8:
                n_strong.update([sites[i], sites[j]])
    x = pd.DataFrame([d for d in ld_rows if d['species'] == sp])
    xs = x[x.same_contig]
    cl = []
    for cg, g in a.groupby('contig'):
        pos = sorted(g.pos1.tolist())
        clusters, cur = [], [pos[0]]
        for p in pos[1:]:
            if p - cur[-1] <= 1000:
                cur.append(p)
            else:
                clusters.append(len(cur)); cur = [p]
        clusters.append(len(cur))
        cl.append(dict(contig=cg, n=int(len(g)), clusters=clusters, positions=pos))
    ld_sum[sp] = dict(n_top=int(len(sites)), n_contigs=int(a.contig.nunique()),
                      max_abs_r_samecontig=round(float(xs.r.abs().max()), 3),
                      median_abs_r_samecontig=round(float(xs.r.abs().median()), 3),
                      n_pairs_samecontig=int(len(xs)), clusters_1kb=cl,
                      n_sites_in_strong_ld=int(len(n_strong)))
    mats[sp] = {'sites': sites, 'contig': a.contig.tolist(), 'pos': [int(p) for p in a.pos1]}
ld = pd.DataFrame(ld_rows)
ld.to_csv(f'{V}/ld_top_sites.tsv', sep='\t', index=False)
json.dump({'summary': ld_sum, 'matrices': mats}, open(f'{V}/ld_top_sites.json', 'w'), indent=1)

# ------------------------------------------------------------------ (3) taxonomy
tax = pd.read_csv(os.path.join(ROOT, 'results/qin_v1/lmm/species_taxonomy_ext.tsv'),
                  sep='\t', header=None, names=['genome', 'species', 'tax'])
tax['species'] = tax['species'].astype(str)
tmap = {}
for _, r in tax.iterrows():
    parts = dict()
    for tok in str(r['tax']).split(';'):
        if tok[:3] and tok[1:3] == '__':
            parts[tok[0]] = tok.split('__', 1)[1]
    tmap[r['species']] = dict(phylum=parts.get('p', ''), clade=parts.get('c', ''), order=parts.get('o', ''),
                              family=parts.get('f', ''), genus=parts.get('g', ''), taxon=parts.get('s', ''))


def get_tax(s):
    if s in tmap:
        return tmap[s]
    for k, v in tmap.items():
        if k == s:
            return v
    return dict(phylum='', clade='', order='', family='', genus='', taxon='')


s1c = s1.copy()
s1c['species'] = s1c['species'].astype(str)
per = s1c.groupby('species')['cohort'].apply(lambda x: '+'.join([c for c in CO if c in set(x)])).to_dict()
kmax = s1c.groupby('species')['cohort'].nunique().to_dict()
shared = sorted([s for s in per if kmax[s] >= 2])
sh_rows = []
for s in shared:
    t = get_tax(s)
    sh_rows.append(dict(species=s, cohorts=per[s], k=int(kmax[s]), **t))
sh = pd.DataFrame(sh_rows).sort_values(['k', 'species'], ascending=[False, True])
sh.to_csv(f'{V}/taxonomy_shared.tsv', sep='\t', index=False)

q_nom = s1[(s1.cohort.str.lower()=='qin') & (s1.perm_p < 0.05)].sort_values('perm_p')['species_id'].astype(str).tolist()
cand = q_nom
c_rows = [dict(species=s, **get_tax(s)) for s in cand]
cand_df = pd.DataFrame(c_rows)
cand_df.to_csv(f'{V}/taxonomy_candidates.tsv', sep='\t', index=False)

ph = sh['phylum'].value_counts().to_dict()
gen = sh['genus'].replace('', 'unclassified').value_counts().head(12).to_dict()
oral = ['Streptococcus', 'Veillonella', 'Klebsiella', 'Lactobacillus', 'Enterococcus']
buty = ['Faecalibacterium', 'Roseburia', 'Agathobacter', 'Blautia_A', 'Ruminococcus_B', 'Subdoligranulum']
tjson = dict(n=int(len(sh)), missing_genus=int((sh['genus'] == '').sum()), phylum=ph, top_genera=gen,
             oral_genera=oral, oral_counts={g: int((sh['genus'] == g).sum()) for g in oral},
             butyrate_genera={g: int((sh['genus'] == g).sum()) for g in buty},
             butyrate_total=int(sh['genus'].isin(buty).sum()),
             candidates=c_rows)
json.dump(tjson, open(f'{V}/taxonomy_summary.json', 'w'), indent=1)

# Table S12: shared species then candidates (role column)
tab = []
for _, r in sh.iterrows():
    tab.append(dict(species=r.species, role='shared species (meta-analysis)', cohorts=r.cohorts, k=int(r.k),
                    phylum=r.phylum, clade=r.clade, order=r.order, family=r.family, genus=r.genus, taxon=r.taxon))
for r in c_rows:
    s = r['species']
    role = 'Qin Bonferroni/BH species' if s == '102057' else 'Qin nominal species'
    tab.append(dict(species=s, role=role, cohorts='qin', k=1, phylum=r['phylum'], clade=r['clade'],
                    order=r['order'], family=r['family'], genus=r['genus'], taxon=r['taxon']))
pd.DataFrame(tab).to_csv(f'{T}/Table_S12_taxonomy.tsv', sep='\t', index=False)

print('equivalence', esum)
print('LD', json.dumps(ld_sum, indent=1))
print('taxonomy', tjson['n'], tjson['phylum'], tjson['butyrate_total'], tjson['oral_counts'])
print(pd.DataFrame(tab).tail(4).to_string())
