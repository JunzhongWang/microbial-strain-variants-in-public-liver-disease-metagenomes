#!/usr/bin/env python3
"""extra_meta_sensitivity_v15.py — v1.5 items 2 & 6.
(2) Three-cohort random-effects meta-analysis of signed allele-frequency difference delta
    (DerSimonian-Laird), with per-species delta and pair-bootstrap SE from canonical probe outputs.
(6) Species-inclusion threshold sensitivity:
    EPoS: pairs / eligible sites / carrier-count gates on the relaxed species table.
    Qin:  pairs / site / carrier gates within the 27 prespecified blocks (+ exploratory extended universe).
Outputs (results/v15_20261222/):
    meta_dl_species.tsv, meta_summary.json, threshold_sensitivity.tsv, threshold_sensitivity_rho.tsv
"""
import os, json
import numpy as np
import pandas as pd
from scipy import stats

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
R = os.path.join(ROOT, 'results')
V15 = f'{R}/v15_20261222'

canon = {}
for c in ['qin', 'loomba', 'epos']:
    canon[c] = pd.read_csv(f'{V15}/canon/{c}_species.tsv', sep='\t', dtype={'species': str})
relax = {}
for c in ['qin', 'loomba', 'epos']:
    relax[c] = pd.read_csv(f'{V15}/{c}_species.tsv', sep='\t', dtype={'species': str})

# ---------------- (2) Meta-analysis ----------------
long = []
for c, d in canon.items():
    for _, r in d.iterrows():
        long.append(dict(cohort=c, species=r.species, pairs=r.pairs, sites=r.sites_used,
                         T_obs=r.T_obs, perm_p=r.perm_p, delta=r.delta, se=r.se))
long = pd.DataFrame(long)
assert long.groupby('cohort').species.nunique().to_dict() == {'epos': 203, 'loomba': 69, 'qin': 27}, long.groupby('cohort').species.nunique()

rows = []
for sp, g in long.groupby('species'):
    k = len(g)
    if k < 2:
        continue
    d = g.delta.values.astype(float); s = g.se.values.astype(float)
    if np.any(~np.isfinite(s)) or np.any(s <= 0):
        continue
    w = 1.0 / s**2
    fe = np.sum(w * d) / np.sum(w)
    Q = np.sum(w * (d - fe)**2)
    df = k - 1
    pQ = float(stats.chi2.sf(Q, df))
    I2 = max(0.0, (Q - df) / Q) * 100 if Q > 0 else 0.0
    C = np.sum(w) - np.sum(w**2) / np.sum(w)
    tau2 = max(0.0, (Q - df) / C) if df > 0 and C > 0 else 0.0
    ws = 1.0 / (s**2 + tau2)
    re = np.sum(ws * d) / np.sum(ws)
    se_re = float(np.sqrt(1.0 / np.sum(ws)))
    z = re / se_re
    p_re = float(2 * stats.norm.sf(abs(z)))
    se_fe = float(np.sqrt(1.0 / np.sum(w)))
    z_fe = fe / se_fe
    p_fe = float(2 * stats.norm.sf(abs(z_fe)))
    rec = dict(species=sp, k=k, cohorts='+'.join(g.cohort), d1=g.delta.iloc[0], s1=g.se.iloc[0],
               d2=g.delta.iloc[1] if k > 1 else np.nan, s2=g.se.iloc[1] if k > 1 else np.nan,
               d3=g.delta.iloc[2] if k > 2 else np.nan, s3=g.se.iloc[2] if k > 2 else np.nan,
               fe=fe, se_fe=se_fe, p_fe=p_fe, re=re, se_re=se_re, ci_lo=re - 1.96 * se_re,
               ci_hi=re + 1.96 * se_re, z=z, p_re=p_re, Q=Q, df=df, p_Q=pQ, I2=I2, tau2=tau2,
               same_sign=int(np.all(d > 0) or np.all(d < 0)))
    rows.append(rec)
meta = pd.DataFrame(rows).sort_values('p_re')
# BH q for RE p
m = len(meta)
order = meta.p_re.rank(method='first').astype(int).values - 1
q = meta.p_re.values[order] * m / (order + 1)
q = np.minimum.accumulate(q[::-1])[::-1]
qq = np.empty(m); qq[order] = np.clip(q, 0, 1)
meta['q_re'] = qq
meta['q_fe'] = stats.false_discovery_control(meta.p_fe.values, method='bh') if hasattr(stats, 'false_discovery_control') else np.nan
meta.to_csv(f'{V15}/meta_dl_species.tsv', sep='\t', index=False)

ms = dict(
    n_species_shared_ge2=int(len(meta)),
    k_counts={str(a): int(b) for a, b in meta.k.value_counts().items()},
    n_same_sign=int(meta.same_sign.sum()),
    median_I2=float(meta.I2.median()), iqr_I2=[float(meta.I2.quantile(.25)), float(meta.I2.quantile(.75))],
    frac_I2_gt50=float((meta.I2 > 50).mean()),
    n_p_re_lt05=int((meta.p_re < 0.05).sum()), n_q_re_le05=int((meta.q_re <= 0.05).sum()),
    n_p_fe_lt05=int((meta.p_fe < 0.05).sum()), n_q_fe_le05=int((meta.q_fe <= 0.05).sum()),
    min_p_re=float(meta.p_re.min()), min_p_re_species=str(meta.species.iloc[0]),
    median_abs_re=float(meta.re.abs().median()), max_abs_re=float(meta.re.abs().max()),
    median_tau2=float(meta.tau2.median()),
)
# Qin candidates present in >=2 cohorts
cand = []
for sp in ['101378', '102580', '103694']:
    sub = meta[meta.species == sp]
    if len(sub):
        r = sub.iloc[0]
        cand.append(dict(species=sp, k=int(r.k), cohorts=r.cohorts, re=float(r.re), ci_lo=float(r.ci_lo),
                         ci_hi=float(r.ci_hi), p_re=float(r.p_re), I2=float(r.I2)))
ms['qin_candidates'] = cand
json.dump(ms, open(f'{V15}/meta_summary.json', 'w'), indent=1, ensure_ascii=False)
print(json.dumps(ms, indent=1, ensure_ascii=False))

# ---------------- (6) Threshold sensitivity ----------------
qin_pub = pd.read_csv(f'{R}/qin_v1/lmm/fst_probe/qin20k_summary.tsv', sep='\t', dtype={'species': str})
epos_pub = pd.read_csv(f'{R}/qin_v1/lmm/fst_probe/epos20k_summary.tsv', sep='\t', dtype={'species': str})

def summarize(df, name):
    n = len(df)
    if n == 0:
        return None
    nom = int((df.perm_p < 0.05).sum())
    exp = 0.05 * n
    bp = float(stats.binom.sf(nom - 1, n, 0.05)) if nom > 0 else 1.0
    alpha = 0.05 / n
    nhit = int((df.perm_p < alpha).sum())
    r = df.loc[df.perm_p.idxmin()]
    return dict(config=name, n=n, nominal=nom, expected=round(exp, 2), binom_p=bp,
                bonf_alpha=alpha, bonf_hits=nhit, min_p=float(r.perm_p), min_species=r.species)

def rho_with(df, ref, refcol='perm_p'):
    m = df.merge(ref[['species', refcol]], on='species', suffixes=('', '_ref'))
    if len(m) < 3:
        return np.nan, np.nan, len(m)
    r, p = stats.spearmanr(m[refcol], m[refcol + '_ref'])
    return float(r), float(p), len(m)

out = []
# EPoS: use relaxed table (20k perms for all species meeting >=10 pairs & >=100 sites)
e = relax['epos'].copy()
configs = [
    ('EPoS baseline (pairs>=20, sites>=200)', lambda x: x[(x.pairs >= 20) & (x.eligible_sites >= 200)]),
    ('EPoS pairs>=30, sites>=200', lambda x: x[(x.pairs >= 30) & (x.eligible_sites >= 200)]),
    ('EPoS pairs>=10, sites>=200', lambda x: x[(x.pairs >= 10) & (x.eligible_sites >= 200)]),
    ('EPoS pairs>=20, sites>=400', lambda x: x[(x.pairs >= 20) & (x.eligible_sites >= 400)]),
    ('EPoS pairs>=20, sites>=100', lambda x: x[(x.pairs >= 20) & (x.eligible_sites >= 100)]),
    ('EPoS carriers>=80 (baseline pairs/sites)', lambda x: x[(x.pairs >= 20) & (x.eligible_sites >= 200) & (x.carriers_ge3 >= 80)]),
    ('EPoS carriers>=20 (baseline pairs/sites)', lambda x: x[(x.pairs >= 20) & (x.eligible_sites >= 200) & (x.carriers_ge3 >= 20)]),
]
for name, fn in configs:
    d = fn(e)
    s = summarize(d, name)
    if s is None: continue
    r, p, ns = rho_with(d, qin_pub)
    s.update(cohort='EPoS', rho_vs_Qin=r, rho_p=p, n_shared=ns,
             candidates=', '.join(sorted(set(d.species) & set(epos_pub.nsmallest(8, 'perm_p').species))))
    out.append(s)

# Qin: prespecified 27-block universe (canonical qin27) subsets
q = canon['qin'].copy()
qconfigs = [
    ('Qin baseline (27 blocks)', lambda x: x),
    ('Qin pairs>=60', lambda x: x[x.pairs >= 60]),
    ('Qin pairs>=80', lambda x: x[x.pairs >= 80]),
    ('Qin pairs>=100', lambda x: x[x.pairs >= 100]),
    ('Qin sites_used>=200', lambda x: x[x.sites_used >= 200]),
    ('Qin sites_used>=1000', lambda x: x[x.sites_used >= 1000]),
    ('Qin carriers>=150', lambda x: x[x.carriers_ge3 >= 150]),
    ('Qin carriers>=200', lambda x: x[x.carriers_ge3 >= 200]),
]
for name, fn in qconfigs:
    d = fn(q)
    s = summarize(d, name)
    if s is None: continue
    r, p, ns = rho_with(d, epos_pub)
    s.update(cohort='Qin', rho_vs_Qin=rho_with(d, qin_pub)[0] if False else np.nan,
             rho_vs_EPoS=r, rho_p=p, n_shared=ns,
             candidates=', '.join(sorted(set(d.species) & {'101378', '102580', '103694'})))
    out.append(s)
# exploratory: extended Qin universe from relaxed run
qx = relax['qin']
d = qx[(qx.pairs >= 20) & (qx.eligible_sites >= 200)]
s = summarize(d, 'Qin EXTENDED universe (exploratory; pairs>=20, sites>=200, 20k)')
r, p, ns = rho_with(d, epos_pub)
s.update(cohort='Qin(exploratory)', rho_vs_Qin=np.nan, rho_vs_EPoS=r, rho_p=p, n_shared=ns, candidates='')
out.append(s)

sens = pd.DataFrame(out)
sens.to_csv(f'{V15}/threshold_sensitivity.tsv', sep='\t', index=False)
print(sens.to_string(index=False))
print('DONE')
