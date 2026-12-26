#!/usr/bin/env python3
"""diag_epos_103990_v4.py — sample-level diagnostic for the EPoS species 103990
(the single species with phi > 1e4 and a significant spline case effect).

Runs on the AWS instance where the EPoS dosage matrix lives. Reproduces the
exact model of scripts/v4/epos_readshare_case.py for species 103990:
  m2: logit P(callable) ~ case + log10(read share) + log10(total assigned reads)
  m3: same but log10(read share) replaced by a cubic B-spline (df=3, deg=3)
  quasi-binomial GLM, freq_weights = n_sites, phi = chi2 / (n - p)

Then reports per-sample Pearson residual, leverage, Cook's D, exact leave-one-out
refits, and subset sensitivities (high-depth tail, high-share tail, HiSeq-only).
Writes JSON + per-sample TSV to OUT.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from patsy import dmatrix

SPECIES = '103990'
MAT = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124/matrix/epos_dosage.tsv.gz'
READS = '/home/ubuntu/m3v4/r2_extra/epos/epos_reads_per_sample.tsv.gz'
BATCH = '/home/ubuntu/m3extra/epos20k/epos_batch_meta.tsv'
OUT = sys.argv[1] if len(sys.argv) > 1 else '/home/ubuntu/m3v4/r2_extra/epos/diag_103990'
os.makedirs(OUT, exist_ok=True)

# ---- metadata
bm = pd.read_csv(BATCH, sep='\t', dtype={'sample_id': str})
bm = bm[bm['outcome_binary'].isin([0, 1])].drop_duplicates('sample_id')
meta_map = bm.set_index('sample_id')['outcome_binary'].astype(float)
inst_map = bm.set_index('sample_id')['instrument_model'].astype(str)
print('batch samples', len(bm), 'cases', int(meta_map.sum()), flush=True)

# ---- species read share per sample (same table as the main script)
rd = pd.read_csv(READS, sep='\t', dtype={'sample': str, 'species': str})
sp_share = rd[rd['species'] == SPECIES].set_index('sample')['share'].astype(float)
sample_total = rd.groupby('sample')['total'].first().astype(float)
print('share rows for species', len(sp_share), flush=True)

# ---- stream the dosage matrix for species 103990 only
sub_path = os.path.join(OUT, f'sub_{SPECIES}.tsv')
if not os.path.exists(sub_path):
    cmd = (f'gzip -dc {MAT} | nice -n 15 awk -F"\\t" '
           f'\'NR==1 || substr($1,1,7)=="{SPECIES}|"\' > {sub_path}.part && '
           f'mv {sub_path}.part {sub_path}')
    subprocess.run(['bash', '-c', cmd], check=True)
print('subset file', os.path.getsize(sub_path), flush=True)

ch = pd.read_csv(sub_path, sep='\t', dtype={'site': str}, na_values=['NA'])
print('subset shape', ch.shape, flush=True)
cands = [c for c in ch.columns if c != 'site' and c in meta_map.index]
col_order = cands
print('columns matched', len(col_order), flush=True)

P = ch[col_order].to_numpy(dtype=np.float32)
Msk = ~np.isnan(P)
nc = Msk.sum(1)
smv = np.nansum(P, 1)
with np.errstate(invalid='ignore', divide='ignore'):
    prev = np.where(nc > 0, (P > 0).sum(1) / nc, 0)
    maf = np.where(nc > 0, np.minimum(smv / nc, 1 - smv / nc), 0)
keep = (prev >= 0.10) & (maf >= 0.05) & (nc > 0)
n_sites = int(keep.sum())
K = Msk[keep].sum(0).astype(float)   # callable eligible sites per sample
print('n_sites', n_sites, 'sum K range', K.min(), K.max(), flush=True)

sh = sp_share.reindex(col_order).fillna(0.0).to_numpy(float)
sel = sh > 0
y = K[sel] / n_sites
ca = meta_map.reindex(col_order).to_numpy(float)[sel]
inst = inst_map.reindex(col_order).to_numpy(str)[sel]
tot = sample_total.reindex(col_order).fillna(0.0).to_numpy(float)[sel]
sh_s = sh[sel]
sample_ids = np.asarray(col_order)[sel]
lg = np.log10(sh_s)
lt = np.log10(tot)
NS = np.full(len(y), n_sites, dtype=float)
print('selected samples', len(y), 'cases', int(ca.sum()), 'ctrl', int((1 - ca).sum()), flush=True)

Bm = np.asarray(dmatrix('bs(lg, df=3, degree=3, include_intercept=False)', {'lg': lg}))
X2 = np.column_stack([np.ones(len(y)), ca, lg, lt])
X3 = np.column_stack([np.ones(len(y)), ca, Bm, lt])


def fit(X, yy, NSv, cav):
    r = sm.GLM(yy, X, family=sm.families.Binomial(), freq_weights=NSv).fit(scale=1.0, maxiter=200)
    b = float(r.params[1])
    mu = np.clip(np.asarray(r.fittedvalues, float), 1e-9, 1 - 1e-9)
    chi2 = float(np.sum(NSv * (yy - mu) ** 2 / (mu * (1 - mu))))
    phi = chi2 / max(len(yy) - X.shape[1], 1)
    se = float(r.bse[1]) * np.sqrt(phi)
    z = b / se if se > 0 else np.nan
    p = float(2 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
    return dict(beta=b, se=se, or_=float(np.exp(np.clip(b, -30, 30))), p=p, phi=phi,
                chi2=chi2, mu=mu, X=X)


m2 = fit(X2, y, NS, ca)
m3 = fit(X3, y, NS, ca)
print('m2', {k: round(v, 6) for k, v in m2.items() if k in ('beta', 'or_', 'p', 'phi')}, flush=True)
print('m3', {k: round(v, 6) for k, v in m3.items() if k in ('beta', 'or_', 'p', 'phi')}, flush=True)
print('MATCH m2_or=11.42 m2_p=0.7048 m2_phi=1.243e4 m3_or=6.875 m3_p=9.713e-53 m3_phi=5.569',
      '| got', round(m2['or_'], 4), f"{m2['p']:.4g}", f"{m2['phi']:.4g}",
      round(m3['or_'], 4), f"{m3['p']:.4g}", f"{m3['phi']:.4g}", flush=True)


def diag(m):
    X, mu = m['X'], m['mu']
    NSv = np.full(len(y), n_sites, dtype=float)
    rp = np.sqrt(NSv) * (y - mu) / np.sqrt(mu * (1 - mu))
    chi2_i = rp ** 2
    W = NSv * mu * (1 - mu)
    XtWX = X.T @ (W[:, None] * X)
    Hi = np.einsum('ij,jk,ik->i', X, np.linalg.pinv(XtWX), X) * W
    p_rank = X.shape[1]
    cook = rp ** 2 * Hi / (p_rank * np.maximum(1 - Hi, 1e-12) ** 2)
    return rp, chi2_i, Hi, cook


d2 = diag(m2)
d3 = diag(m3)

# exact leave-one-out refits (drop one sample, refit the same quasi-binomial GLM)
loo3 = []
loo2 = []
for i in range(len(y)):
    mk = np.ones(len(y), bool); mk[i] = False
    r3 = fit(X3[mk], y[mk], NS[mk], ca[mk])
    r2 = fit(X2[mk], y[mk], NS[mk], ca[mk])
    loo3.append(dict(i=i, sample=str(sample_ids[i]), case=int(ca[i]),
                     or_=r3['or_'], p=r3['p'], phi=r3['phi'], beta=r3['beta']))
    loo2.append(dict(i=i, sample=str(sample_ids[i]), case=int(ca[i]),
                     or_=r2['or_'], p=r2['p'], phi=r2['phi'], beta=r2['beta']))
loo3b = np.array([r['beta'] for r in loo3])
loo3p = np.array([r['p'] for r in loo3])
loo3or = np.array([r['or_'] for r in loo3])
loo3phi = np.array([r['phi'] for r in loo3])
loo2phi = np.array([r['phi'] for r in loo2])


def subset_fit(mask, label):
    res = dict(label=label, n=int(mask.sum()), n_case=int(ca[mask].sum()),
               n_ctrl=int((1 - ca[mask]).sum()),
               median_total=float(np.median(tot[mask])))
    for tag, X in (('m2', X2), ('m3', X3)):
        try:
            r = fit(X[mask], y[mask], NS[mask], ca[mask])
            res[tag] = dict(or_=r['or_'], p=r['p'], phi=r['phi'], beta=r['beta'], se=r['se'])
        except Exception as e:
            res[tag] = dict(error=str(e))
    return res


q = lambda a, v: float(np.quantile(a, v))
subsets = [
    ('all', np.ones(len(y), bool)),
    ('drop_top10pct_depth', tot <= q(tot, 0.90)),
    ('drop_top5pct_depth', tot <= q(tot, 0.95)),
    ('depth_within_5_95pct', (tot >= q(tot, 0.05)) & (tot <= q(tot, 0.95))),
    ('drop_top5pct_share', sh_s <= q(sh_s, 0.95)),
    ('drop_top1pct_share', sh_s <= q(sh_s, 0.99)),
    ('drop_top5_abs_resid_m3', np.argsort(-np.abs(d3[0])) >= 5),
    ('drop_top5_cook_m3', np.argsort(-d3[3]) >= 5),
    ('drop_top10_cook_m3', np.argsort(-d3[3]) >= 10),
    ('drop_top5_leverage_m3', np.argsort(-d3[2]) >= 5),
    ('hiseq_only', inst == 'Illumina HiSeq 2500'),
    ('novaseq_only', inst == 'Illumina NovaSeq 6000'),
]
subset_results = [subset_fit(mk, lab) for lab, mk in subsets]

# depth quartiles: composition and mean response
qt = np.quantile(tot, [0, 0.25, 0.5, 0.75, 1.0])
dep_q = []
for a, b in zip(qt[:-1], qt[1:]):
    mk = (tot >= a) & (tot <= b)
    dep_q.append(dict(q=[float(a), float(b)], n=int(mk.sum()), n_case=int(ca[mk].sum()),
                      med_share=float(np.median(sh_s[mk])), mean_y=float(np.mean(y[mk])),
                      mean_mu_m3=float(np.mean(m3['mu'][mk]))))

order = np.argsort(-d3[3])
top_cook = [dict(sample=str(sample_ids[i]), case=int(ca[i]), total=float(tot[i]),
                 share=float(sh_s[i]), k=float(K[sel][i]), y=float(y[i]),
                 mu_m3=float(m3['mu'][i]), resid_m3=float(d3[0][i]),
                 lev_m3=float(d3[2][i]), cook_m3=float(d3[3][i]),
                 resid_m2=float(d2[0][i]), phi_m2_drop=float(loo2[i]['phi']),
                 or_m3_drop=float(loo3[i]['or_']), p_m3_drop=float(loo3[i]['p']))
            for i in order[:10]]

order2 = np.argsort(-d2[1])
top_m2chi = [dict(sample=str(sample_ids[i]), case=int(ca[i]), total=float(tot[i]),
                  share=float(sh_s[i]), y=float(y[i]), mu_m2=float(m2['mu'][i]),
                  resid_m2=float(d2[0][i]), share_chi2_m2=float(d2[1][i] / d2[1].sum()),
                  phi_m2_drop=float(loo2[i]['phi']))
             for i in order2[:10]]

# cumulative phi of m2 after dropping top-k m2 chi2 contributors
cum = []
for kdrop in (0, 1, 2, 3, 5, 10, 20):
    mk = np.ones(len(y), bool)
    if kdrop:
        mk[order2[:kdrop]] = False
    r = fit(X2[mk], y[mk], NS[mk], ca[mk])
    cum.append(dict(drop=kdrop, n=int(mk.sum()), phi=r['phi'], or_=r['or_'], p=r['p']))

# depth association with outcome
mw = stats.mannwhitneyu(tot[ca == 1], tot[ca == 0], alternative='two-sided')

out = dict(
    species=SPECIES,
    n_sites=n_sites, n_samples=int(sel.sum()), n_case=int(ca.sum()), n_ctrl=int((1 - ca).sum()),
    model=dict(m2={k: float(v) for k, v in m2.items() if k in ('beta', 'se', 'or_', 'p', 'phi')},
               m3={k: float(v) for k, v in m3.items() if k in ('beta', 'se', 'or_', 'p', 'phi')}),
    loo_m3=dict(or_min=float(loo3or.min()), or_max=float(loo3or.max()),
                p_min=float(loo3p.min()), p_max=float(loo3p.max()),
                n_p_lt_005=int((loo3p < 0.05).sum()),
                max_abs_dbeta=float(np.max(np.abs(loo3b - m3['beta']))),
                median_phi=float(np.median(loo3phi)),
                most_influential_sample=str(sample_ids[int(np.argmax(np.abs(loo3b - m3['beta'])))]),
                most_influential_cook=float(np.max(d3[3])),
                max_leverage=float(np.max(d3[2]))),
    loo_m2_phi=dict(min=float(loo2phi.min()), max=float(loo2phi.max()),
                    median=float(np.median(loo2phi))),
    subsets=subset_results,
    depth=dict(median_case=float(np.median(tot[ca == 1])), median_ctrl=float(np.median(tot[ca == 0])),
               mwu_p=float(mw.pvalue), quartiles=dep_q),
    top_cook_m3=top_cook,
    top_chi2_m2=top_m2chi,
    m2_phi_drop_top_chi2=cum,
    n_novaseq=int((inst == 'Illumina NovaSeq 6000').sum()),
)
with open(os.path.join(OUT, 'diag_103990_epos_v4.json'), 'w') as f:
    json.dump(out, f, indent=1)

samp = pd.DataFrame(dict(sample=sample_ids, case=ca, instrument=inst, total_reads=tot,
                         share=sh_s, k_callable=K[sel], y=y, mu_m2=m2['mu'], mu_m3=m3['mu'],
                         resid_m2=d2[0], resid_m3=d3[0], chi2_m2=d2[1], chi2_m3=d3[1],
                         leverage_m3=d3[2], cook_m3=d3[3],
                         loo_or_m3=loo3or, loo_p_m3=loo3p, loo_phi_m3=loo3phi,
                         loo_phi_m2=loo2phi))
samp.to_csv(os.path.join(OUT, 'diag_103990_samples_v4.tsv'), sep='\t', index=False)
print('WROTE', OUT, flush=True)
print(json.dumps(out, indent=1)[:2000], flush=True)
