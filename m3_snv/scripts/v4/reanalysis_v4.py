#!/usr/bin/env python3
"""reanalysis_v4.py — downstream re-computation after the pair-bootstrap was
increased from 200 to 2,000 resamples (results/v18_20261224/canon) and the
per-species table is extended with the unsigned RMS differentiation delta_RMS.

Reads : results/v18_20261224/canon/{qin,loomba,epos}_species.tsv
Writes: results/v18_20261224/{per_species,meta_dl_species.tsv,meta_summary.json,
        shrinkage_per_species.tsv,shrinkage_summary.json,equivalence_bounds.tsv,
        equivalence_summary.json,reanalysis_summary.json}
        docs/revision_v4/tables/{Table_S2_per_species_three_cohorts_v4.tsv,
        Table_S7_meta_three_cohort_v4.tsv,Table_S13_shrinkage_v4.tsv}
"""
import os, json
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
V18 = f'{ROOT}/results/v18_20261224'
T = f'{ROOT}/docs/revision_v4/tables'
os.makedirs(T, exist_ok=True)

canon_files = {'Qin': 'qin_species.tsv', 'Loomba': 'loomba_species.tsv', 'EPoS': 'epos_species.tsv'}
canon = {}
for co, fn in canon_files.items():
    d = pd.read_csv(f'{V18}/canon/{fn}', sep='\t', dtype={'species': str})
    d['cohort'] = co
    canon[co] = d
    print(co, len(d), 'se median', d.se.median().round(5))

# ---------- species names (short GTDB) ----------
tx = pd.read_csv(f'{ROOT}/results/qin_v1/lmm/species_taxonomy_ext.tsv', sep='\t',
                 header=None, names=['genome', 'species', 'tax'], dtype=str)
tx['short'] = tx['tax'].str.split(';').str[-1].str.replace('s__', '', regex=False)
name_map = (tx[tx['species'].notna()].drop_duplicates('species').set_index('species')['short'].to_dict())
short = lambda sid: name_map.get(str(sid), '') or 'unclassified (no GTDB species name)'

call = pd.read_csv(f'{ROOT}/results/v3_20261223/diag/site_callable_per_species_primary.tsv', sep='\t',
                   dtype={'species': str})

def _call_count(v):
    """Integer callable-sample counts printed without a trailing .0 (holistic table hygiene)."""
    if pd.isna(v):
        return ''
    f = float(v)
    return int(round(f)) if abs(f - round(f)) < 1e-9 else f

rows = []
for co, d in canon.items():
    d = d.copy()
    d['q_BH'] = multipletests(d.perm_p, method='fdr_bh')[1]
    dd = d.merge(call[['species', 'median', 'p25', 'p75']], on='species', how='left')
    for _, r in dd.sort_values('perm_p').iterrows():
        rows.append({
            'cohort': co, 'species_id': r['species'], 'species_name': short(r['species']),
            'sites_used': int(r['sites_used']), 'matched_pairs': int(r['pairs']),
            'T_obs': round(float(r['T_obs']), 6), 'perm_p': round(float(r['perm_p']), 5),
            'q_BH': round(float(r['q_BH']), 4),
            'qin_callable_median_n': _call_count(r.get('median', np.nan)),
            'qin_callable_p25': _call_count(r.get('p25', np.nan)),
            'qin_callable_p75': _call_count(r.get('p75', np.nan)),
            'delta': round(float(r['delta']), 5), 'se_delta': round(float(r['se']), 5),
            'delta80': round(float(r['d80']), 4),
            'delta_RMS': round(float(r['delta_rms']), 5),
            'T_null_mean': round(float(r['T_null_mean']), 6),
        })
s2 = pd.DataFrame(rows)
s2.to_csv(f'{V18}/per_species.tsv', sep='\t', index=False)
# blank Qin callability columns for non-Qin rows (they only merge for Qin species)
# NOTE: callability is a Qin property; blank for Loomba/EPoS rows
for c in ['qin_callable_median_n', 'qin_callable_p25', 'qin_callable_p75']:
    s2.loc[s2.cohort != 'Qin', c] = np.nan
s2.to_csv(f'{T}/Table_S2_per_species_three_cohorts_v4.tsv', sep='\t', index=False)
print('S2 shape', s2.shape)

# ---------- meta-analysis (DerSimonian-Laird on delta, inverse-variance) ----------
long = []
for co, d in canon.items():
    for _, r in d.iterrows():
        long.append(dict(cohort=co.lower(), species=r['species'], pairs=r['pairs'], sites=r['sites_used'],
                         T_obs=r['T_obs'], perm_p=r['perm_p'], delta=r['delta'], se=r['se']))
long = pd.DataFrame(long)
mrows = []
for sp, g in long.groupby('species'):
    k = len(g)
    if k < 2:
        continue
    d = g.delta.values.astype(float); s = g.se.values.astype(float)
    if np.any(~np.isfinite(s)) or np.any(s <= 0):
        continue
    w = 1.0 / s**2
    fe = np.sum(w * d) / np.sum(w)
    Q = np.sum(w * (d - fe)**2); df = k - 1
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
    mrows.append(dict(species=sp, k=k, cohorts='+'.join(g.cohort), d1=g.delta.iloc[0], s1=g.se.iloc[0],
                      d2=g.delta.iloc[1], s2=g.se.iloc[1], d3=g.delta.iloc[2] if k > 2 else np.nan,
                      s3=g.se.iloc[2] if k > 2 else np.nan, fe=fe, se_fe=se_fe, p_fe=p_fe, re=re,
                      se_re=se_re, ci_lo=re - 1.96 * se_re, ci_hi=re + 1.96 * se_re, z=z, p_re=p_re,
                      Q=Q, df=df, p_Q=pQ, I2=I2, tau2=tau2,
                      same_sign=int(np.all(d > 0) or np.all(d < 0))))
meta = pd.DataFrame(mrows).sort_values('p_re')
meta['q_re'] = multipletests(meta.p_re.values, method='fdr_bh')[1]
meta['q_fe'] = multipletests(meta.p_fe.values, method='fdr_bh')[1]
cols = ['species', 'k', 'cohorts', 'd1', 's1', 'd2', 's2', 'd3', 's3', 'fe', 'se_fe', 'p_fe', 're', 'se_re',
        'ci_lo', 'ci_hi', 'z', 'p_re', 'Q', 'df', 'p_Q', 'I2', 'tau2', 'same_sign', 'q_re', 'q_fe']
meta[cols].to_csv(f'{V18}/meta_dl_species.tsv', sep='\t', index=False)
meta[cols].to_csv(f'{T}/Table_S7_meta_three_cohort_v4.tsv', sep='\t', index=False)

ms = dict(
    n_species_shared_ge2=int(len(meta)),
    k_counts={str(a): int(b) for a, b in meta.k.value_counts().items()},
    n_same_sign=int(meta.same_sign.sum()),
    median_I2=float(meta.I2.median()),
    iqr_I2=[float(meta.I2.quantile(.25)), float(meta.I2.quantile(.75))],
    frac_I2_gt50=float((meta.I2 > 50).mean()),
    n_I2_gt50=int((meta.I2 > 50).sum()),
    n_p_re_lt05=int((meta.p_re < 0.05).sum()), n_q_re_le05=int((meta.q_re <= 0.05).sum()),
    n_p_fe_lt05=int((meta.p_fe < 0.05).sum()), n_q_fe_le05=int((meta.q_fe <= 0.05).sum()),
    min_p_re=float(meta.p_re.min()), min_p_re_species=str(meta.species.iloc[0]),
    median_abs_re=float(meta.re.abs().median()), max_abs_re=float(meta.re.abs().max()),
    median_tau2=float(meta.tau2.median()),
)
cand = []
for sp in ['102057', '102580', '100271', '103694', '102545', '101378', '100041', '101300']:
    sub = meta[meta.species == sp]
    if len(sub):
        r = sub.iloc[0]
        cand.append(dict(species=sp, k=int(r.k), cohorts=r.cohorts, re=float(r.re),
                         ci_lo=float(r.ci_lo), ci_hi=float(r.ci_hi), p_re=float(r.p_re), I2=float(r.I2)))
ms['qin_candidates'] = cand
json.dump(ms, open(f'{V18}/meta_summary.json', 'w'), indent=1, ensure_ascii=False)

# ---------- shrinkage ----------
def fit_eb(y, v, prior_scale=0.05, ng=600):
    tau = np.linspace(1e-6, 0.30, ng); t2 = tau ** 2
    ll = np.array([-0.5 * (np.sum(np.log(v + t2[j])) + np.sum(y ** 2 / (v + t2[j]))) for j in range(ng)])
    lp = ll + stats.norm.logpdf(tau, 0, prior_scale); lp -= lp.max()
    w = np.exp(lp); w /= w.sum()
    sh = t2[:, None] / (t2[:, None] + v[None, :]); m = sh * y[None, :]
    psd = np.sqrt(t2[:, None] * v[None, :] / (t2[:, None] + v[None, :]))
    pm = (w[:, None] * m).sum(0)
    pv = (w[:, None] * (psd ** 2 + m ** 2)).sum(0) - pm ** 2
    psd_tot = np.sqrt(np.maximum(pv, 0.0))
    pgt = (w[:, None] * (stats.norm.sf((0.05 - m) / np.maximum(psd, 1e-300)) +
                         stats.norm.cdf((-0.05 - m) / np.maximum(psd, 1e-300)))).sum(0)
    return tau, w, pm, psd_tot, pgt

sh_rows, sh_sum = [], {}
for co in ['Qin', 'Loomba', 'EPoS']:
    g = s2[s2.cohort == co]
    y = g.delta.values; v = g.se_delta.values ** 2
    tau, w, pm, psd, pgt = fit_eb(y, v, 0.05)
    tau_med = float(np.sum(w * tau))
    sens = {}
    for sc in (0.02, 0.10):
        t2_, w2_, pm2_, psd2_, pgt2_ = fit_eb(y, v, sc)
        sens[f'{sc}'] = dict(tau_median=round(float(np.sum(w2_ * t2_)), 5),
                             max_abs_shrunk=round(float(np.abs(pm2_).max()), 5),
                             max_prob_gt005=float(np.max(pgt2_)))
    n_excl = int(((pm - 1.96 * psd) > 0).sum() + ((pm + 1.96 * psd) < 0).sum())
    sh_sum[co] = dict(n=int(len(g)), tau_posterior_median=round(tau_med, 5),
                      max_abs_shrunk=round(float(np.abs(pm).max()), 5),
                      median_abs_shrunk=round(float(np.median(np.abs(pm))), 5),
                      n_post_ci_excl0=n_excl,
                      max_prob_abs_gt005=float(np.max(pgt)),
                      n_prob_gt005_gt05=int((pgt > 0.5).sum()), prior_sensitivity=sens)
    for i, (_, r) in enumerate(g.iterrows()):
        sh_rows.append(dict(cohort=co, species_id=r.species_id, species_name=r.species_name,
                            delta=r.delta, se_delta=r.se_delta, delta_shrunk=round(float(pm[i]), 5),
                            post_sd=round(float(psd[i]), 5),
                            post_ci_lo=round(float(pm[i] - 1.96 * psd[i]), 5),
                            post_ci_hi=round(float(pm[i] + 1.96 * psd[i]), 5),
                            P_abs_delta_gt_005=float(pgt[i]), delta80=r.delta80, perm_p=r.perm_p))
sh = pd.DataFrame(sh_rows)
sh.to_csv(f'{V18}/shrinkage_per_species.tsv', sep='\t', index=False)
sh_tbl = sh.copy(); sh_tbl['P_abs_delta_gt_005'] = sh_tbl['P_abs_delta_gt_005'].map(lambda x: f'{x:.2e}')
sh_tbl.to_csv(f'{T}/Table_S13_shrinkage_v4.tsv', sep='\t', index=False)
json.dump(sh_sum, open(f'{V18}/shrinkage_summary.json', 'w'), indent=1)

# ---------- equivalence bounds ----------
eq = []
for _, r in s2.iterrows():
    d, se, d80 = float(r.delta), float(r.se_delta), float(r.delta80)
    lo, hi = d - 1.96 * se, d + 1.96 * se
    cmax = max(abs(lo), abs(hi))
    eq.append(dict(cohort=r.cohort.lower(), species=r.species_id, pairs=int(r.matched_pairs),
                   sites_used=int(r.sites_used), delta=d, se=se, ci_lo=lo, ci_hi=hi, d80=d80,
                   perm_p=float(r.perm_p), ci_max_abs=cmax, ratio_abs_delta_to_d80=abs(d) / d80,
                   within_bound=bool(cmax < d80)))
eq = pd.DataFrame(eq)
eq.to_csv(f'{V18}/equivalence_bounds.tsv', sep='\t', index=False)
esum = {}
for co in ['qin', 'loomba', 'epos']:
    x = eq[eq.cohort == co]
    esum[co] = dict(n=int(len(x)), frac_ci_within_d80=round(float(x.within_bound.mean()), 3),
                    n_not_within=int((~x.within_bound).sum()),
                    median_ci_max_abs=round(float(x.ci_max_abs.median()), 4),
                    median_d80=round(float(x.d80.median()), 4),
                    median_ratio=round(float(x.ratio_abs_delta_to_d80.median()), 3),
                    max_ratio=round(float(x.ratio_abs_delta_to_d80.max()), 3))
json.dump(esum, open(f'{V18}/equivalence_summary.json', 'w'), indent=1)

# ---------- print all summary numbers ----------
print('\n=== META ==='); print(json.dumps(ms, indent=1))
print('\n=== SHRINKAGE ==='); print(json.dumps(sh_sum, indent=1))
print('\n=== EQUIVALENCE ==='); print(json.dumps(esum, indent=1))
print('\nnot within bound:'); print(eq[~eq.within_bound].to_string())
print('\ntop meta p:'); print(meta[['species', 'k', 're', 'se_re', 'ci_lo', 'ci_hi', 'p_re', 'I2', 'same_sign']].head(10).to_string())
print('\nQin 102057:', s2[(s2.cohort == 'Qin') & (s2.species_id == '102057')].to_string())
print('\nQin nominal species delta/se:')
print(s2[s2.cohort == 'Qin'].nsmallest(8, 'perm_p')[['species_id', 'perm_p', 'delta', 'se_delta', 'delta80', 'delta_RMS']].to_string())
print('\ndelta_RMS summary:')
for co in ['Qin', 'Loomba', 'EPoS']:
    g = s2[s2.cohort == co]
    print(co, 'n>0', int((g.delta_RMS > 0).sum()), '/', len(g), 'median', g.delta_RMS.median(), 'max', g.delta_RMS.max(),
          'max species', g.loc[g.delta_RMS.idxmax(), 'species_id'], 'mean', round(g.delta_RMS.mean(), 5))
print('\nSE change (old vs new) hand check:')
for co, fn in [('Qin', 'qin_species.tsv'), ('Loomba', 'loomba_species.tsv')]:
    o = pd.read_csv(f'{ROOT}/results/v15_20261222/canon/{fn}', sep='\t', dtype={'species': str})
    n = pd.read_csv(f'{V18}/canon/{fn}', sep='\t', dtype={'species': str})
    m = o.merge(n, on='species', suffixes=('_o', '_n'))
    print(co, 'rel se change median %.3f, max %.3f' % ((m.se_n / m.se_o - 1).abs().median(), (m.se_n / m.se_o - 1).abs().max()))
print('\nmeta old vs new key numbers:')
old = json.load(open(f'{ROOT}/results/v15_20261222/meta_summary.json'))
for k in ['n_p_re_lt05', 'min_p_re', 'min_p_re_species', 'n_same_sign', 'median_I2']:
    print(k, old.get(k), '->', ms.get(k))
