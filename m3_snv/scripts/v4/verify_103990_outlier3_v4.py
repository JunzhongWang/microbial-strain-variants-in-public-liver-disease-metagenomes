"""verify_103990_outlier3_v4.py — local re-fit (n=157) of the EPoS 103990 callability GLM
after excluding the three read-share outlier samples (share > 0.1%), using the
sample-level table saved by diag_epos_103990_v4.py.  Reproduces the exclusion
numbers quoted in Results / Note S1 from a saved artifact (no cluster read needed).
"""
import json, numpy as np, pandas as pd, statsmodels.api as sm
from patsy import dmatrix
from scipy import stats

TSV = 'results/v18_20261224/epos_case/diag_103990_samples_v4.tsv'
OUT = 'results/v18_20261224/epos_case/diag_103990_outliers3_v4.json'
d = pd.read_csv(TSV, sep='\t')
NSv_all = 13766.0  # eligible sites for 103990 (diag json: n_sites)

def fit(X, y, NSv):
    r = sm.GLM(y, X, family=sm.families.Binomial(), freq_weights=NSv).fit(scale=1.0, maxiter=200)
    b = float(r.params[1]); mu = np.clip(np.asarray(r.fittedvalues, float), 1e-9, 1 - 1e-9)
    chi2 = float(np.sum(NSv * (y - mu) ** 2 / (mu * (1 - mu))))
    phi = chi2 / max(len(y) - X.shape[1], 1)
    se = float(r.bse[1]) * np.sqrt(phi)
    z = b / se if se > 0 else np.nan
    p = float(2 * stats.norm.sf(abs(z))) if np.isfinite(z) else np.nan
    return dict(or_=float(np.exp(np.clip(b, -30, 30))), p=p, phi=phi, beta=b)

def run(mask, label):
    s = d[mask].reset_index(drop=True)
    y = s['y'].to_numpy(float); ca = s['case'].to_numpy(float)
    sh = s['share'].to_numpy(float); tot = s['total_reads'].to_numpy(float)
    NS = np.full(len(y), NSv_all)
    lg = np.log10(sh); lt = np.log10(tot)
    Bm = np.asarray(dmatrix('bs(lg, df=3, degree=3, include_intercept=False)', {'lg': lg}))
    X2 = np.column_stack([np.ones(len(y)), ca, lg, lt])
    X3 = np.column_stack([np.ones(len(y)), ca, Bm, lt])
    return dict(label=label, n=int(len(y)), n_case=int(ca.sum()), n_ctrl=int((1 - ca).sum()),
                m2=fit(X2, y, NS), m3=fit(X3, y, NS))

allm = run(np.ones(len(d), bool), 'all')
drop3 = run(d['share'].to_numpy(float) <= 1e-3, 'drop_share_gt_0.1pct')
assert allm['n'] == 160 and drop3['n'] == 157, (allm['n'], drop3['n'])
# sanity: all-sample fit must match the archived diagnostic
ref = json.load(open('results/v18_20261224/epos_case/diag_103990_epos_v4.json'))
assert abs(allm['m2']['or_'] - ref['model']['m2']['or_']) < 1e-3
assert abs(allm['m3']['or_'] - ref['model']['m3']['or_']) < 1e-3
assert abs(allm['m3']['phi'] - ref['model']['m3']['phi']) < 1e-2
out = dict(generated_by='scripts/v4/verify_103990_outlier3_v4.py',
           input=TSV, n_sites=NSv_all,
           excluded_samples=d.loc[d['share'] > 1e-3, ['sample', 'case', 'share']].to_dict('records'),
           all=allm, drop3=drop3)
json.dump(out, open(OUT, 'w'), indent=1)
for m in (allm, drop3):
    print(m['label'], m['n'], m['n_case'], m['n_ctrl'],
          'm2 or=%.4g p=%.4g phi=%.4g | m3 or=%.4g p=%.4g phi=%.4g' % (
              m['m2']['or_'], m['m2']['p'], m['m2']['phi'], m['m3']['or_'], m['m3']['p'], m['m3']['phi']))
