#!/usr/bin/env python3
"""loomba_step3_cc.py — genuine per-SNP complete-case LMM Wald test for the
Loomba diagnostic (Step 3.1 of Loomba_diagnostic_plan.md).

GEMMA imputes NA genotypes at the SNP mean internally (verified: -miss 1 run on
the NA file reproduces the mean-imputed baseline to 1e-6), so a true complete-case
analysis (drop samples with missing genotype at that SNP) cannot be obtained from
GEMMA directly. This script implements the comparable GLS/Wald test:

  per SNP i, on samples S_i with observed genotype:
    y_S ~ N(C_S b + x_S beta, sigma_e^2 * (lambda * K_SS + I))
  lambda fixed at the block null-model estimate (pve/(1-pve) from GEMMA -lmm 1
  log). Wald z = beta / se(beta), p = chi2.sf(z^2, 1).

Sanity checks included:
  - gls_imp : same test on all samples with the mean-imputed genotypes (should
              track GEMMA baseline p-values closely; difference only from
              per-SNP vs block-level lambda estimation)
  - gls_cc  : complete-case (observed-only samples), same block kinship + lambda
  - gls_cc_lm : complete-case, no kinship (V = I; ordinary least squares)
"""
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import chi2, t as _tdist
from scipy import stats
from scipy.linalg import cho_factor, cho_solve

OUT = '/home/ubuntu/m3v4/loomba_diag'
BLOCKS = ['103681', '102506', '102321']


def read_geno(path):
    sites, alleles, G = [], [], []
    with open(path) as f:
        for line in f:
            p = line.rstrip('\n').split(' ')
            sites.append(p[0])
            alleles.append((p[1], p[2]))
            row = []
            for x in p[3:]:
                row.append(np.nan if x == 'NA' else float(x))
            G.append(row)
    return sites, alleles, np.array(G, dtype=float)


def read_vec(path):
    return np.array([float(x.strip()) for x in open(path) if x.strip()])


def read_cov(path):
    return np.array([[float(v) for v in l.split()] for l in open(path) if l.strip()])


def pve_from_log(logpath):
    if not os.path.exists(logpath):
        return np.nan
    t = open(logpath, errors='ignore').read()
    m = re.search(r'pve estimate[^=]*=\s*([0-9.eE+-]+)', t)
    return float(m.group(1)) if m else np.nan


def wald_gls(y, C, x, V):
    """GLS Wald test for x coefficient; V is n x n covariance up to sigma_e^2."""
    c, low = cho_factor(V, lower=True)
    X = np.column_stack([C, x])
    XtV = cho_solve((c, low), X)      # V^{-1} X
    XtViX = X.T @ XtV
    beta = np.linalg.solve(XtViX, XtV.T @ y)
    r = y - X @ beta
    Vinv_r = cho_solve((c, low), r)
    dof = len(y) - X.shape[1]
    s2 = float(r @ Vinv_r) / dof
    var_b = s2 * np.linalg.inv(XtViX)
    se = np.sqrt(var_b[-1, -1])
    if not np.isfinite(se) or se <= 0:
        return np.nan, np.nan
    z = beta[-1] / se
    # GEMMA's Wald p-value uses a t reference distribution with df = n - n_params
    # (verified against GEMMA output: n=28, 3 fixed effects -> df 25), not chi2.
    return beta[-1], float(2 * stats.t.sf(abs(z), dof))


def stats_from_p(p):
    p = p[np.isfinite(p)]
    c2 = chi2.isf(p, 1)
    m = p <= 0.5
    lam = np.median(c2) / chi2.ppf(0.5, 1)
    lam_t = np.median(c2[m]) / chi2.ppf(0.75, 1) if m.sum() else np.nan
    return dict(n=len(p), n05=int((p < 0.05).sum()), e05=round(0.05 * len(p), 1),
                n001=int((p < 1e-3).sum()), min_p=float(p.min()),
                med_p=round(float(np.median(p)), 3),
                lambda_=round(float(lam), 3), lambda_trim=round(float(lam_t), 3))


def main():
    rows = []
    for sp in BLOCKS:
        gdir = os.path.join(OUT, 'geno')
        g_imp = os.path.join(OUT, 'geno', f'{sp}.imp.txt')
        g_na = os.path.join(OUT, 'geno', f'{sp}.na.txt')
        P = read_vec(os.path.join(OUT, 'pheno', f'{sp}.P.txt'))
        C = read_cov(os.path.join(OUT, 'pheno', f'{sp}.C.txt'))
        n = len(P)
        K = np.loadtxt(f'/mnt/vol250r/opt/m3/salvaged_data1000g_20261124/lmm/output/k_{sp}.cXX.txt')
        assert K.shape == (n, n)

        pve = pve_from_log(os.path.join(OUT, 'gemma', sp, 'output', f'base_{sp}.log.txt'))
        lam = pve / (1 - pve)
        print(f'{sp}: pve={pve:.5f} lambda_block={lam:.4f}', flush=True)

        sites_na, al_na, Gna = read_geno(g_na)
        sites_im, al_im, Gimp = read_geno(g_imp)
        assert sites_na == sites_im

        n_s = len(sites_na)
        p_imp = np.full(n_s, np.nan)
        p_cc = np.full(n_s, np.nan)
        p_cc_lm = np.full(n_s, np.nan)
        n_obs = np.zeros(n_s, dtype=int)
        Vfull = lam * K + np.eye(n)

        for i in range(n_s):
            x_im = Gimp[i]
            b, p = wald_gls(P, C, x_im, Vfull)
            p_imp[i] = p

            x = Gna[i]
            m = np.isfinite(x)
            n_obs[i] = int(m.sum())
            if m.sum() < 10:
                continue
            if m.all():
                b, p = wald_gls(P, C, x, Vfull)
            else:
                Vsub = lam * K[np.ix_(m, m)] + np.eye(m.sum())
                b, p = wald_gls(P[m], C[m], x[m], Vsub)
            p_cc[i] = p
            _, p2 = wald_gls(P[m], C[m], x[m], np.eye(m.sum()))
            p_cc_lm[i] = p2

        base = pd.read_csv(os.path.join(OUT, 'gemma', sp, 'output', f'base_{sp}.assoc.txt'), sep='\t')
        assert list(base['rs']) == sites_na
        p_geo = base['p_wald'].astype(float).values

        # correlations (log10 scale)
        from scipy.stats import spearmanr
        lg = lambda a: -np.log10(np.clip(a, 1e-300, 1))
        r_imp = np.corrcoef(lg(p_imp), lg(p_geo))[0, 1]
        mfin = np.isfinite(p_cc)
        r_cc = np.corrcoef(lg(p_cc[mfin]), lg(p_geo[mfin]))[0, 1]
        sp_cc = spearmanr(p_cc[mfin], p_geo[mfin]).statistic
        print(f'{sp}: corr(logp gls_imp, gemma)={r_imp:.4f} | corr(logp cc, gemma)={r_cc:.4f} '
              f'spearman={sp_cc:.3f} | n_obs median={np.median(n_obs):.0f}', flush=True)

        for name, p in [('gls_imp', p_imp), ('gls_cc', p_cc), ('gls_cc_lm', p_cc_lm)]:
            s = stats_from_p(p)
            s.update(species=sp, variant=name)
            rows.append(s)
            print(sp, name, s, flush=True)

        out = pd.DataFrame(dict(site=sites_na, n_obs=n_obs,
                                p_gls_imp=p_imp, p_gls_cc=p_cc, p_gls_cc_lm=p_cc_lm,
                                p_gemma=p_geo))
        out.to_csv(os.path.join(OUT, f'cc_{sp}.tsv.gz'), sep='\t', index=False, compression='gzip')
        print('wrote cc', sp, flush=True)

    res = pd.DataFrame(rows)[['species', 'variant', 'n', 'n05', 'e05', 'n001', 'min_p', 'med_p',
                              'lambda_', 'lambda_trim']]
    res.to_csv(os.path.join(OUT, 'step3_cc_summary.tsv'), sep='\t', index=False)
    print(res.to_string(index=False))
    print('DONE step3 cc')


if __name__ == '__main__':
    main()
