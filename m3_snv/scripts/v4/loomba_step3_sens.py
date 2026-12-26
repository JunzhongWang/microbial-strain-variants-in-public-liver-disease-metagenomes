#!/usr/bin/env python3
"""loomba_step3_sens.py — GEMMA sensitivity variants for the Loomba diagnostic (Step 3).

Variants per block (103681, 102506, 102321):
  base      imputed genotypes + block kinship (v1 baseline; must reproduce 629/1288/799)
  lm_imp    imputed genotypes, linear model without kinship (-lm 1)
  na_kbase  genotypes with NA (GEMMA internal handling, -miss 1) + block kinship
  kcc       kinship recomputed from NA genotypes (-gk 1, -miss 1)
  na_kcc    NA genotypes + kcc kinship (-lmm 1, -miss 1)
The genuine per-SNP complete-case analysis (sample deletion) is done separately
in loomba_step3_cc.py because GEMMA imputes NA at the mean internally.

Run on AWS instance from /home/ubuntu/m3v4/loomba_diag .
"""
import os
import subprocess
import time

import numpy as np
import pandas as pd
from scipy.stats import chi2

OUT = '/home/ubuntu/m3v4/loomba_diag'
GEMMA = '/mnt/vol250r/opt/m3/bin/gemma'
DATA = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124'
KBASE = f'{DATA}/lmm/output'
BLOCKS = ['103681', '102506', '102321']
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')


def run(cmd, cwd):
    t0 = time.time()
    r = subprocess.run(cmd, cwd=cwd, env=ENV, capture_output=True, text=True)
    dt = time.time() - t0
    if r.returncode != 0:
        print('FAIL', ' '.join(cmd[-8:]), r.stderr[-300:], flush=True)
    return dt, r.returncode


def stats(assoc_path):
    d = pd.read_csv(assoc_path, sep='\t')
    p = d['p_wald'].astype(float).values
    p = p[np.isfinite(p)]
    c2 = chi2.isf(p, 1)
    m = p <= 0.5
    lam = np.median(c2) / chi2.ppf(0.5, 1)
    lam_t = np.median(c2[m]) / chi2.ppf(0.75, 1) if m.sum() else np.nan
    return dict(n=len(p), n05=int((p < 0.05).sum()), e05=round(0.05 * len(p), 1),
                n001=int((p < 1e-3).sum()), min_p=float(p.min()),
                med_p=round(float(np.median(p)), 3),
                lambda_=round(float(lam), 3), lambda_trim=round(float(lam_t), 3),
                med_l_remle=round(float(np.median(d['l_remle'].values)), 4) if 'l_remle' in d.columns else np.nan)


def main():
    rows = []
    for sp in BLOCKS:
        wd = os.path.join(OUT, 'gemma', sp)
        os.makedirs(os.path.join(wd, 'output'), exist_ok=True)
        g_imp = os.path.join(OUT, 'geno', f'{sp}.imp.txt')
        g_na = os.path.join(OUT, 'geno', f'{sp}.na.txt')
        P = os.path.join(OUT, 'pheno', f'{sp}.P.txt')
        C = os.path.join(OUT, 'pheno', f'{sp}.C.txt')
        kb = os.path.join(KBASE, f'k_{sp}.cXX.txt')

        cmds = [
            ('base', [GEMMA, '-g', g_imp, '-p', P, '-c', C, '-k', kb, '-lmm', '1', '-o', f'base_{sp}']),
            ('lm_imp', [GEMMA, '-g', g_imp, '-p', P, '-c', C, '-lm', '1', '-o', f'lm_imp_{sp}']),
            ('kcc', [GEMMA, '-g', g_na, '-p', P, '-c', C, '-miss', '1', '-gk', '1', '-o', f'kcc_{sp}']),
        ]
        for name, cmd in cmds:
            dt, rc = run(cmd, wd)
            print(f'{sp} {name} rc={rc} {dt:.2f}s', flush=True)
        for name, kfile in [('na_kbase', kb), ('na_kcc', os.path.join(wd, 'output', f'kcc_{sp}.cXX.txt'))]:
            cmd = [GEMMA, '-g', g_na, '-p', P, '-c', C, '-miss', '1', '-k', kfile, '-lmm', '1', '-o', f'{name}_{sp}']
            dt, rc = run(cmd, wd)
            print(f'{sp} {name} rc={rc} {dt:.2f}s', flush=True)

        for name in ['base', 'lm_imp', 'na_kbase', 'na_kcc']:
            ap = os.path.join(wd, 'output', f'{name}_{sp}.assoc.txt')
            if not os.path.exists(ap):
                print('MISSING', ap)
                continue
            s = stats(ap)
            s.update(species=sp, variant=name)
            rows.append(s)
            print(sp, name, s, flush=True)

    res = pd.DataFrame(rows)[['species', 'variant', 'n', 'n05', 'e05', 'n001', 'min_p', 'med_p',
                              'lambda_', 'lambda_trim', 'med_l_remle']]
    res.to_csv(os.path.join(OUT, 'step3_sens_summary.tsv'), sep='\t', index=False)
    print(res.to_string(index=False))
    print('DONE step3 sens')


if __name__ == '__main__':
    main()
