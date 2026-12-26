#!/usr/bin/env python3
"""loomba_step3_perm.py — label-permutation calibration of the Loomba block-level
LMM null distribution (Step 3.3 of Loomba_diagnostic_plan.md; PH-04 / Major 7).

For a block (default 103681), permute the binary outcome vector across the block's
carrier samples N_PERM times and re-run the exact v1 pipeline:
  gemma -g <sp>.imp.txt -p P_perm -c <sp>.C.txt -k k_<sp>.cXX.txt -lmm 1
recording per permutation: number of p<0.05, p<0.001, min p, median-based lambda,
trimmed lambda, median p and p-value bin counts.

Resume-safe: done permutations are read back from the checkpoint TSV.

  python3 loomba_step3_perm.py --block 103681 --nperm 1000
"""
import argparse
import os
import subprocess
import time

import numpy as np
import pandas as pd
from scipy.stats import chi2

OUT = '/home/ubuntu/m3v4/loomba_diag'
GEMMA = '/mnt/vol250r/opt/m3/bin/gemma'
DATA = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124'
ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
BINS = [0, 1e-4, 1e-3, 0.01, 0.05, 0.2, 0.4, 0.6, 0.8, 1.0001]
COLS = (['perm', 'n', 'n05', 'n001', 'min_p', 'med_p', 'lambda', 'lambda_trim']
        + [f'bin_{i}' for i in range(len(BINS) - 1)])


def run_perm(sp, y_perm, seed, wd):
    ppath = os.path.join(wd, 'P_perm.txt')
    with open(ppath, 'w') as f:
        f.write('\n'.join(str(int(v)) for v in y_perm) + '\n')
    cmd = [GEMMA, '-g', os.path.join(OUT, 'geno', f'{sp}.imp.txt'), '-p', ppath,
           '-c', os.path.join(OUT, 'pheno', f'{sp}.C.txt'),
           '-k', os.path.join(DATA, 'lmm', 'output', f'k_{sp}.cXX.txt'),
           '-lmm', '1', '-o', f'perm_{sp}']
    r = subprocess.run(cmd, cwd=wd, env=ENV, capture_output=True, text=True)
    ap = os.path.join(wd, 'output', f'perm_{sp}.assoc.txt')
    if r.returncode != 0 or not os.path.exists(ap):
        raise RuntimeError(f'gemma failed: {r.stderr[-300:]}')
    d = pd.read_csv(ap, sep='\t')
    p = d['p_wald'].astype(float).values
    p = p[np.isfinite(p)]
    c2 = chi2.isf(p, 1)
    m = p <= 0.5
    lam = np.median(c2) / chi2.ppf(0.5, 1)
    lam_t = np.median(c2[m]) / chi2.ppf(0.75, 1) if m.sum() else np.nan
    obs, _ = np.histogram(p, bins=BINS)
    row = [seed, len(p), int((p < 0.05).sum()), int((p < 1e-3).sum()), float(p.min()),
           float(np.median(p)), float(lam), float(lam_t)] + [int(x) for x in obs]
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--block', default='103681')
    ap.add_argument('--nperm', type=int, default=1000)
    ap.add_argument('--seed', type=int, default=20261224)
    args = ap.parse_args()
    sp = args.block
    wd = os.path.join(OUT, 'perm', sp)
    os.makedirs(os.path.join(wd, 'output'), exist_ok=True)
    ck = os.path.join(OUT, f'perm_{sp}.tsv')
    done = set()
    if os.path.exists(ck):
        prev = pd.read_csv(ck, sep='\t')
        done = set(prev['perm'].astype(int).tolist())
        print('resume: already', len(done), flush=True)

    y0 = np.array([int(x) for x in open(os.path.join(OUT, 'pheno', f'{sp}.P.txt')) if x.strip()])
    rng_master = np.random.default_rng(args.seed)
    # pre-generate a single stream so resume is deterministic
    perms = {}
    for k in range(args.nperm):
        idx = rng_master.permutation(len(y0))
        perms[k] = y0[idx]

    new = not os.path.exists(ck)
    fh = open(ck, 'a')
    if new:
        fh.write('\t'.join(COLS) + '\n')
        fh.flush()
    t0 = time.time()
    n_new = 0
    for k in range(args.nperm):
        if k in done:
            continue
        row = run_perm(sp, perms[k], k, wd)
        fh.write('\t'.join(str(x) for x in row) + '\n')
        fh.flush()
        n_new += 1
        if n_new % 25 == 0:
            el = time.time() - t0
            print(f'{sp} perm {k} ({n_new} new) {el:.0f}s elapsed, {el / n_new:.2f}s/perm', flush=True)
    fh.close()
    print('DONE', sp, 'new', n_new, 'total', len(done) + n_new, flush=True)


if __name__ == '__main__':
    main()
