#!/usr/bin/env python3
"""loomba_step2_missing.py — Step 2 of Loomba_diagnostic_plan.md (PH-04 / Major 7).

Re-derives, for the 15 species blocks tested by the Loomba v1 site-level LMM,
the per-site call rate and imputation/fill characteristics of the dosage matrix,
plus eigen-diagnostics of the per-block kinship matrix used by GEMMA.

Run on the AWS instance (data volume mounted at /mnt/vol250r):
  python3 loomba_step2_missing.py \
     --data /mnt/vol250r/opt/m3/salvaged_data1000g_20261124 \
     --out  /home/ubuntu/m3v4/loomba_diag

Outputs (in --out):
  block_missing_summary.tsv   one row per block
  site_stats_<species>.tsv.gz  per-site stats for STEP3_BLOCKS only
"""
import argparse
import gzip
import json
import os

import numpy as np
import pandas as pd

CARRIER_COV = 10.0
MIN_CARRIERS = 20
MIN_CALL = 0.50
MIN_SITES = 20
STEP3_BLOCKS = ['103681', '102506', '102321']


def read_meta(path):
    meta = {}
    with open(path) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        i_sid = hdr.index('sample_id')
        i_out = hdr.index('outcome_binary')
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) <= max(i_sid, i_out):
                continue
            try:
                meta[p[i_sid]] = int(p[i_out])
            except ValueError:
                continue
    return meta


def read_cov(path):
    cov = {}
    with open(path) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 3 or p[0] == 'sample':
                continue
            try:
                cov.setdefault(p[1], {})[p[0]] = float(p[2])
            except ValueError:
                continue
    return cov


def kin_diag(path):
    """Eigen-diagnostics of the block kinship matrix (n x n, includes intercept col?)."""
    k = np.loadtxt(path)
    n = k.shape[0]
    w = np.linalg.eigvalsh(k)
    w = np.sort(w)
    return dict(
        kin_n=int(n),
        kin_trace=round(float(np.trace(k)), 3),
        kin_diag_med=round(float(np.median(np.diag(k))), 4),
        kin_offdiag_mean=round(float((k.sum() - np.trace(k)) / (n * (n - 1))), 4),
        kin_eig_max=round(float(w.max()), 3),
        kin_eig_min=round(float(w.min()), 4),
        kin_eig_median=round(float(np.median(w)), 4),
        kin_eig_ratio=round(float(w.max() / max(w.min(), 1e-12)), 1),
        kin_eig_pos_frac=round(float((w > 1e-8).mean()), 3),
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    D = args.data
    meta = read_meta(os.path.join(D, 'metadata', 'loomba_samplesheet.tsv'))
    cov = read_cov(os.path.join(D, 'matrix', 'species_cov.tsv'))
    lmm = pd.read_csv(os.path.join(D, 'lmm', 'lmm_results.tsv'), sep='\t', dtype={'species': str})
    tested = {s: set(g['site']) for s, g in lmm.groupby('species')}
    blocks = list(tested.keys())
    print('blocks', len(blocks), 'tested sites', sum(len(v) for v in tested.values()), flush=True)

    # carrier sets exactly as v3 (mean_cov >= 10, sample in meta)
    pres = {}
    for sp in blocks:
        keep = [s for s in meta if cov.get(sp, {}).get(s, 0.0) >= CARRIER_COV]
        pres[sp] = keep
    print('carriers:', {sp: len(pres[sp]) for sp in blocks}, flush=True)

    mat_path = os.path.join(D, 'matrix', 'loomba_dosage.tsv.gz')
    with gzip.open(mat_path, 'rt') as f:
        hdr = f.readline().rstrip('\n').split('\t')
        samples = hdr[1:]
        idx = {s: i for i, s in enumerate(samples)}
        # per-block accumulators: for each tested site keep stats
        acc = {sp: [] for sp in blocks}
        dropped_call = {sp: 0 for sp in blocks}
        n_all = {sp: 0 for sp in blocks}
        maxval = 0.0
        nline = 0
        for line in f:
            nline += 1
            sp = line[:line.find('|')] if '|' in line[:12] else line.split('\t', 1)[0]
            if sp not in acc:
                continue
            cols = line.rstrip('\n').split('\t')
            site = cols[0]
            n_all[sp] += 1
            if site not in tested[sp]:
                continue
            ps = pres[sp]
            row = [cols[1 + idx[s]] for s in ps]
            num = [float(x) for x in row if x != 'NA']
            if len(num) < MIN_CALL * len(ps):
                dropped_call[sp] += 1
                continue
            n_present = len(num)
            m = n_present / len(ps)
            a = np.array(num, dtype=float)
            af = float(a.mean() / 2.0)
            acc[sp].append((site, n_present, round(m, 3), round(af, 4),
                             round(float(a.std()), 4), int((a > 0).sum())))
            if nline % 500000 == 0:
                print('line', nline, flush=True)
    print('scanned lines', nline, flush=True)

    rows = []
    for sp in blocks:
        d = pd.DataFrame(acc[sp], columns=['site', 'n_present', 'call_rate', 'af', 'sd_dosage', 'n_pos'])
        n_car = len(pres[sp])
        kd = {}
        kp = os.path.join(D, 'lmm', 'output', f'k_{sp}.cXX.txt')
        if os.path.exists(kp):
            kd = kin_diag(kp)
        covc = np.array([cov[sp][s] for s in pres[sp]])
        r = dict(
            species=sp,
            n_tested=len(d),
            n_matrix_sites=int(n_all[sp]),
            n_dropped_call=float(dropped_call[sp]),
            n_carriers=int(n_car),
            mean_call_rate=round(float(d.call_rate.mean()), 3),
            median_call_rate=round(float(d.call_rate.median()), 3),
            frac_sites_call_lt060=round(float((d.call_rate < 0.60).mean()), 3),
            median_n_present=float(d.n_present.median()),
            median_sd_dosage=round(float(d.sd_dosage.median()), 3),
            frac_sites_zero_sd=round(float((d.sd_dosage == 0).mean()), 4),
            frac_sites_single_carrier=round(float((d.n_pos <= 1).mean()), 3),
            median_af=round(float(d.af.median()), 4),
            frac_af_lt002=round(float((d.af < 0.02).mean()), 3),
            median_carrier_cov=round(float(np.median(covc)), 2),
        )
        r.update(kd)
        rows.append(r)
        if sp in STEP3_BLOCKS:
            d.to_csv(os.path.join(args.out, f'site_stats_{sp}.tsv.gz'), sep='\t', index=False,
                     compression='gzip')
            print('wrote site stats', sp, len(d), flush=True)

    b = pd.DataFrame(rows)
    b.to_csv(os.path.join(args.out, 'block_missing_summary.tsv'), sep='\t', index=False)
    print(b.to_string(index=False))

    # quick within-block checks for the 3 step-3 blocks: p vs call_rate / af
    for sp in STEP3_BLOCKS:
        p = os.path.join(args.out, f'site_stats_{sp}.tsv.gz')
        if not os.path.exists(p):
            continue
        d = pd.read_csv(p, sep='\t')
        g = lmm[lmm['species'] == sp][['site', 'af', 'p_wald', 'beta', 'se']]
        m = d.merge(g, on='site', how='left', suffixes=('', '_lmm'))
        from scipy.stats import spearmanr
        if m['p_wald'].notna().sum() > 10:
            rho_call = spearmanr(m['call_rate'], m['p_wald']).statistic
            rho_af = spearmanr(m['af'], m['p_wald']).statistic
            rho_n = spearmanr(m['n_present'], m['p_wald']).statistic
            print(f'{sp}: spearman(p, call)={rho_call:.3f} spearman(p, af)={rho_af:.3f} '
                  f'spearman(p, n_present)={rho_n:.3f}')

    with open(os.path.join(args.out, 'step2_summary.json'), 'w') as f:
        json.dump({'n_blocks': len(blocks), 'meta_samples': len(meta),
                   'carrier_cov': CARRIER_COV, 'min_call': MIN_CALL}, f, indent=1)
    print('DONE step2')


if __name__ == '__main__':
    main()
