#!/usr/bin/env python3
"""loomba_step3_build.py — build per-block GEMMA inputs for the Loomba diagnostic
Step 3 sensitivity analyses (PH-04 / Major 7).

Blocks: 103681 (the excess block), 102506 and 102321 (the two largest blocks).
For each block, re-derives the carrier set (mean_cov >= 10, in metadata, >=20)
and the site filter (call rate >= 0.50 among carriers) exactly as m3_lmm_v3.py,
then writes:
  geno/<sp>.imp.txt   mean-imputed genotypes (baseline, as v1)
  geno/<sp>.na.txt    genotypes with NA kept (complete-case per site)
  pheno/<sp>.P.txt    phenotype vector (outcome_binary)
  pheno/<sp>.C.txt    covariate file (intercept + mean coverage)
  geno/<sp>.sites.txt list of sites written (order preserved)

Run on AWS instance:
  python3 loomba_step3_build.py --data /mnt/vol250r/opt/m3/salvaged_data1000g_20261124 \
      --out /home/ubuntu/m3v4/loomba_diag
"""
import argparse
import gzip
import os
import json

import numpy as np
import pandas as pd

CARRIER_COV = 10.0
MIN_CARRIERS = 20
MIN_CALL = 0.50
BLOCKS = ['103681', '102506', '102321']


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--data', required=True)
    ap.add_argument('--out', required=True)
    args = ap.parse_args()
    D, OUT = args.data, args.out
    gdir = os.path.join(OUT, 'geno')
    pdir = os.path.join(OUT, 'pheno')
    os.makedirs(gdir, exist_ok=True)
    os.makedirs(pdir, exist_ok=True)

    meta = {}
    with open(os.path.join(D, 'metadata', 'loomba_samplesheet.tsv')) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        i_sid, i_out = hdr.index('sample_id'), hdr.index('outcome_binary')
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) <= max(i_sid, i_out):
                continue
            try:
                meta[p[i_sid]] = int(p[i_out])
            except ValueError:
                continue

    cov = {}
    with open(os.path.join(D, 'matrix', 'species_cov.tsv')) as f:
        for line in f:
            p = line.rstrip('\n').split('\t')
            if len(p) < 3 or p[0] == 'sample':
                continue
            try:
                cov.setdefault(p[1], {})[p[0]] = float(p[2])
            except ValueError:
                continue

    lmm = pd.read_csv(os.path.join(D, 'lmm', 'lmm_results.tsv'), sep='\t', dtype={'species': str})
    tested = {s: set(g['site']) for s, g in lmm.groupby('species')}

    with gzip.open(os.path.join(D, 'matrix', 'loomba_dosage.tsv.gz'), 'rt') as f:
        hdr = f.readline().rstrip('\n').split('\t')
        samples = hdr[1:]
    pres = {}
    for sp in BLOCKS:
        keep = [s for s in samples if s in meta and cov.get(sp, {}).get(s, 0.0) >= CARRIER_COV]
        assert len(keep) >= MIN_CARRIERS, (sp, len(keep))
        pres[sp] = keep
        with open(os.path.join(pdir, f'{sp}.P.txt'), 'w') as fp:
            for s in keep:
                fp.write(f'{meta[s]}\n')
        with open(os.path.join(pdir, f'{sp}.C.txt'), 'w') as fc:
            for s in keep:
                fc.write(f'1\t{cov[sp][s]:.4f}\n')
    print('carriers', {sp: len(pres[sp]) for sp in BLOCKS}, flush=True)

    idx = {s: i for i, s in enumerate(samples)}
    handles_imp = {sp: open(os.path.join(gdir, f'{sp}.imp.txt'), 'w') for sp in BLOCKS}
    handles_na = {sp: open(os.path.join(gdir, f'{sp}.na.txt'), 'w') for sp in BLOCKS}
    written = {sp: [] for sp in BLOCKS}
    n_na_total = {sp: 0 for sp in BLOCKS}
    n_cells_total = {sp: 0 for sp in BLOCKS}

    with gzip.open(os.path.join(D, 'matrix', 'loomba_dosage.tsv.gz'), 'rt') as f:
        f.readline()
        for line in f:
            cols = line.rstrip('\n').split('\t')
            site = cols[0]
            sp = site.split('|', 1)[0]
            if sp not in handles_imp or site not in tested[sp]:
                continue
            ps = pres[sp]
            row = [cols[1 + idx[s]] for s in ps]
            num = [float(x) for x in row if x != 'NA']
            if len(num) < MIN_CALL * len(ps):
                continue
            mu = sum(num) / len(num)
            parts = site.split('|')
            alleles = parts[2].split('>') if len(parts) > 2 and '>' in parts[2] else ['0', '1']
            a1, a2 = alleles[0], alleles[-1]
            g_imp = ' '.join(('%.3f' % mu) if x == 'NA' else x for x in row)
            g_na = ' '.join(row)
            handles_imp[sp].write(f'{site} {a1} {a2} {g_imp}\n')
            handles_na[sp].write(f'{site} {a1} {a2} {g_na}\n')
            written[sp].append(site)
            n_na_total[sp] += sum(1 for x in row if x == 'NA')
            n_cells_total[sp] += len(row)
    for h in list(handles_imp.values()) + list(handles_na.values()):
        h.close()

    summary = {}
    for sp in BLOCKS:
        ws = set(written[sp])
        missing = tested[sp] - ws
        summary[sp] = dict(n_written=len(written[sp]), n_tested=len(tested[sp]),
                           n_tested_not_written=len(missing), n_carriers=len(pres[sp]),
                           na_frac=round(n_na_total[sp] / n_cells_total[sp], 4))
        with open(os.path.join(gdir, f'{sp}.sites.txt'), 'w') as fs:
            fs.write('\n'.join(written[sp]) + '\n')
        print(sp, summary[sp], flush=True)
    with open(os.path.join(OUT, 'step3_build_summary.json'), 'w') as f:
        json.dump(summary, f, indent=1)
    print('DONE build')


if __name__ == '__main__':
    main()
