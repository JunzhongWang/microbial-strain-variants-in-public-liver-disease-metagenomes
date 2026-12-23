#!/usr/bin/env python3
# EPoS stage2-lite：只做三件事 —— 物种覆盖度、剂量矩阵组装、完整性核对
# 不做 LMM（D 路线用的是 fst_probe_generic.py）
import gzip, os, time, collections
import numpy as np

P = '/data/pipeline'
def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)

samples = [l.strip() for l in open(f'{P}/samples_epos.txt') if l.strip()]
have = set(os.path.basename(p).replace('.dos.tsv.gz', '')
           for p in os.listdir(f'{P}/parsed_epos') if p.endswith('.dos.tsv.gz'))
samples = [s for s in samples if s in have]
log(f'samples with dos = {len(samples)}')
if not samples:
    raise SystemExit('no dos files')

# ---------- 物种覆盖度 ----------
cov = collections.defaultdict(dict)
for s in samples:
    agg = {}
    with gzip.open(f'{P}/parsed_epos/{s}.dos.tsv.gz', 'rt') as f:
        for line in f:
            k, _, cv = line.rstrip('\n').split('\t')
            sp = k.split('|')[0]
            a = agg.setdefault(sp, [0, 0])
            a[0] += int(cv); a[1] += 1
    for sp, (cs, n) in agg.items():
        cov[sp][s] = cs / n
os.makedirs(f'{P}/matrix/epos', exist_ok=True)
with open(f'{P}/matrix/epos/species_cov_epos.tsv', 'w') as out:
    out.write('sample\tspecies\tmean_cov\n')
    for sp in sorted(cov):
        for s in sorted(cov[sp]):
            out.write(f'{s}\t{sp}\t{cov[sp][s]:.2f}\n')
log(f'species_cov done: species={len(cov)}')

# ---------- 剂量矩阵 ----------
sites = [line.split('\t', 1)[0] for line in open(f'{P}/matrix/epos/sites_pass_epos.tsv')]
idx = {k: j for j, k in enumerate(sites)}
arr = np.full((len(sites), len(samples)), np.nan, dtype=np.float32)
log(f'assemble: sites={len(sites)} samples={len(samples)}')
for i, s in enumerate(samples):
    fn = f'{P}/matrix/epos/{s}.mat.tsv'
    if not os.path.exists(fn):
        continue
    with open(fn) as f:
        for line in f:
            k, v = line.rstrip('\n').split('\t')
            j = idx.get(k)
            if j is not None:
                arr[j, i] = float(v)
with gzip.open(f'{P}/matrix/epos_dosage.tsv.gz', 'wt') as out:
    out.write('site\t' + '\t'.join(samples) + '\n')
    for j, k in enumerate(sites):
        row = arr[j]
        out.write(k + '\t' + '\t'.join('NA' if np.isnan(v) else '%.4f' % v for v in row) + '\n')
for s in samples:
    try:
        os.remove(f'{P}/matrix/epos/{s}.mat.tsv')
    except OSError:
        pass
log('matrix written: matrix/epos_dosage.tsv.gz')
print('STAGE2LITE ALL DONE', flush=True)
