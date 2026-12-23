#!/usr/bin/env python3
# extra_local_prep.py — 从 qin_dosage.tsv.gz 抽出 27 个 blocks 物种 + 阳性对照 102438 的位点剂量子表
# 运行：python3 -I extra_local_prep.py  （单线程；nice -n 15）
import gzip, sys, os, time

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))  # m3_snv/
SRC = os.path.join(BASE, 'results/qin_v1/lmm/qin_dosage.tsv.gz')
OUTDIR = os.path.join(BASE, 'results/qin_extra_20261222')
os.makedirs(OUTDIR, exist_ok=True)
BLK = os.path.join(BASE, 'results/qin_v4/blocks_summary.tsv')
targets = {'102438'}
with open(BLK) as f:
    next(f)
    for line in f:
        if line.strip():
            targets.add(line.split('\t')[0])
targets = sorted(targets)
print('targets', len(targets), flush=True)

out = os.path.join(OUTDIR, 'qin_targets_dosage.tsv')
done = os.path.join(OUTDIR, 'qin_targets_dosage.tsv.done')
if os.path.exists(done):
    print('already done'); sys.exit(0)

t0 = time.time(); n = 0; kept = 0; per = {}
with gzip.open(SRC, 'rt') as fin, open(out + '.tmp', 'w') as fout:
    hdr = fin.readline()
    fout.write(hdr)
    for line in fin:
        n += 1
        # row key = first field 'species|pos|ref>alt' or 'species|pos|ref>alt' ...
        p = line.find('\t')
        key = line[:p] if p > 0 else line
        sp = key.split('|', 1)[0]
        if sp in targets:
            fout.write(line)
            kept += 1
            per[sp] = per.get(sp, 0) + 1
        if n % 1000000 == 0:
            print(f'{n} rows, kept {kept}, {time.time()-t0:.0f}s', flush=True)
os.replace(out + '.tmp', out)
with open(done, 'w') as f:
    f.write(f'rows={n}\tkept={kept}\n')
with open(os.path.join(OUTDIR, 'qin_targets_species_sites.tsv'), 'w') as f:
    f.write('species\tsites\n')
    for sp in targets:
        f.write(f'{sp}\t{per.get(sp,0)}\n')
print('DONE', n, kept, f'{time.time()-t0:.0f}s', flush=True)
