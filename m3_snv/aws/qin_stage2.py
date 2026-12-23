#!/usr/bin/env python3
"""M3 Qin stage2: numpy 组装剂量矩阵 -> species-blocked GEMMA LMM + Bonferroni.

基于 Loomba m3_lmm_v3.py 适配，差异（其余阈值与逻辑完全一致）：
  - 矩阵/覆盖度文件换 Qin 版（matrix/qin_dosage.tsv.gz, species_cov_qin.tsv, parsed_qin/）
  - 表型 = qin_samplesheet.tsv outcome_binary（CTR=0, cirrhosis=1）
  - GEMMA 协变量 = 截距 + mean_cov + age + sex(male=1) + bmi（Loomba 只有截距+mean_cov）
  - 输出目录 lmm_qin/
阈值不变：carriers=mean_cov>=10；per-site call >=50% of carriers；
block = 物种 >=20 sites 且 >=20 carriers；Bonferroni 全局 alpha=0.05。
"""
import collections
import gzip
import os
import subprocess

import numpy as np

P = '/data/pipeline'
GEMMA = '/opt/m3/bin/gemma'
OUT = f'{P}/lmm_qin'
GDIR = f'{OUT}/g'

CARRIER_COV = 10.0
MIN_CARRIERS = 20
MIN_CALL = 0.50
MIN_SITES = 20

os.makedirs(GDIR, exist_ok=True)
os.makedirs(f'{OUT}/output', exist_ok=True)


def log(msg):
    print(msg, flush=True)


_all_samples = [l.strip() for l in open(f'{P}/samples_qin.txt') if l.strip()]
_kept = set(s for s in _all_samples
            if os.path.exists(f'{P}/parsed_qin/{s}.dos.tsv.gz'))
excluded = [s for s in _all_samples if s not in _kept]
samples = [s for s in _all_samples if s in _kept]
log(f'[qin] samples={len(samples)}/{len(_all_samples)}')
if excluded:
    log(f'[qin] excluded_no_dos ({len(excluded)}): ' + ','.join(excluded))

# ---------- metadata ----------
meta = {}
cova = {}
with open(f'{P}/metadata/qin_samplesheet.tsv') as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if p[0] == 'run_id' or len(p) < 13:
            continue
        try:
            meta[p[0]] = int(p[6])
            cova[p[0]] = (float(p[8]), 1.0 if p[7] == 'male' else 0.0, float(p[9]))
        except ValueError:
            continue
log(f'[qin] metadata loaded: {len(meta)}')

# ---------- 物种覆盖度（全 parsed 位点，含未通过过滤者）----------
cov = collections.defaultdict(dict)
for s in samples:
    agg = {}
    with gzip.open(f'{P}/parsed_qin/{s}.dos.tsv.gz', 'rt') as f:
        for line in f:
            k, _, cv = line.rstrip('\n').split('\t')
            sp = k.split('|')[0]
            a = agg.setdefault(sp, [0, 0])
            a[0] += int(cv)
            a[1] += 1
    for sp, (cs, n) in agg.items():
        cov[sp][s] = cs / n
with open(f'{P}/matrix/qin/species_cov_qin.tsv', 'w') as out:
    out.write('sample\tspecies\tmean_cov\n')
    for sp in sorted(cov):
        for s in sorted(cov[sp]):
            out.write(f'{s}\t{sp}\t{cov[sp][s]:.2f}\n')
log(f'[qin] species_cov done: species_total={len(cov)}')

# ---------- 组装剂量矩阵（site x sample，缺失=NA）----------
sites = []
with open(f'{P}/matrix/qin/sites_pass_qin.tsv') as f:
    for line in f:
        sites.append(line.split('\t', 1)[0])
idx = {k: j for j, k in enumerate(sites)}
arr = np.full((len(sites), len(samples)), np.nan, dtype=np.float32)
log(f'[qin] assemble start: sites={len(sites)} samples={len(samples)}')
for i, s in enumerate(samples):
    with open(f'{P}/matrix/qin/{s}.mat.tsv') as f:
        for line in f:
            k, v = line.rstrip('\n').split('\t')
            j = idx.get(k)
            if j is not None:
                arr[j, i] = float(v)
with gzip.open(f'{P}/matrix/qin_dosage.tsv.gz', 'wt') as out:
    out.write('site\t' + '\t'.join(samples) + '\n')
    for j, k in enumerate(sites):
        row = arr[j]
        out.write(k + '\t' + '\t'.join('NA' if np.isnan(v) else '%.4f' % v for v in row) + '\n')
for s in samples:
    try:
        os.remove(f'{P}/matrix/qin/{s}.mat.tsv')
    except OSError:
        pass
log(f'[qin] matrix written: {P}/matrix/qin_dosage.tsv.gz')

# ---------- species blocks ----------
counts = collections.Counter()
with gzip.open(f'{P}/matrix/qin_dosage.tsv.gz', 'rt') as f:
    hdr = f.readline().rstrip('\n').split('\t')
    msamples = hdr[1:]
    for line in f:
        counts[line.split('|', 1)[0]] += 1
log(f'[qin] matrix re-read: samples={len(msamples)} sites={sum(counts.values())}')

idx2 = {s: i for i, s in enumerate(msamples)}
pres = {}
for sp, c in counts.items():
    if c < MIN_SITES:
        continue
    keep = [s for s in msamples if s in meta and cov.get(sp, {}).get(s, 0.0) >= CARRIER_COV]
    if len(keep) >= MIN_CARRIERS:
        pres[sp] = keep
log(f'[qin] params: carrier_cov>={CARRIER_COV}x min_carriers={MIN_CARRIERS} '
    f'min_call={MIN_CALL} min_sites={MIN_SITES}')
log(f'[qin] active blocks = {len(pres)}')

# ---------- pass 2: per-species BIMBAM ----------
handles = {}
kept = collections.Counter()
with gzip.open(f'{P}/matrix/qin_dosage.tsv.gz', 'rt') as f:
    f.readline()
    for line in f:
        cols = line.rstrip('\n').split('\t')
        site = cols[0]
        sp = site.split('|', 1)[0]
        ps = pres.get(sp)
        if ps is None:
            continue
        vals = cols[1:]
        row = [vals[idx2[s]] for s in ps]
        num = [float(x) for x in row if x != 'NA']
        if len(num) < MIN_CALL * len(ps):
            continue
        mu = sum(num) / len(num)
        parts = site.split('|')
        alleles = parts[2].split('>') if len(parts) > 2 and '>' in parts[2] else ['0', '1']
        a1, a2 = alleles[0], alleles[-1]
        g = ' '.join(('%.3f' % mu) if x == 'NA' else x for x in row)
        h = handles.get(sp)
        if h is None:
            h = open(f'{GDIR}/{sp}.geno.txt', 'w')
            handles[sp] = h
        h.write(f'{site} {a1} {a2} {g}\n')
        kept[sp] += 1
for h in handles.values():
    h.close()
log(f'[qin] genotype files: species={len(handles)} sites={sum(kept.values())}')

# ---------- GEMMA per block ----------
res_path = f'{OUT}/lmm_results.tsv'
blocks = [(sp, n) for sp, n in kept.items() if n >= MIN_SITES]
blocks.sort(key=lambda x: -x[1])
log(f'[qin] blocks to test = {len(blocks)}')

ntested = 0
failed = []
with open(res_path, 'w') as res:
    res.write('species\tsite\tn\taf\tbeta\tse\tp_wald\n')
    for bi, (sp, nsnp) in enumerate(blocks, 1):
        gfile = f'{GDIR}/{sp}.geno.txt'
        samples_sp = pres[sp]
        n = len(samples_sp)
        with open(f'{OUT}/P_{sp}.txt', 'w') as fp:
            for s in samples_sp:
                fp.write(f'{meta[s]}\n')
        with open(f'{OUT}/C_{sp}.txt', 'w') as fc:
            for s in samples_sp:
                a, se, bm = cova[s]
                fc.write(f'1\t{cov[sp][s]:.4f}\t{a:.1f}\t{se:.0f}\t{bm:.2f}\n')
        r1 = subprocess.run([GEMMA, '-g', gfile, '-p', f'{OUT}/P_{sp}.txt',
                             '-c', f'{OUT}/C_{sp}.txt', '-gk', '1', '-o', f'k_{sp}'],
                            cwd=OUT, capture_output=True, text=True)
        kfile = f'{OUT}/output/k_{sp}.cXX.txt'
        if not os.path.exists(kfile):
            failed.append((sp, 'gk', (r1.stderr or r1.stdout)[-160:]))
            continue
        r2 = subprocess.run([GEMMA, '-g', gfile, '-p', f'{OUT}/P_{sp}.txt',
                             '-c', f'{OUT}/C_{sp}.txt', '-k', kfile,
                             '-lmm', '1', '-o', f'lmm_{sp}'],
                            cwd=OUT, capture_output=True, text=True)
        af = f'{OUT}/output/lmm_{sp}.assoc.txt'
        if not os.path.exists(af):
            failed.append((sp, 'lmm', (r2.stderr or r2.stdout)[-160:]))
            continue
        with open(af) as f:
            hdr = f.readline().rstrip('\n').split('\t')
            try:
                i_rs = hdr.index('rs'); i_a = hdr.index('af'); i_b = hdr.index('beta')
                i_se = hdr.index('se'); i_p = hdr.index('p_wald')
            except ValueError:
                failed.append((sp, 'cols', str(hdr)))
                continue
            for line in f:
                p = line.rstrip('\n').split('\t')
                try:
                    res.write(f'{sp}\t{p[i_rs]}\t{n}\t{p[i_a]}\t{p[i_b]}\t{p[i_se]}\t{p[i_p]}\n')
                    ntested += 1
                except IndexError:
                    continue
        for tmp in (gfile, f'{OUT}/P_{sp}.txt', f'{OUT}/C_{sp}.txt'):
            try:
                os.remove(tmp)
            except OSError:
                pass
        if bi % 25 == 0:
            res.flush()
            log(f'[qin] blocks {bi}/{len(blocks)} tested={ntested}')

log(f'[qin] GEMMA done: tested={ntested} failed_blocks={len(failed)}')
for sp, stage, msg in failed[:10]:
    log(f'[qin] FAIL {sp} {stage}: {msg}')

# ---------- Bonferroni ----------
tot = ntested
nsig = 0
with open(res_path) as f, open(f'{OUT}/bonferroni_sig.tsv', 'w') as out:
    out.write('species\tsite\tn\taf\tbeta\tse\tp_wald\tp_bonf\n')
    for line in f:
        if line.startswith('species'):
            continue
        p = line.rstrip('\n').split('\t')
        pb = float(p[6]) * tot
        p.append('%.3e' % pb)
        if pb <= 0.05:
            out.write('\t'.join(p) + '\n')
            nsig += 1
log(f'[qin] Bonferroni: tested={tot} alpha=0.05 sig_sites={nsig}')
log('[qin] STAGE2 ALL DONE')
