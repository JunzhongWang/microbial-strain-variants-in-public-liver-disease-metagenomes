#!/usr/bin/env python3
"""loomba_stage2d_v4.py — Loomba site-level LMM under the breadth-stratified design.

Adapted from aws/extra_epos_lmm.py (same design as Qin qin_stage2d_v3.py):
  breadth      = number of a species' sites genotyped (non-NA) in a subject
  detected     = species carried (mean_cov>=3x) in >=40 subjects
  analysis set = detected carriers with breadth >= median breadth of carriers,
                 requiring >=20 carriers per group
  site filter  = >=12 called per group AND call rate >=0.75 within the set
  missing      = mean-imputed within the set
  block        = >=50 passing sites
  GEMMA 0.98.5 -gk 1 (kinship from block SNPs) + -lmm 1; covariates = intercept + species mean_cov
                 (Loomba metadata carry no age/sex/BMI)
Outputs (OUT): lmm_results.tsv, blocks_summary.tsv, species_excluded.tsv, bonferroni_sig.tsv, run.log
"""
import collections, os, subprocess, sys
import numpy as np
import pandas as pd

ARCH = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124'
MAT = f'{ARCH}/matrix/loomba_dosage.tsv.gz'
META = f'{ARCH}/metadata/loomba_samplesheet.tsv'
COV = f'{ARCH}/matrix/species_cov.tsv'
GEMMA = '/mnt/vol250r/opt/m3/bin/gemma'
OUT = '/home/ubuntu/m3v4/loomba_breadth/lmm'
GDIR = f'{OUT}/g'

CARRIER_COV = 3.0
MIN_PER_GROUP = 20
MIN_PER_GROUP_CALL = 12
MIN_CALLRATE = 0.75
MIN_SITES = 50
CHUNK = 60000

ENV = dict(os.environ, OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1', MKL_NUM_THREADS='1')
os.makedirs(GDIR, exist_ok=True)
os.makedirs(f'{OUT}/output', exist_ok=True)


def log(msg):
    print(msg, flush=True)


meta = {}
with open(META) as f:
    hdr_meta = f.readline().rstrip('\n').split('\t')
    i_id = hdr_meta.index('sample_id')
    i_y = hdr_meta.index('outcome_binary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(i_id, i_y) and p[i_y] in ('0', '1'):
            meta[p[i_id]] = int(p[i_y])
log(f'[loomba] metadata loaded: {len(meta)} cases={sum(meta.values())}')

cov = collections.defaultdict(dict)
with open(COV) as f:
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) < 3 or p[0] == 'sample':
            continue
        try:
            cov[p[1]][p[0]] = float(p[2])
        except ValueError:
            pass

detected = {}
for sp, d in cov.items():
    keep = [s for s, v in d.items() if v >= CARRIER_COV and s in meta]
    if len(keep) >= 2 * MIN_PER_GROUP:
        detected[sp] = keep
log(f'[loomba] species detected in >=40 samples: {len(detected)}')

sp2code = {}
code2sp = []


def code_of(s):
    c = sp2code.get(s)
    if c is None:
        c = len(code2sp)
        sp2code[s] = c
        code2sp.append(s)
    return c


breadth = None
hdr = None
si = None
with pd.read_csv(MAT, sep='\t', chunksize=CHUNK, na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        if hdr is None:
            hdr = [c for c in ch.columns if c != 'site']
            si = {s: i for i, s in enumerate(hdr)}
            breadth = np.zeros((4096, len(hdr)), dtype=np.int32)
        codes = np.fromiter((code_of(x.split('|', 1)[0]) for x in site), dtype=np.int32, count=len(site))
        if len(code2sp) > breadth.shape[0]:
            breadth = np.pad(breadth, ((0, len(code2sp) - breadth.shape[0]), (0, 0)))
        mask = ~np.isnan(ch[hdr].to_numpy(dtype=np.float32))
        np.add.at(breadth, codes, mask.astype(np.int32))
        if ci % 25 == 0:
            log(f'[loomba] passA chunks={ci} species_seen={len(code2sp)}')
log(f'[loomba] passA done species_seen={len(code2sp)}')

pres = {}
excluded = []
for sp in detected:
    c = sp2code.get(sp)
    if c is None:
        excluded.append((sp, 0, 0, 0, 'no_sites_in_matrix'))
        continue
    b = breadth[c]
    bmap = {hdr[i]: int(b[i]) for i in range(len(hdr))}
    vals = np.array([bmap[s] for s in detected[sp]])
    thr = max(float(np.median(vals)), 1.0)
    sub = [s for s in detected[sp] if bmap[s] >= thr]
    ctl = sum(1 for s in sub if meta[s] == 0)
    cas = sum(1 for s in sub if meta[s] == 1)
    if cas < MIN_PER_GROUP or ctl < MIN_PER_GROUP:
        excluded.append((sp, len(sub), cas, ctl, 'imbalanced_after_breadth'))
        continue
    pres[sp] = sub
log(f'[loomba] analysable species (balanced breadth subset) = {len(pres)}; excluded={len(excluded)}')

# persist per-species analysis sets for downstream diagnostics
with open(f'{OUT}/analysis_sets.tsv', 'w') as fo:
    fo.write('species\tsample\toutcome\n')
    for sp in sorted(pres):
        for s in pres[sp]:
            fo.write(f'{sp}\t{s}\t{meta[s]}\n')
with open(f'{OUT}/species_excluded.tsv', 'w') as fo:
    fo.write('species\tn_subset\tn_case\tn_control\treason\n')
    for row in sorted(excluded):
        fo.write('\t'.join(str(x) for x in row) + '\n')

handles = {}
kept = collections.Counter()
with pd.read_csv(MAT, sep='\t', chunksize=CHUNK, na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        sp_arr = np.array([x.split('|', 1)[0] for x in site])
        want = np.array([s in pres for s in sp_arr])
        if not want.any():
            continue
        arr_all = ch[hdr].to_numpy(dtype=np.float32)
        for sp in dict.fromkeys(sp_arr[want]):
            ps = pres[sp]
            cols = [si[s] for s in ps]
            idx = np.where(sp_arr == sp)[0]
            sub = arr_all[idx][:, cols]
            m = ~np.isnan(sub)
            cm = np.array([meta[s] == 1 for s in ps], dtype=bool)
            nc = m[:, cm].sum(1)
            nk = m[:, ~cm].sum(1)
            need = MIN_CALLRATE * len(ps)
            ok = (nc >= MIN_PER_GROUP_CALL) & (nk >= MIN_PER_GROUP_CALL) & ((nc + nk) >= need)
            if not ok.any():
                continue
            h = handles.get(sp)
            if h is None:
                h = open(f'{GDIR}/{sp}.geno.txt', 'w')
                handles[sp] = h
            for r in np.where(ok)[0]:
                row = sub[r]
                mm = m[r]
                mu = float(row[mm].mean())
                vals = np.where(mm, row, mu)
                parts = site[idx[r]].split('|')
                alleles = parts[2].split('>') if len(parts) > 2 and '>' in parts[2] else ['0', '1']
                h.write(f'{site[idx[r]]} {alleles[0]} {alleles[-1]} '
                        + ' '.join('%.3f' % v for v in vals) + '\n')
                kept[sp] += 1
        if ci % 25 == 0:
            log(f'[loomba] passB chunks={ci} sites_written={sum(kept.values())}')
for h in handles.values():
    h.close()
log(f'[loomba] genotype files: species={len(handles)} sites={sum(kept.values())}')

res_path = f'{OUT}/lmm_results.tsv'
blocks = [(sp, n) for sp, n in kept.items() if n >= MIN_SITES]
blocks.sort(key=lambda x: -x[1])
log(f'[loomba] blocks to test = {len(blocks)}')

ntested = 0
failed = []
summary = []
with open(res_path, 'w') as res:
    res.write('species\tsite\tn\taf\tbeta\tse\tp_wald\n')
    for bi, (sp, nsnp) in enumerate(blocks, 1):
        gfile = f'{GDIR}/{sp}.geno.txt'
        samples_sp = pres[sp]
        n = len(samples_sp)
        cas = sum(1 for s in samples_sp if meta[s] == 1)
        ctl = n - cas
        with open(f'{OUT}/P_{sp}.txt', 'w') as fp:
            for s in samples_sp:
                fp.write(f'{meta[s]}\n')
        with open(f'{OUT}/C_{sp}.txt', 'w') as fc:
            for s in samples_sp:
                fc.write(f'1\t{cov[sp][s]:.4f}\n')
        r1 = subprocess.run([GEMMA, '-g', gfile, '-p', f'{OUT}/P_{sp}.txt',
                             '-c', f'{OUT}/C_{sp}.txt', '-gk', '1', '-o', f'k_{sp}'],
                            cwd=OUT, capture_output=True, text=True, env=ENV)
        kfile = f'{OUT}/output/k_{sp}.cXX.txt'
        if not os.path.exists(kfile):
            failed.append((sp, 'gk', (r1.stderr or r1.stdout)[-160:]))
            continue
        r2 = subprocess.run([GEMMA, '-g', gfile, '-p', f'{OUT}/P_{sp}.txt',
                             '-c', f'{OUT}/C_{sp}.txt', '-k', kfile,
                             '-lmm', '1', '-o', f'lmm_{sp}'],
                            cwd=OUT, capture_output=True, text=True, env=ENV)
        af = f'{OUT}/output/lmm_{sp}.assoc.txt'
        if not os.path.exists(af):
            failed.append((sp, 'lmm', (r2.stderr or r2.stdout)[-160:]))
            continue
        pmin = 1.0
        nsite = 0
        with open(af) as f:
            h2 = f.readline().rstrip('\n').split('\t')
            try:
                i_rs = h2.index('rs'); i_a = h2.index('af'); i_b = h2.index('beta')
                i_se = h2.index('se'); i_p = h2.index('p_wald')
            except ValueError:
                failed.append((sp, 'cols', str(h2)))
                continue
            for line in f:
                p = line.rstrip('\n').split('\t')
                try:
                    res.write(f'{sp}\t{p[i_rs]}\t{n}\t{p[i_a]}\t{p[i_b]}\t{p[i_se]}\t{p[i_p]}\n')
                    ntested += 1
                    nsite += 1
                    pv = float(p[i_p])
                    if pv == pv and pv < pmin:
                        pmin = pv
                except (IndexError, ValueError):
                    continue
        summary.append((sp, n, cas, ctl, nsite, pmin))
        try:
            os.remove(gfile)
        except OSError:
            pass
        if bi % 5 == 0:
            res.flush()
            log(f'[loomba] blocks {bi}/{len(blocks)} tested={ntested}')

log(f'[loomba] GEMMA done: tested={ntested} failed_blocks={len(failed)}')
for f_ in failed:
    log(f'[loomba] FAILED {f_[0]} {f_[1]}: {f_[2][:120]}')

with open(f'{OUT}/blocks_summary.tsv', 'w') as fo:
    fo.write('species\tn\tn_case\tn_control\tsites_tested\tmin_p\n')
    for sp, n, cas, ctl, nsite, pmin in sorted(summary, key=lambda x: x[5]):
        fo.write(f'{sp}\t{n}\t{cas}\t{ctl}\t{nsite}\t{pmin:.3e}\n')

alpha = 0.05 / ntested if ntested else 1.0
nsig = 0
with open(res_path) as f, open(f'{OUT}/bonferroni_sig.tsv', 'w') as fo:
    f.readline()
    fo.write('species\tsite\tn\taf\tbeta\tse\tp_wald\tp_bonf\n')
    for line in f:
        c = line.rstrip('\n').split('\t')
        try:
            p = float(c[6])
        except ValueError:
            continue
        if p == p and p < alpha:
            fo.write(line.rstrip('\n') + f'\t{p * ntested:.3e}\n')
            nsig += 1
log(f'[loomba] Bonferroni: tested={ntested} alpha={alpha:.3e} sig_sites={nsig}')
log('[loomba] LOOMBA_BREADTH ALL DONE')
