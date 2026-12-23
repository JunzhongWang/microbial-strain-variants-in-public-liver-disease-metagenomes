#!/usr/bin/env python3
"""M3 Qin stage2d (v4): 按"测序广度"定义每个物种真正可定基因型的样本子集，再做 LMM。

审计链（2026-11-22，三次迭代）：
  v1  mean_cov>=10x 选样本 -> 口腔来源菌在病例中丰度高，子集 28:1 / 26:1，GEMMA 退化解，
      15 个"Bonferroni 显著"全为选择偏倚伪信号（如 101444 的 55,462 个位点中 0 个能在两组各拿到 15 个调用）。
  v2  3x + 两组各>=15，但保留"位点需 50% 样本被调用" -> 只剩 6,714 位点/14 块。
  v3  改成位点级平衡 + 70% 调用率 -> 只剩 352 位点/2 块。
      原因：Qin 每样本约 4 Gb，单个位点通常只有 41–111/308 个样本有 >=3x 覆盖。
  v4（本脚本）：
      1) 先算每个样本对每个物种的"广度"=被调用位点数；
      2) 该物种的分析集 S_sp = 广度 >= 该物种检出样本广度中位数的样本（真正能定基因型的那些人）；
         要求两组各 >=MIN_PER_GROUP，否则该物种整块排除并记录；
      3) 位点级：在 S_sp 内要求两组各 >=MIN_PER_GROUP_CALL 且调用率 >=MIN_CALLRATE；
      4) 剩余缺失用该位点均值填补；GEMMA 协变量 = 截距 + mean_cov + age + sex + bmi；
      5) 输出每物种 n / 病例 / 对照 / 位点数 / 最小 p / lambda，供功效评估。
输出 lmm_qin_v4/，不覆盖 v1/v2/v3。
"""
import collections
import os
import subprocess

import numpy as np
import pandas as pd

P = '/home/ubuntu/m3v3'
GEMMA = '/mnt/vol250r/opt/m3/bin/gemma'
OUT = f'{P}/lmm_qin_v3'
GDIR = f'{OUT}/g'

CARRIER_COV = 3.0
MIN_PER_GROUP = 20
MIN_PER_GROUP_CALL = 12
MIN_CALLRATE = 0.75
MIN_SITES = 50
CHUNK = 60000

os.makedirs(GDIR, exist_ok=True)
os.makedirs(f'{OUT}/output', exist_ok=True)


def log(msg):
    print(msg, flush=True)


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
log(f'[v4] metadata loaded: {len(meta)}')

cov = collections.defaultdict(dict)
with open(f'{P}/matrix/qin/species_cov_qin.tsv') as f:
    f.readline()
    for line in f:
        s, sp, v = line.rstrip('\n').split('\t')
        cov[sp][s] = float(v)

detected = {}
for sp, d in cov.items():
    keep = [s for s, v in d.items() if v >= CARRIER_COV and s in meta]
    if len(keep) >= 2 * MIN_PER_GROUP:
        detected[sp] = keep
log(f'[v4] species detected in >=40 samples: {len(detected)}')

# ---------- pass A: 每样本对每物种的广度 ----------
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
with pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=CHUNK,
                 na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        if hdr is None:
            hdr = [c for c in ch.columns if c != 'site' and c in meta]
            si = {s: i for i, s in enumerate(hdr)}
            breadth = np.zeros((4096, len(hdr)), dtype=np.int32)
        codes = np.fromiter((code_of(x.split('|', 1)[0]) for x in site),
                            dtype=np.int32, count=len(site))
        if len(code2sp) > breadth.shape[0]:
            breadth = np.pad(breadth, ((0, len(code2sp) - breadth.shape[0]), (0, 0)))
        mask = ~np.isnan(ch[hdr].to_numpy(dtype=np.float32))
        np.add.at(breadth, codes, mask.astype(np.int32))
        if ci % 25 == 0:
            log(f'[v4] passA chunks={ci} species_seen={len(code2sp)}')

# ---------- 定义 S_sp ----------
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
    thr = float(np.median(vals))
    thr = max(thr, 1.0)
    sub = [s for s in detected[sp] if bmap[s] >= thr]
    ctl = sum(1 for s in sub if meta[s] == 0)
    cas = sum(1 for s in sub if meta[s] == 1)
    if cas < MIN_PER_GROUP or ctl < MIN_PER_GROUP:
        excluded.append((sp, len(sub), cas, ctl, 'imbalanced_after_breadth'))
        continue
    pres[sp] = sub
log(f'[v4] analysable species (balanced breadth subset) = {len(pres)}; excluded={len(excluded)}')

with open(f'{OUT}/species_excluded.tsv', 'w') as fo:
    fo.write('species\tn_subset\tn_case\tn_control\treason\n')
    for row in sorted(excluded):
        fo.write('\t'.join(str(x) for x in row) + '\n')

# ---------- pass B: 写 BIMBAM ----------
handles = {}
kept = collections.Counter()
with pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=CHUNK,
                 na_values=['NA'], dtype={'site': str}) as it:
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
            log(f'[v4] passB chunks={ci} sites_written={sum(kept.values())}')
for h in handles.values():
    h.close()
log(f'[v4] genotype files: species={len(handles)} sites={sum(kept.values())}')

# ---------- GEMMA ----------
res_path = f'{OUT}/lmm_results.tsv'
blocks = [(sp, n) for sp, n in kept.items() if n >= MIN_SITES]
blocks.sort(key=lambda x: -x[1])
log(f'[v4] blocks to test = {len(blocks)}')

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
        for tmp in (gfile, f'{OUT}/P_{sp}.txt', f'{OUT}/C_{sp}.txt'):
            try:
                os.remove(tmp)
            except OSError:
                pass
        if bi % 10 == 0:
            res.flush()
            log(f'[v4] blocks {bi}/{len(blocks)} tested={ntested}')

log(f'[v4] GEMMA done: tested={ntested} failed_blocks={len(failed)}')
for f_ in failed:
    log(f'[v4] FAILED {f_[0]} {f_[1]}: {f_[2][:120]}')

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
log(f'[v4] Bonferroni: tested={ntested} alpha={alpha:.3e} sig_sites={nsig}')
log('[v4] STAGE2D ALL DONE')
