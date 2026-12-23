#!/usr/bin/env python3
"""M3 Qin stage2b (v2): 修正样本纳入偏差后重跑 species-blocked GEMMA LMM。

v1 的问题（2026-11-22 审计）：
  CARRIER_COV=10x 作为"样本纳入"门槛，而 10x mean coverage 是丰度的代理变量。
  口腔来源菌（Veillonella / Streptococcus）在肝硬化中丰度显著升高，
  于是 >=10x 子集变成 28:1 / 26:1 / 21:1 的近乎单一组，表型近似常数，
  GEMMA 得到 beta≈-2、se≈0.03、p=1e-22 这类退化解 -> 15 个"Bonferroni 显著"全为选择偏倚伪信号。

v2 修正：
  - CARRIER_COV = 3.0（实测覆盖率双峰：物种要么缺失=0，要么 >3x；3x 实际等价于"检出"）
  - MIN_CARRIERS = 40，且强制每个物种块内 病例>=15 且 对照>=15（否则跳过并记录原因）
  - 丰度仍作为连续协变量（mean_cov）进入模型 -> 保留"SNV 在丰度之外的增量"这一核心设计
  - 输出 lmm_qin_v2/，不覆盖 v1 任何产物
  - 额外输出 blocks_summary.tsv（每块 n/病例/对照/位点数/最小 p），便于审计
"""
import collections
import gzip
import os
import subprocess

P = '/data/pipeline'
GEMMA = '/opt/m3/bin/gemma'
OUT = f'{P}/lmm_qin_v2'
GDIR = f'{OUT}/g'

CARRIER_COV = 3.0
MIN_CARRIERS = 40
MIN_PER_GROUP = 15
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
log(f'[v2] samples={len(samples)}/{len(_all_samples)}')
if excluded:
    log(f'[v2] excluded_no_dos ({len(excluded)}): ' + ','.join(excluded))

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
log(f'[v2] metadata loaded: {len(meta)}')

# ---------- 物种覆盖度（复用 v1 已算好的长表）----------
cov = collections.defaultdict(dict)
with open(f'{P}/matrix/qin/species_cov_qin.tsv') as f:
    f.readline()
    for line in f:
        s, sp, v = line.rstrip('\n').split('\t')
        cov[sp][s] = float(v)
log(f'[v2] species_cov loaded: species_total={len(cov)}')

# ---------- 读矩阵表头 + 每物种位点数 ----------
counts = collections.Counter()
with gzip.open(f'{P}/matrix/qin_dosage.tsv.gz', 'rt') as f:
    hdr = f.readline().rstrip('\n').split('\t')
    msamples = hdr[1:]
    for line in f:
        counts[line.split('|', 1)[0]] += 1
log(f'[v2] matrix: samples={len(msamples)} sites={sum(counts.values())}')

idx2 = {s: i for i, s in enumerate(msamples)}
pres = {}
skipped = []
for sp, c in sorted(counts.items()):
    if c < MIN_SITES:
        continue
    keep = [s for s in msamples
            if s in meta and s in cov.get(sp, {}) and cov[sp][s] >= CARRIER_COV]
    ctl = sum(1 for s in keep if meta[s] == 0)
    cas = sum(1 for s in keep if meta[s] == 1)
    if len(keep) < MIN_CARRIERS or cas < MIN_PER_GROUP or ctl < MIN_PER_GROUP:
        skipped.append((sp, len(keep), cas, ctl))
        continue
    pres[sp] = keep
log(f'[v2] params: carrier_cov>={CARRIER_COV}x min_carriers={MIN_CARRIERS} '
    f'min_per_group={MIN_PER_GROUP} min_call={MIN_CALL} min_sites={MIN_SITES}')
log(f'[v2] blocks eligible = {len(pres)} / skipped_by_balance_or_size = {len(skipped)}')
with open(f'{OUT}/skipped_blocks.tsv', 'w') as fo:
    fo.write('species\tn\tn_case\tn_control\treason\n')
    for sp, n, cas, ctl in skipped:
        fo.write(f'{sp}\t{n}\t{cas}\t{ctl}\tbelow_threshold\n')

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
log(f'[v2] genotype files: species={len(handles)} sites={sum(kept.values())}')

# ---------- GEMMA per block ----------
res_path = f'{OUT}/lmm_results.tsv'
blocks = [(sp, n) for sp, n in kept.items() if n >= MIN_SITES]
blocks.sort(key=lambda x: -x[1])
log(f'[v2] blocks to test = {len(blocks)}')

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
            hdr2 = f.readline().rstrip('\n').split('\t')
            try:
                i_rs = hdr2.index('rs'); i_a = hdr2.index('af'); i_b = hdr2.index('beta')
                i_se = hdr2.index('se'); i_p = hdr2.index('p_wald')
            except ValueError:
                failed.append((sp, 'cols', str(hdr2)))
                continue
            for line in f:
                p = line.rstrip('\n').split('\t')
                try:
                    res.write(f'{sp}\t{p[i_rs]}\t{n}\t{p[i_a]}\t{p[i_b]}\t{p[i_se]}\t{p[i_p]}\n')
                    ntested += 1
                    nsite += 1
                    try:
                        pv = float(p[i_p])
                        if pv == pv and pv < pmin:
                            pmin = pv
                    except ValueError:
                        pass
                except IndexError:
                    continue
        summary.append((sp, n, cas, ctl, nsite, pmin))
        for tmp in (gfile, f'{OUT}/P_{sp}.txt', f'{OUT}/C_{sp}.txt'):
            try:
                os.remove(tmp)
            except OSError:
                pass
        if bi % 25 == 0:
            res.flush()
            log(f'[v2] blocks {bi}/{len(blocks)} tested={ntested}')

log(f'[v2] GEMMA done: tested={ntested} failed_blocks={len(failed)}')
for f_ in failed:
    log(f'[v2] FAILED {f_[0]} {f_[1]}: {f_[2][:120]}')

with open(f'{OUT}/blocks_summary.tsv', 'w') as fo:
    fo.write('species\tn\tn_case\tn_control\tsites_tested\tmin_p\n')
    for sp, n, cas, ctl, nsite, pmin in sorted(summary, key=lambda x: x[5]):
        fo.write(f'{sp}\t{n}\t{cas}\t{ctl}\t{nsite}\t{pmin:.3e}\n')

# ---------- Bonferroni ----------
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
log(f'[v2] Bonferroni: tested={ntested} alpha={alpha:.3e} sig_sites={nsig}')
log('[v2] STAGE2B ALL DONE')
