#!/usr/bin/env python3
"""M3 Qin stage2c (v3): 位点级两组平衡筛选后的 species-blocked GEMMA LMM。

审计链（2026-11-22）：
  v1: 用 mean_cov>=10x 选样本 -> 口腔来源菌在肝硬化中丰度高，子集变成 28:1 / 26:1 / 21:1，
      表型近似常数，GEMMA 退化解 -> 15 个"显著"全为选择偏倚伪信号。
  v2: 改 3x + 两组各>=15，但保留"位点需 50% 样本被调用" -> 样本变大后卡死，只剩 6,714 位点/14 块。
  v3: 按【位点级】判断两组是否都够：每位点要求 病例>=15 且 对照>=15 且总调用率>=70%。
      不达标物种标记为"携带不对称不可分析"（数据固有局限，不是 bug）。
      丰度仍作为连续协变量 mean_cov 进模型 -> 保留"SNV 在丰度之外的增量"这一核心设计。
输出 lmm_qin_v3/，不覆盖 v1/v2。
"""
import collections
import os
import subprocess

import numpy as np
import pandas as pd

P = '/data/pipeline'
GEMMA = '/opt/m3/bin/gemma'
OUT = f'{P}/lmm_qin_v3'
GDIR = f'{OUT}/g'

CARRIER_COV = 3.0
MIN_CARRIERS = 40
MIN_PER_GROUP = 15
MIN_CALLRATE = 0.70
MIN_SITES = 50
CHUNK = 60000

os.makedirs(GDIR, exist_ok=True)
os.makedirs(f'{OUT}/output', exist_ok=True)


def log(msg):
    print(msg, flush=True)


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
log(f'[v3] metadata loaded: {len(meta)}')

cov = collections.defaultdict(dict)
with open(f'{P}/matrix/qin/species_cov_qin.tsv') as f:
    f.readline()
    for line in f:
        s, sp, v = line.rstrip('\n').split('\t')
        cov[sp][s] = float(v)
log(f'[v3] species_cov loaded: species_total={len(cov)}')

# ---------- 每个物种的分析样本集 S_sp（检出 cov>=3 且两组各 >=15）----------
pres = {}
skip_reason = {}
for sp, d in cov.items():
    keep = [s for s, v in d.items() if v >= CARRIER_COV and s in meta]
    ctl = sum(1 for s in keep if meta[s] == 0)
    cas = sum(1 for s in keep if meta[s] == 1)
    if len(keep) < MIN_CARRIERS or cas < MIN_PER_GROUP or ctl < MIN_PER_GROUP:
        skip_reason[sp] = (len(keep), cas, ctl, 'too_few_detected')
        continue
    pres[sp] = keep
log(f'[v3] species with usable sample set: {len(pres)} (skipped {len(skip_reason)})')

# ---------- pass A: 位点级两组平衡计数（向量化）----------
sp2code = {}
code2sp = []
need_by_code = []
valid_by_code = []


def code_of(s):
    c = sp2code.get(s)
    if c is None:
        c = len(code2sp)
        sp2code[s] = c
        code2sp.append(s)
        if s in pres:
            need_by_code.append(MIN_CALLRATE * len(pres[s]))
            valid_by_code.append(True)
        else:
            need_by_code.append(np.inf)
            valid_by_code.append(False)
    return c


tot_cnt = None
bal_cnt = None
hdr = None
si = None
case_mask = None
ctl_mask = None

with pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=CHUNK,
                 na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        if hdr is None:
            hdr = [c for c in ch.columns if c != 'site']
            si = {s: i for i, s in enumerate(hdr)}
            case_mask = np.array([meta.get(s) == 1 for s in hdr], dtype=bool)
            ctl_mask = np.array([meta.get(s) == 0 for s in hdr], dtype=bool)
        codes = np.fromiter((code_of(x.split('|', 1)[0]) for x in site),
                            dtype=np.int32, count=len(site))
        nsp = len(code2sp)
        if tot_cnt is None:
            tot_cnt = np.zeros(nsp, dtype=np.int64)
            bal_cnt = np.zeros(nsp, dtype=np.int64)
        elif len(tot_cnt) < nsp:
            tot_cnt = np.pad(tot_cnt, (0, nsp - len(tot_cnt)))
            bal_cnt = np.pad(bal_cnt, (0, nsp - len(bal_cnt)))
        arr = ch[hdr].to_numpy(dtype=np.float32)
        mask = ~np.isnan(arr)
        nc = mask[:, case_mask].sum(1)
        nk = mask[:, ctl_mask].sum(1)
        need = np.asarray(need_by_code, dtype=np.float32)[:nsp][codes]
        valid = np.asarray(valid_by_code, dtype=bool)[:nsp][codes]
        ok = valid & (nc >= MIN_PER_GROUP) & (nk >= MIN_PER_GROUP) & ((nc + nk) >= need)
        tot_cnt += np.bincount(codes, minlength=nsp)
        bal_cnt += np.bincount(codes[ok], minlength=nsp)
        if ci % 20 == 0:
            log(f'[v3] passA chunks={ci} sites={int(tot_cnt.sum())} balanced={int(bal_cnt.sum())}')

tot = {code2sp[i]: int(tot_cnt[i]) for i in range(len(code2sp))}
bal = {code2sp[i]: int(bal_cnt[i]) for i in range(len(code2sp))}
eligible = {sp for sp in pres if bal.get(sp, 0) >= MIN_SITES}
log(f'[v3] eligible blocks (balanced sites >= {MIN_SITES}) = {len(eligible)}')

with open(f'{OUT}/blocks_excluded.tsv', 'w') as fo:
    fo.write('species\tn_sites\tn_balanced\tpct_balanced\tn_sample\tn_case\tn_control\treason\n')
    for sp in sorted(pres):
        if sp in eligible:
            continue
        t = tot.get(sp, 0)
        b = bal.get(sp, 0)
        fo.write(f'{sp}\t{t}\t{b}\t{100.0*b/t if t else 0:.1f}\t{len(pres[sp])}\t'
                 f'{sum(1 for s in pres[sp] if meta[s]==1)}\t'
                 f'{sum(1 for s in pres[sp] if meta[s]==0)}\tcarriage_asymmetry\n')
    for sp, (n, cas, ctl, r) in sorted(skip_reason.items()):
        fo.write(f'{sp}\t{tot.get(sp,0)}\t{bal.get(sp,0)}\t0.0\t{n}\t{cas}\t{ctl}\t{r}\n')

# ---------- pass B: 写 BIMBAM（仅 eligible 物种 + 平衡位点）----------
handles = {}
kept = collections.Counter()
with pd.read_csv(f'{P}/matrix/qin_dosage.tsv.gz', sep='\t', chunksize=CHUNK,
                 na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        sp_arr = np.array([x.split('|', 1)[0] for x in site])
        want = np.array([s in eligible for s in sp_arr])
        if not want.any():
            continue
        arr_all = ch[hdr].to_numpy(dtype=np.float32)
        for sp in dict.fromkeys(sp_arr[want]):
            ps = pres[sp]
            cols = [si[s] for s in ps]
            idx = np.where(sp_arr == sp)[0]
            sub = arr_all[idx][:, cols]
            mask = ~np.isnan(sub)
            cm = np.array([meta[s] == 1 for s in ps], dtype=bool)
            nc = mask[:, cm].sum(1)
            nk = mask[:, ~cm].sum(1)
            need = MIN_CALLRATE * len(ps)
            ok = (nc >= MIN_PER_GROUP) & (nk >= MIN_PER_GROUP) & ((nc + nk) >= need)
            h = handles.get(sp)
            if h is None:
                h = open(f'{GDIR}/{sp}.geno.txt', 'w')
                handles[sp] = h
            for r in np.where(ok)[0]:
                row = sub[r]
                m = mask[r]
                mu = float(row[m].mean())
                vals = np.where(m, row, mu)
                parts = site[idx[r]].split('|')
                alleles = parts[2].split('>') if len(parts) > 2 and '>' in parts[2] else ['0', '1']
                h.write(f'{site[idx[r]]} {alleles[0]} {alleles[-1]} '
                        + ' '.join('%.3f' % v for v in vals) + '\n')
                kept[sp] += 1
        if ci % 20 == 0:
            log(f'[v3] passB chunks={ci} sites_written={sum(kept.values())}')
for h in handles.values():
    h.close()
log(f'[v3] genotype files: species={len(handles)} sites={sum(kept.values())}')

# ---------- GEMMA ----------
res_path = f'{OUT}/lmm_results.tsv'
blocks = [(sp, n) for sp, n in kept.items() if n >= MIN_SITES]
blocks.sort(key=lambda x: -x[1])
log(f'[v3] blocks to test = {len(blocks)}')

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
            log(f'[v3] blocks {bi}/{len(blocks)} tested={ntested}')

log(f'[v3] GEMMA done: tested={ntested} failed_blocks={len(failed)}')
for f_ in failed:
    log(f'[v3] FAILED {f_[0]} {f_[1]}: {f_[2][:120]}')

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
log(f'[v3] Bonferroni: tested={ntested} alpha={alpha:.3e} sig_sites={nsig}')
log('[v3] STAGE2C ALL DONE')
