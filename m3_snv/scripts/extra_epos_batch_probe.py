#!/usr/bin/env python3
# extra_epos_batch_probe.py — 点2（EPoS 部分）：技术批次对物种级 T 的影响
#   输入：epos dosage matrix、样本结局表、species_cov、batch meta（仪器型号+run号块）、目标物种表
#   A. 限制到 Illumina HiSeq 2500（剔除 15 个全为对照的 NovaSeq 样本）重做丰度匹配 + 置换
#   B. 要求匹配对在同一 run 号块内（within-block pairs）重做丰度匹配 + 置换
#   C. 对 canonical 匹配对量化批次不平衡（块不一致对比例、平台不一致对比例），供与 T 做相关
# 用法：python3 extra_epos_batch_probe.py MAT META COV BATCH TARGETS NPERM OUTPREFIX
import sys, csv, time
import numpy as np
import pandas as pd

MAT, META, COV, BATCH, TARGETS = sys.argv[1:6]
NPERM = int(sys.argv[6]) if len(sys.argv) > 6 else 20000
PREF = sys.argv[7] if len(sys.argv) > 7 else '/home/ubuntu/m3extra/epos20k/epos_batch'
MAXSITES = 4000; MINN = 5; MINPAIRS = 20; MINSITES = 200
NBLOCK = 4


def log(m): print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)


meta = {}
with open(META) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        if row['outcome_binary'] in ('0', '1'):
            meta[row['sample_id']] = int(row['outcome_binary'])
batch = {}
with open(BATCH) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        batch[row['sample_id']] = (row['instrument_model'], int(row['run_num']))
cov = {}
with open(COV) as f:
    for row in csv.DictReader(f, delimiter='\t'):
        cov.setdefault(row['species'], {})[row['sample']] = float(row['mean_cov'])
targets = [l.split('\t')[0] for l in open(TARGETS).read().splitlines()[1:] if l.strip()]
targets = set(targets)
log(f'meta={len(meta)} batch={len(batch)} species_with_cov={len(cov)} targets={len(targets)}')

names = None; y = None; blocks = None; inst = None
buf = {}
t0 = time.time(); nrow = 0
for ch in pd.read_csv(MAT, sep='\t', chunksize=100000, na_values=['NA'], dtype={'site': str}, low_memory=False):
    sitecol = ch['site'].to_numpy()
    cols = [c for c in ch.columns if c != 'site']
    if names is None:
        yv = np.array([meta.get(c, -1) for c in cols], dtype=np.int8)
        keep = yv >= 0
        names = [c for c, k in zip(cols, keep) if k]
        y = yv[keep]
        inst = np.array([batch.get(c, ('', -1))[0] for c in names])
        runn = np.array([batch.get(c, ('', -1))[1] for c in names], dtype=float)
        # block = rank of run number among genotyped samples // ~equal blocks
        rank = np.argsort(np.argsort(runn))
        blocks = (rank * NBLOCK // len(names)).astype(int)
        log(f'samples={len(names)} cases={int((y==1).sum())} ctrls={int((y==0).sum())} '
            f'HiSeq={int((inst=="Illumina HiSeq 2500").sum())} NovaSeq={int((inst=="Illumina NovaSeq 6000").sum())}')
        log('block x outcome: ' + str([(b, int(((blocks == b) & (y == 1)).sum()), int(((blocks == b) & (y == 0)).sum())) for b in range(NBLOCK)]))
    arr = ch[names].to_numpy(dtype=np.float32)
    nrow += len(sitecol)
    sp = pd.Series(sitecol).str.split('|', n=1).str[0].to_numpy()
    u, inv = np.unique(sp, return_inverse=True)
    for i, s in enumerate(u):
        if s in targets and s in cov:
            m = inv == i
            if s not in buf:
                buf[s] = [[], []]
            buf[s][0].append(arr[m])
    if nrow % 2000000 < 100000:
        log(f'read {nrow} sites buffered={len(buf)} ({time.time()-t0:.0f}s)')
log(f'read done: {nrow} sites buffered={len(buf)} ({time.time()-t0:.0f}s)')


def Tstat(Ds, Ms, Y):
    NC = Ms @ Y; SC = Ds @ Y
    N1 = Ms.sum(1, keepdims=True); S1 = Ds.sum(1, keepdims=True)
    NC0 = N1 - NC; SC0 = S1 - SC
    ok = (NC >= MINN) & (NC0 >= MINN)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = p1 - p0
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    num = (w * d * d).sum(0); den = w.sum(0)
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def match_pairs(cs_log, yy, idx_pool, cal):
    """greedy nearest neighbor matching within idx_pool (indices into names), on log-cov with caliper"""
    ci = idx_pool[yy[idx_pool] == 1]; ki = idx_pool[yy[idx_pool] == 0]
    ci = ci[np.argsort(cs_log[ci])]; ki = ki[np.argsort(cs_log[ki])]
    used = set(); pairs = []
    for i in ci:
        best = None; bd = 1e18
        for j in ki:
            if j in used: continue
            dd = abs(cs_log[i] - cs_log[j])
            if dd < bd: bd = dd; best = j
        if best is not None and bd <= cal:
            used.add(best); pairs.append((i, best))
    return pairs


def run_species(s, D, rng):
    M = ~np.isnan(D)
    cs = np.array([cov.get(s, {}).get(nm, np.nan) for nm in names])
    okc = ~np.isnan(cs) & (cs > 0)
    lc = np.log10(np.where(okc, cs, np.nan))
    cal = 0.25 * np.nanstd(lc)
    usable = np.where(okc)[0]
    out = {}

    def eval_pairs(pairs, tag, nperm=NPERM):
        if len(pairs) < MINPAIRS:
            out[f'pairs_{tag}'] = len(pairs); out[f'sites_{tag}'] = 0
            out[f'T_{tag}'] = np.nan; out[f'p_{tag}'] = np.nan
            return
        midx = np.array([x for p in pairs for x in p])
        ym = y[midx]
        Mc = M[:, midx]
        ncase = Mc[:, ym == 1].sum(1); nctrl = Mc[:, ym == 0].sum(1)
        sel = np.where((ncase >= MINN) & (nctrl >= MINN))[0]
        if len(sel) < MINSITES:
            out[f'pairs_{tag}'] = len(pairs); out[f'sites_{tag}'] = len(sel)
            out[f'T_{tag}'] = np.nan; out[f'p_{tag}'] = np.nan
            return
        if len(sel) > MAXSITES:
            sel = rng.choice(sel, MAXSITES, replace=False)
        Ds = np.nan_to_num(D[np.ix_(sel, midx)])
        Ms = Mc[sel].astype(np.float32)
        ymf = ym.astype(np.float32)[:, None]
        Tobs = float(Tstat(Ds, Ms, ymf)[0])
        Tn = []
        chunk = 2000
        Y = np.empty((len(ym), min(nperm, chunk)), dtype=np.float32)
        for k0 in range(0, nperm, chunk):
            kk = min(chunk, nperm - k0)
            if Y.shape[1] != kk:
                Y = np.empty((len(ym), kk), dtype=np.float32)
            for k in range(kk):
                p_ = ym.copy(); rng.shuffle(p_); Y[:, k] = p_
            Tn.append(Tstat(Ds, Ms, Y))
        Tn = np.concatenate(Tn)
        pv = (1 + int((Tn >= Tobs).sum())) / (1 + nperm)
        out[f'pairs_{tag}'] = len(pairs); out[f'sites_{tag}'] = int(len(sel))
        out[f'T_{tag}'] = round(Tobs, 6); out[f'p_{tag}'] = pv

    # canonical (all usable samples)
    pairs_c = match_pairs(lc, y, usable, cal)
    out['pairs_canon'] = len(pairs_c)
    if len(pairs_c) >= MINPAIRS:
        pc = np.array(pairs_c)
        out['disc_block_frac'] = round(float((blocks[pc[:, 0]] != blocks[pc[:, 1]]).mean()), 3)
        out['disc_platform_frac'] = round(float((inst[pc[:, 0]] != inst[pc[:, 1]]).mean()), 3)
        out['block_smd_canon'] = round(float((blocks[pc[:, 0]].mean() - blocks[pc[:, 1]].mean()) / (blocks[pc[:, 0]].std() + 1e-9)), 3)
    else:
        out['disc_block_frac'] = np.nan; out['disc_platform_frac'] = np.nan; out['block_smd_canon'] = np.nan

    # A) HiSeq only
    hiseq = np.array([nm for nm, k in zip(names, inst == 'Illumina HiSeq 2500') if k])
    usable_h = usable[inst[usable] == 'Illumina HiSeq 2500']
    pairs_h = match_pairs(lc, y, usable_h, cal)
    eval_pairs(pairs_h, 'hiseq')

    # B) within-block pairs: same block restricted
    pairs_b = []
    for b in range(NBLOCK):
        pool = usable[blocks[usable] == b]
        pairs_b += match_pairs(lc, y, pool, cal)
    eval_pairs(pairs_b, 'sameblock')
    out['species'] = s
    return out


rows = []
rng = np.random.default_rng(20261222)
for s in sorted(buf):
    D = np.concatenate(buf[s][0])
    r = run_species(s, D, rng)
    rows.append(r)
    if len(rows) % 10 == 0:
        log(f'{len(rows)}/{len(buf)} species; last={r.get("species")} T_hiseq={r.get("T_hiseq")} p_h={r.get("p_hiseq")} T_sb={r.get("T_sameblock")} p_sb={r.get("p_sameblock")} [{time.time()-t0:.0f}s]')

df = pd.DataFrame(rows)
cols = ['species', 'pairs_canon', 'disc_block_frac', 'disc_platform_frac', 'block_smd_canon',
        'pairs_hiseq', 'sites_hiseq', 'T_hiseq', 'p_hiseq',
        'pairs_sameblock', 'sites_sameblock', 'T_sameblock', 'p_sameblock']
for c in cols:
    if c not in df:
        df[c] = np.nan
df[cols].to_csv(PREF + '_summary.tsv', sep='\t', index=False)
log(f'DONE {len(df)} species -> {PREF}_summary.tsv')
