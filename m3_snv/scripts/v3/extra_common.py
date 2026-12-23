#!/usr/bin/env python3
# extra_common.py — 本地三项增量分析（点3/点6/点2）的公共函数
import csv, os, time
import numpy as np
import pandas as pd

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # m3_snv/
EXTRA = os.path.join(BASE, 'results/v3_20261223/diag')
TARGET_TSV = os.path.join(BASE, 'results/v3_20261223/inputs/qin32_targets_dosage_primary.tsv')
META_TSV = os.path.join(BASE, 'results/v3_20261223/inputs/qin_meta_primary.tsv')
COV_TSV = os.path.join(BASE, 'results/v3_20261223/inputs/qin_cov_primary.tsv')
QIN20K = os.path.join(BASE, 'results/v15_20261222/canon/qin_species.tsv')

MINN = 5
MAXSITES = 4000
MINPAIRS = 20


def log(m):
    print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)


def load_meta():
    """dict run_id -> dict  (outcome, sex, age, bmi, subset, sample_code)"""
    meta = {}
    with open(META_TSV) as f:
        for r in csv.DictReader(f, delimiter='\t'):
            if r['outcome_binary'] in ('0', '1'):
                meta[r['run_id']] = dict(
                    y=int(r['outcome_binary']), sex=r['sex'].strip().lower(),
                    age=float(r['age']), bmi=float(r['bmi']),
                    subset=r['subset'].strip(), code=r['sample_code'].strip())
    return meta


class Dosage:
    """loaded dosage subtable for the 28 target species"""

    def __init__(self):
        df = pd.read_csv(TARGET_TSV, sep='\t', na_values=['NA'], dtype={'site': str}, low_memory=False)
        self.sites = df['site'].to_numpy()
        self.sp = pd.Series(self.sites).str.split('|', n=1).str[0].to_numpy()
        self.cols = [c for c in df.columns if c != 'site']
        meta = load_meta()
        yv = np.array([meta.get(c, {}).get('y', -1) for c in self.cols], dtype=np.int8)
        keep = yv >= 0
        self.cols = [c for c, k in zip(self.cols, keep) if k]
        self.y = yv[keep]
        self.meta = [meta[c] for c in self.cols]
        self.D = df[self.cols].to_numpy(dtype=np.float32)  # with NaN
        self.sp_unique = {s: np.where(self.sp == s)[0] for s in np.unique(self.sp)}

    def species(self, s):
        idx = self.sp_unique.get(str(s), np.array([], dtype=int))
        return self.sites[idx], self.D[idx]


def load_cov():
    """species -> sample -> mean_cov"""
    cov = {}
    with open(COV_TSV) as f:
        f.readline()
        for line in f:
            s, sp, v = line.rstrip('\n').split('\t')
            cov.setdefault(sp, {})[s] = float(v)
    return cov


def match_pairs(cov_s, names, y, caliper_sd=0.25, min_pairs=MINPAIRS):
    """same greedy 1:1 abundance matching as qin_fst_abund.py (log10 mean_cov, nearest neighbor, caliper)"""
    cs = np.array([cov_s.get(nm, np.nan) for nm in names])
    okc = ~np.isnan(cs) & (cs > 0)
    if okc.sum() < 60:
        return []
    lc = np.log10(np.where(okc, cs, np.nan))
    cal = caliper_sd * np.nanstd(lc)
    ci = np.where((y == 1) & okc)[0]
    ki = np.where((y == 0) & okc)[0]
    ci = ci[np.argsort(lc[ci])]
    ki = ki[np.argsort(lc[ki])]
    used = set()
    pairs = []
    for i in ci:
        best = None
        bd = 1e18
        for j in ki:
            if j in used:
                continue
            d = abs(lc[i] - lc[j])
            if d < bd:
                bd = d
                best = j
        if best is not None and bd <= cal:
            used.add(best)
            pairs.append((i, best))
    return pairs


def select_sites(D, M, y, rng, maxsites=MAXSITES, minn=MINN):
    nc = M[:, y == 1].sum(1)
    nk = M[:, y == 0].sum(1)
    sel = np.where((nc >= minn) & (nk >= minn))[0]
    if len(sel) > maxsites:
        sel = rng.choice(sel, maxsites, replace=False)
    return sel


def tstat(Ds, Ms, Y, minn=MINN):
    """T = sum w (p_case - p_ctrl)^2 / sum w ; Ds/Ms (S x N) float32; Y (N x K)"""
    N1 = Ms.sum(1, keepdims=True)
    S1 = Ds.sum(1, keepdims=True)
    NC = Ms @ Y
    SC = Ds @ Y
    NC0 = N1 - NC
    SC0 = S1 - SC
    ok = (NC >= minn) & (NC0 >= minn)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = p1 - p0
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    num = (w * d * d).sum(0)
    den = w.sum(0)
    return np.divide(num, den, out=np.zeros_like(num), where=den > 0)


def tstat_signed(Ds, Ms, Y, minn=MINN):
    """signed weighted mean allele-frequency difference (for direction concordance)"""
    N1 = Ms.sum(1, keepdims=True)
    S1 = Ds.sum(1, keepdims=True)
    NC = Ms @ Y
    SC = Ds @ Y
    NC0 = N1 - NC
    SC0 = S1 - SC
    ok = (NC >= minn) & (NC0 >= minn)
    p1 = np.divide(SC, 2 * NC, out=np.zeros_like(SC), where=NC > 0)
    p0 = np.divide(SC0, 2 * NC0, out=np.zeros_like(SC0), where=NC0 > 0)
    d = (p1 - p0)
    w = (2 * NC * NC0 / np.maximum(NC + NC0, 1)) * ok
    return (w * d).sum(0) / np.maximum(w.sum(0), 1e-12)


def tstat_chunked(Ds, Ms, Y, chunk=2000, minn=MINN):
    out = []
    for i in range(0, Y.shape[1], chunk):
        out.append(tstat(Ds, Ms, Y[:, i:i + chunk], minn=minn))
    return np.concatenate(out)
