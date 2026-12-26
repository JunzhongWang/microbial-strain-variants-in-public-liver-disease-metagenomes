#!/usr/bin/env python3
"""ds_ld_thin.py — LD-aware re-analysis of cross-cohort shared-site Delta_s correlations.

For each cohort pair (Qin-Loomba, Qin-EPoS, Loomba-EPoS) and each species with
>=30 shared sites (same panel as Table S18), compute
  * naive per-site Spearman and Pearson correlation (reproduces Table S18);
  * the same correlations after LD thinning: one site per non-overlapping
    5-kb or 10-kb window on the reference contig (the site with the largest
    number of genotyped samples across the two cohorts is retained);
  * window (block) bootstrap 95% CI and an LD-aware permutation P by shuffling
    the partner cohort's values across windows (2,000 replicates), which treats
    windows rather than sites as the exchangeable units.

Requires the variant dictionary mapping (species, position) -> contig.
Usage:
  python3 ds_ld_thin.py DS_DIR DICT OUT_DIR [B]
"""
import gzip
import json
import os
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

DS_DIR, DICT, OUT = sys.argv[1:4]
B = int(sys.argv[4]) if len(sys.argv) > 4 else 2000
os.makedirs(OUT, exist_ok=True)

PAIRS = [('qin', 'loomba'), ('qin', 'epos'), ('loomba', 'epos')]
WINDOWS = [5000, 10000]


def log(m):
    print(f'[{time.strftime("%H:%M:%S")}] {m}', flush=True)


def bh(p):
    p = np.asarray(p, float)
    ok = np.isfinite(p)
    out = np.full(len(p), np.nan)
    pp = p[ok]; n = len(pp)
    o = np.argsort(pp)
    q = pp[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    qq = np.empty(n); qq[o] = np.minimum(q, 1.0)
    out[ok] = qq
    return out


def rank(a):
    return stats.rankdata(a, method='average')


def corr_rows(A, Bmat):
    """Pearson correlation between each row of A and each row of Bmat (equal shape)."""
    Ac = A - A.mean(axis=1, keepdims=True)
    Bc = Bmat - Bmat.mean(axis=1, keepdims=True)
    num = (Ac * Bc).sum(axis=1)
    den = np.sqrt((Ac ** 2).sum(axis=1) * (Bc ** 2).sum(axis=1))
    out = np.full(len(num), np.nan)
    ok = den > 0
    out[ok] = num[ok] / den[ok]
    return out


def ld_stats(ds1, ds2, n1, n2, meta):
    """ds1, ds2, n1, n2 aligned arrays of shared sites; meta = list of (contig,pos)."""
    r = {}
    r['n_shared'] = len(ds1)
    rho = stats.spearmanr(ds1, ds2)
    r['spearman_naive'] = float(rho.statistic)
    r['p_naive'] = float(rho.pvalue)
    r['pearson_naive'] = float(np.corrcoef(ds1, ds2)[0, 1])
    for win in WINDOWS:
        groups = {}
        for i, (c, pos) in enumerate(meta):
            if c is None:
                continue
            key = (c, int(pos) // win)
            groups.setdefault(key, []).append(i)
        if len(groups) < 8:
            r[f'n_{win}'] = len(groups)
            r[f'rho_{win}'] = np.nan
            r[f'perm_p_{win}'] = np.nan
            r[f'boot_lo_{win}'] = np.nan
            r[f'boot_hi_{win}'] = np.nan
            continue
        # representative: largest total genotyped count; ties -> first by index
        chosen = []
        for key, idxs in groups.items():
            idxs = np.asarray(idxs)
            score = (n1[idxs].astype(float) + n2[idxs].astype(float))
            chosen.append(idxs[int(np.argmax(score))])
        chosen = np.asarray(chosen)
        x = ds1[chosen]; y = ds2[chosen]
        nw = len(chosen)
        r[f'n_{win}'] = int(nw)
        if nw < 8:
            r[f'rho_{win}'] = np.nan
            r[f'perm_p_{win}'] = np.nan
            r[f'boot_lo_{win}'] = np.nan
            r[f'boot_hi_{win}'] = np.nan
            continue
        r['rho_%d' % win] = float(stats.spearmanr(x, y).statistic)
        rx = rank(x); ry = rank(y)
        # permutation across windows (shuffle partner ranks)
        rng = np.random.default_rng(20261225 + win)
        idx = np.argsort(rng.random((B, nw)), axis=1)
        ry_perm = ry[idx]
        c_perm = corr_rows(np.broadcast_to(rx, (B, nw)), ry_perm)
        obs = r['rho_%d' % win]
        r[f'perm_p_{win}'] = float((1 + np.sum(np.abs(c_perm) >= abs(obs) - 1e-12)) / (B + 1))
        # block bootstrap over windows
        bi = rng.integers(0, nw, size=(B, nw))
        bx = rx[bi]; by = ry[bi]
        c_boot = corr_rows(bx, by)
        c_boot = c_boot[np.isfinite(c_boot)]
        r[f'boot_lo_{win}'] = float(np.quantile(c_boot, 0.025)) if len(c_boot) else np.nan
        r[f'boot_hi_{win}'] = float(np.quantile(c_boot, 0.975)) if len(c_boot) else np.nan
    return r


def main():
    t0 = time.time()
    # ---- read ds files
    ds = {}
    for c in ['qin', 'loomba', 'epos']:
        f = os.path.join(DS_DIR, f'{c}_site_ds.tsv.gz')
        d = pd.read_csv(f, sep='\t', dtype={'species': str, 'site': str})
        d['pos'] = d['site'].str.split('|').str[1].astype(int)
        d['n'] = d['n_case'].astype(int) + d['n_ctrl'].astype(int)
        ds[c] = d
        log(f'{c}: {len(d)} sites, {d.species.nunique()} species')
    need = {}
    for c, d in ds.items():
        for sp, pos in d[['species', 'pos']].itertuples(index=False):
            need.setdefault(sp, set()).add(int(pos))
    log(f'unique species {len(need)}, keys {sum(len(v) for v in need.values())}')

    # ---- stream the dictionary; keep only needed (species,pos)

    contig = {}
    nline = 0
    with open(DICT, 'r') as fh:
        for line in fh:
            nline += 1
            p = line.rstrip('\n').split('\t')
            if len(p) < 3:
                continue
            sp = p[0]; pos = int(p[1])
            if sp in need and pos in need[sp]:
                contig[(sp, pos)] = p[2]
            if nline % 20_000_000 == 0:
                log(f'dict {nline} lines kept {len(contig)}')
    log(f'directory scanned {nline} lines, mapped {len(contig)} keys ({time.time()-t0:.0f}s)')

    rows = []
    for c1, c2 in PAIRS:
        d1 = ds[c1]; d2 = ds[c2]
        m = d1.merge(d2, on='site', suffixes=(f'_{c1}', f'_{c2}'))
        sp = m['site'].str.split('|').str[0]
        m['species'] = sp
        log(f'{c1}-{c2}: merged {len(m)} shared-site rows, {m.species.nunique()} species')
        for s, g in m.groupby('species'):
            if len(g) < 30:
                continue
            x = g[f'ds_{c1}'].to_numpy(float)
            y = g[f'ds_{c2}'].to_numpy(float)
            n1 = g[f'n_{c1}'].to_numpy(float)
            n2 = g[f'n_{c2}'].to_numpy(float)
            pos = g['site'].str.split('|').str[1].astype(int).to_numpy()
            meta = [(contig.get((s, int(p))), int(p)) for p in pos]
            r = ld_stats(x, y, n1, n2, meta)
            r['pair'] = f'{c1}-{c2}'
            r['species'] = s
            r['frac_mapped'] = float(np.mean([mm[0] is not None for mm in meta]))
            rows.append(r)
        log(f'{c1}-{c2} done ({time.time()-t0:.0f}s)')

    out = pd.DataFrame(rows)
    cols = ['pair', 'species', 'frac_mapped', 'n_shared', 'spearman_naive', 'p_naive', 'pearson_naive',
            'n_5000', 'rho_5000', 'perm_p_5000', 'boot_lo_5000', 'boot_hi_5000',
            'n_10000', 'rho_10000', 'perm_p_10000', 'boot_lo_10000', 'boot_hi_10000']
    out = out[cols]
    out.to_csv(os.path.join(OUT, 'ds_ld_thin_per_species.tsv'), sep='\t', index=False, float_format='%.4g')

    # BH across species per pair for the thinned permutation P
    for c, col in [('p_naive', 'q_naive')]:
        out[col] = np.nan
        for pr, g in out.groupby('pair'):
            out.loc[g.index, col] = bh(g['p_naive'].values)
    for k in WINDOWS:
        out[f'q_perm_{k}'] = np.nan
        for pr, g in out.groupby('pair'):
            out.loc[g.index, f'q_perm_{k}'] = bh(g[f'perm_p_{k}'].values)
    out.to_csv(os.path.join(OUT, 'ds_ld_thin_per_species.tsv'), sep='\t', index=False, float_format='%.4g')

    # summary
    summ = {}
    for pr, g in out.groupby('pair'):
        gi = g.dropna(subset=['rho_5000'])
        summ[pr] = dict(
            n_species=len(g),
            median_spearman_naive=float(g.spearman_naive.median()),
            median_rho_5kb=float(gi.rho_5000.median()) if len(gi) else None,
            median_rho_10kb=float(gi.rho_10000.median()) if len(gi) else None,
            median_n_5kb=float(gi.n_5000.median()) if len(gi) else None,
            median_n_10kb=float(gi.n_10000.median()) if len(gi) else None,
            n_naive_p01=int((g.p_naive < 0.01).sum()),
            n_naive_p0001=int((g.p_naive < 1e-3).sum()),
            n_perm5_p05=int((gi.perm_p_5000 < 0.05).sum()) if len(gi) else None,
            n_perm10_p05=int((gi.perm_p_10000 < 0.05).sum()) if len(gi) else None,
            n_perm5_q05=int((gi.q_perm_5000 < 0.05).sum()) if len(gi) else None,
        )
    targets = [102438, 103681, 101378, 102506]
    tgt = {}
    for sp in targets:
        g = out[out.species == str(sp)]
        tgt[str(sp)] = g.to_dict(orient='records')
    summ['targets'] = tgt
    summ['B'] = B
    json.dump(summ, open(os.path.join(OUT, 'ds_ld_thin_summary.json'), 'w'), indent=2)
    log('done')
    print(json.dumps(summ, indent=2)[:3000])


if __name__ == '__main__':
    main()
