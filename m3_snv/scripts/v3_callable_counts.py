#!/usr/bin/env python3
"""v3_callable_counts.py (fixed) — per-site callability and variant QC on the
237 unique Qin subjects (primary run per sample_code).

Fix (2026-12-23): previous version grouped via pd.Series(cnt).groupby(sp_col).groups
and indexed with those labels; the per-species result collapsed to the global
distribution (all 27 blocks median 6-8). Now grouping is positional with
factorize + sort, verified against a direct per-species recount.
"""
import json
import os

import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
MAT = os.path.join(ROOT, 'results/qin_v1/lmm/qin_dosage.tsv.gz')
META = os.path.join(ROOT, 'metadata/qin_samplesheet.tsv')
OUT = os.path.join(ROOT, 'results/v3_20261223/diag')
os.makedirs(OUT, exist_ok=True)

meta = pd.read_csv(META, sep='\t')
prim = set(meta.loc[meta['primary'] == 'yes', 'run_id'])
n_prim = len(prim)  # 237

# species -> list of arrays of per-site callable counts (237 primary samples)
acc = {}
acc_qc = {}
hist = np.zeros(n_prim + 1, dtype=np.int64)
hist_qc = np.zeros(n_prim + 1, dtype=np.int64)
nsite = 0
npass_308 = 0
npass_237 = 0


def split_by_code(codes, cnt):
    """codes: dense 0..K-1 int array; cnt: values. Return list of arrays per code."""
    order = np.argsort(codes, kind='stable')
    c_sorted = codes[order]
    v_sorted = cnt[order]
    K = int(codes.max()) + 1 if len(codes) else 0
    sizes = np.bincount(codes, minlength=K)
    b = np.cumsum(sizes)[:-1]
    return np.split(v_sorted, b)


with pd.read_csv(MAT, sep='\t', chunksize=40000, na_values=['NA'], dtype={'site': str}) as it:
    for ch in it:
        allcols = [c for c in ch.columns if c != 'site']
        cols = [c for c in allcols if c in prim]
        sp_vals = ch['site'].str.split('|', n=1).str[0].to_numpy()
        codes, uniq = pd.factorize(sp_vals)

        A = ch[allcols].to_numpy(dtype=np.float32)
        M = ~np.isnan(A)
        nc = M.sum(1)
        sm = np.nansum(A, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            prev308 = np.where(nc > 0, (A > 0).sum(1) / nc, 0)
            maf308 = np.where(nc > 0, np.minimum(sm / nc, 1 - sm / nc), 0)
        npass_308 += int(((prev308 >= 0.10) & (maf308 >= 0.05) & (nc > 0)).sum())

        P = ch[cols].to_numpy(dtype=np.float32)
        Mp = ~np.isnan(P)
        ncp = Mp.sum(1)
        cnt = ncp.astype(np.int16)
        np.add.at(hist, cnt, 1)
        parts = split_by_code(codes, cnt)
        for i, s in enumerate(uniq):
            arr = parts[i]
            if len(arr):
                acc.setdefault(s, []).append(arr)

        sp_sum = np.nansum(P, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            prev = np.where(ncp > 0, (P > 0).sum(1) / ncp, 0)
            maf = np.where(ncp > 0, np.minimum(sp_sum / ncp, 1 - sp_sum / ncp), 0)
        keep = (prev >= 0.10) & (maf >= 0.05) & (ncp > 0)
        npass_237 += int(keep.sum())
        if keep.any():
            np.add.at(hist_qc, cnt[keep], 1)
            codes_q, uniq_q = pd.factorize(sp_vals[keep])
            parts_qc = split_by_code(codes_q, cnt[keep])
            for i, s in enumerate(uniq_q):
                arr = parts_qc[i]
                if len(arr):
                    acc_qc.setdefault(s, []).append(arr)
        nsite += len(ch)

print(f'sites={nsite} pass_308={npass_308} pass_237={npass_237}', flush=True)


def summarise(acc_map, hist_arr, suffix, nsamp):
    rows = []
    for s, lst in acc_map.items():
        a = np.concatenate(lst)
        q = np.percentile(a, [25, 50, 75, 95])
        rows.append((s, len(a), q[0], q[1], q[2], q[3], int(a.min()), int(a.max())))
    df = pd.DataFrame(rows, columns=['species', 'n_sites', 'p25', 'median', 'p75', 'p95', 'min', 'max'])
    df.to_csv(os.path.join(OUT, f'site_callable_per_species_{suffix}.tsv'), sep='\t', index=False)
    pd.DataFrame({'n_callable_samples': np.arange(len(hist_arr)), 'n_sites': hist_arr}).to_csv(
        os.path.join(OUT, f'site_callable_hist_{suffix}.tsv'), sep='\t', index=False)
    allc = np.repeat(np.arange(len(hist_arr)), hist_arr)
    summary = {
        'n_sites_total': int(hist_arr.sum()),
        'n_samples': int(nsamp),
        'percentiles': {str(q): float(np.percentile(allc, q)) for q in (0, 1, 5, 25, 50, 75, 95, 99, 100)},
        'frac_sites_ge30': float((allc >= 30).mean()),
        'frac_sites_ge60': float((allc >= 60).mean()),
        'n_species': int(len(df)),
        'species_median_range': [float(df['median'].min()), float(df['median'].max())],
        'species_median_median': float(df['median'].median()),
    }
    json.dump(summary, open(os.path.join(OUT, f'site_callable_overall_{suffix}.json'), 'w'), indent=2)
    return summary


s_all = summarise(acc, hist, 'all', n_prim)
s_qc = summarise(acc_qc, hist_qc, 'primary', n_prim)
json.dump({'sites_in_matrix': int(nsite), 'pass_qc_308': int(npass_308), 'pass_qc_237': int(npass_237),
           'qc_rule': 'prevalence(dosage>0 among called)>=0.10 and MAF>=0.05 computed on 237 primary runs'},
          open(os.path.join(OUT, 'site_qc_primary.json'), 'w'), indent=2)
print(json.dumps({'all': s_all, 'qc': s_qc}, indent=2))
