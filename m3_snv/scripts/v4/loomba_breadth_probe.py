#!/usr/bin/env python3
"""loomba_breadth_probe.py — pass A only: per-species breadth (called sites per sample)
for Loomba, and feasibility of the Qin/EPoS breadth-stratified sample selection.

Mirrors aws/extra_epos_lmm.py (CARRIER_COV=3, MIN_PER_GROUP=20, MIN_PER_GROUP_CALL=12,
MIN_CALLRATE=0.75, MIN_SITES=50; threshold = median breadth of detected carriers).
Also reports alternative thresholds (lower per-group minimum; per-group-preserving threshold)
without changing any data.
"""
import collections, json, os
import numpy as np
import pandas as pd

ARCH = '/mnt/vol250r/opt/m3/salvaged_data1000g_20261124'
MAT = f'{ARCH}/matrix/loomba_dosage.tsv.gz'
META = f'{ARCH}/metadata/loomba_samplesheet.tsv'
COV = f'{ARCH}/matrix/species_cov.tsv'
OUT = '/home/ubuntu/m3v4/loomba_breadth'
os.makedirs(OUT, exist_ok=True)
CARRIER_COV = 3.0
CHUNK = 60000

meta = {}
with open(META) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    i_id, i_y = hdr.index('sample_id'), hdr.index('outcome_binary')
    for line in f:
        p = line.rstrip('\n').split('\t')
        if len(p) > max(i_id, i_y) and p[i_y] in ('0', '1'):
            meta[p[i_id]] = int(p[i_y])
print('[probe] meta', len(meta), 'cases', sum(meta.values()), flush=True)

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
print('[probe] species in cov', len(cov), flush=True)

detected = {}
for sp, d in cov.items():
    keep = [s for s, v in d.items() if v >= CARRIER_COV and s in meta]
    if len(keep) >= 40:
        detected[sp] = keep
print('[probe] detected >=40 at 3x:', len(detected), flush=True)

sp2code = {}
code2sp = []
def code_of(s):
    c = sp2code.get(s)
    if c is None:
        c = len(code2sp); sp2code[s] = c; code2sp.append(s)
    return c

breadth = None; hdr_s = None
with pd.read_csv(MAT, sep='\t', chunksize=CHUNK, na_values=['NA'], dtype={'site': str}) as it:
    for ci, ch in enumerate(it, 1):
        site = ch['site'].to_numpy()
        if hdr_s is None:
            hdr_s = [c for c in ch.columns if c != 'site']
            breadth = np.zeros((4096, len(hdr_s)), dtype=np.int32)
        codes = np.fromiter((code_of(x.split('|', 1)[0]) for x in site), dtype=np.int32, count=len(site))
        if len(code2sp) > breadth.shape[0]:
            breadth = np.pad(breadth, ((0, len(code2sp) - breadth.shape[0]), (0, 0)))
        mask = ~np.isnan(ch[hdr_s].to_numpy(dtype=np.float32))
        np.add.at(breadth, codes, mask.astype(np.int32))
        if ci % 20 == 0:
            print(f'[probe] passA chunks={ci} species_seen={len(code2sp)}', flush=True)
print('[probe] passA done species_seen', len(code2sp), flush=True)

si = {s: i for i, s in enumerate(hdr_s)}
rows = []
for sp in sorted(detected):
    c = sp2code.get(sp)
    if c is None:
        continue
    bm = {hdr_s[i]: int(breadth[c][i]) for i in range(len(hdr_s))}
    det = detected[sp]
    vals = np.array([bm[s] for s in det])
    med = float(np.median(vals))
    thr_med = max(med, 1.0)
    def grp(sub):
        cas = sum(1 for s in sub if meta[s] == 1); return cas, len(sub) - cas
    sub_med = [s for s in det if bm[s] >= thr_med]
    c20 = grp(sub_med)
    # lower per-group minimum 12
    c12 = c20[0] >= 12 and c20[1] >= 12
    # per-group-preserving threshold: max threshold such that both groups keep >=20
    bcase = sorted([bm[s] for s in det if meta[s] == 1], reverse=True)
    bctl = sorted([bm[s] for s in det if meta[s] == 0], reverse=True)
    if len(bcase) >= 20 and len(bctl) >= 20:
        t20 = min(bcase[19], bctl[19])
        sub20 = [s for s in det if bm[s] >= t20]
        cg20 = grp(sub20)
    else:
        t20, cg20 = None, (0, 0)
    rows.append(dict(species=sp, n_det=len(det), case_det=sum(1 for s in det if meta[s] == 1),
                     ctl_det=sum(1 for s in det if meta[s] == 0),
                     median_breadth=med, sub_med_n=len(sub_med), sub_med_case=c20[0], sub_med_ctl=c20[1],
                     pass_20=int(c20[0] >= 20 and c20[1] >= 20), pass_12=int(c12),
                     t_group20=t20, grp20_n=len(sub20) if t20 is not None else 0,
                     grp20_case=cg20[0], grp20_ctl=cg20[1]))
out = pd.DataFrame(rows).sort_values('n_det', ascending=False)
out.to_csv(f'{OUT}/breadth_probe.tsv', sep='\t', index=False)
print('[probe] species_detected_with_sites', len(out), flush=True)
print('[probe] pass_med20', int(out.pass_20.sum()), 'pass_med12 (>=12/group)', int(out.pass_12.sum()),
      'pass_group20_threshold', int((out.grp20_n > 0).sum()), flush=True)
print('[probe] top by n_det:\n' + out.head(15).to_string(index=False), flush=True)
print('[probe] DONE', flush=True)
