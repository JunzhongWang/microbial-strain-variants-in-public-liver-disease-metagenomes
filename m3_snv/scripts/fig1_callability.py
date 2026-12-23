#!/usr/bin/env python3
"""fig1_callability.py — Figure 1D 的可测性理论曲线与实测对照

两类输出：
  1) 理论：给定测序深度 D、物种相对丰度 p、基因组长度 L，单位点覆盖 λ = D·p/L，
     可调用概率 P(X>=3) = 1 - e^-λ(1+λ+λ²/2)（Poisson）
  2) 实测（可选）：从 parsed_<cohort>/*.dos.tsv.gz 统计每个物种
     「中位丰度代理(mean_cov) vs 该物种位点被 >=3x 覆盖的样本比例」

用法：
  python3 fig1_callability.py theory
  python3 fig1_callability.py empirical <parsed_dir> <sites_pass.tsv> [max_samples]
"""
import sys, glob, gzip, math, os, collections
from statistics import median

MINCOV = 3

def p_call(lam):
    return 1 - math.exp(-lam) * (1 + lam + lam * lam / 2)

def theory():
    L = 3.0e6
    print(f'假定基因组长度 L = {L/1e6:.1f} Mb；可调用 = 该位点 >=3x 覆盖\n')
    depths = [4e9, 7e9, 20e9]
    abund = [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]
    head = '丰度 p'.ljust(10) + ''.join(f'{d/1e9:.0f} Gb'.rjust(12) for d in depths)
    print(head)
    for p in abund:
        row = f'{p*100:>8.2f}%  '
        for D in depths:
            lam = D * p / L
            row += f'{p_call(lam)*100:>10.1f}%  '
        print(row)
    print('\n达到 80% 可调用所需深度（λ≈2.30）：')
    for p in abund:
        D = 2.30 * L / p
        print(f'  p={p*100:>6.2f}%  ->  D ≈ {D/1e9:>6.1f} Gb')
    print('\n自洽检验（Qin: D=3.85 Gb, L≈3 Mb, p=0.1%）：')
    lam = 3.85e9 * 1e-3 / L
    print(f'  λ={lam:.2f}  P(>=3)={p_call(lam)*100:.1f}%   实测区间 13–36%')

def empirical(parsed_dir, sites_pass, max_samples=None):
    files = sorted(glob.glob(os.path.join(parsed_dir, '*.dos.tsv.gz')))
    if max_samples:
        files = files[:int(max_samples)]
    print(f'样本数 {len(files)}')
    passed = set()
    with open(sites_pass) as f:
        for line in f:
            passed.add(line.split('\t', 1)[0])
    per_species = collections.defaultdict(lambda: {'sites': 0, 'called': 0, 'cov_sum': 0.0, 'cov_n': 0})
    for fn in files:
        with gzip.open(fn, 'rt') as f:
            for line in f:
                k, d, cv = line.rstrip('\n').split('\t')
                if k not in passed:
                    continue
                sp = k.split('|')[0]
                a = per_species[sp]
                a['sites'] += 1
                a['called'] += 1 if int(cv) >= MINCOV else 0
                a['cov_sum'] += int(cv); a['cov_n'] += 1
    print(f"{'物种':>8} {'位点×样本':>12} {'可调用比例':>10} {'均值覆盖':>9}")
    rows = []
    for sp, a in per_species.items():
        if a['cov_n'] == 0:
            continue
        frac = a['called'] / a['cov_n']
        rows.append((sp, a['cov_n'], frac, a['cov_sum'] / a['cov_n']))
    for sp, n, frac, mc in sorted(rows, key=lambda r: -r[1])[:40]:
        print(f'{sp:>8} {n:>12} {frac*100:>9.1f}% {mc:>9.2f}')

if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'theory'
    if mode == 'theory':
        theory()
    elif mode == 'empirical':
        empirical(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    else:
        print(__doc__)
