#!/usr/bin/env python3
"""check_numbers_v3.py — automated number audit for manuscript v3.0 (237 unique Qin subjects)."""
import os, re, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MD = os.path.join(ROOT, 'docs/M3A_manuscript_v3_mSystems_20261223.md')
V = os.path.join(ROOT, 'results/v16')
V3 = os.path.join(ROOT, 'results/v3_20261223')
T = os.path.join(ROOT, 'docs/submission/tables')
md = open(MD, encoding='utf-8').read()
checks = []
def chk(name, ok, expected, found=''):
    checks.append(dict(check=name, status='PASS' if ok else 'FAIL', expected=str(expected), found=str(found)))
def has(s):
    return s in md

ab = md.split('## Abstract', 1)[1].split('**Importance**', 1)[0]
chk('abstract word count <= 250', len(ab.split()) <= 250, '<=250', len(ab.split()))
imp = md.split('**Importance**', 1)[1].split('**Keywords**', 1)[0]
chk('Importance word count <= 150', len(imp.split()) <= 150, '<=150', len(imp.split()))
chk('no placeholders', '{{' not in md and 'TODO' not in md, 0, md.count('TODO'))
uk = re.findall(r'(randomisation|residualisation|analysed|centred|labelled|labelling|modelled|standardised)', md)
chk('US spelling', len(uk) == 0, 0, len(uk))

s1 = pd.read_csv(os.path.join(T, 'Table_S1_per_species_three_cohorts.tsv'), sep='\t', dtype={'species_id': str})
ns = s1.groupby('cohort').size().to_dict()
chk('Table S1 species per cohort', ns == {'EPoS': 203, 'Loomba': 69, 'Qin': 31}, '31/69/203', ns)
nom = {co: int((g['perm_p'] < 0.05).sum()) for co, g in s1.groupby('cohort')}
chk('nominal counts', nom == {'Qin': 8, 'Loomba': 6, 'EPoS': 28}, '8/6/28', nom)
bon = {co: int((g['perm_p'] < 0.05 / len(g)).sum()) for co, g in s1.groupby('cohort')}
chk('Bonferroni hits', bon == {'Qin': 1, 'Loomba': 0, 'EPoS': 0}, '1/0/0', bon)
chk('102057 p/q', abs(float(s1[(s1.cohort == 'Qin') & (s1.species_id == '102057')].perm_p.iloc[0]) - 0.0008) < 1e-6 and has('p = 0.0008'), '0.0008')
chk('Qin min q', abs(s1[s1.cohort == 'Qin'].q_BH.min() - 0.0248) < 0.001, 0.0248, s1[s1.cohort == 'Qin'].q_BH.min())

lm = json.load(open(os.path.join(V3, 'ec2/qin_lmm_v3_summary.json')))
chk('LMM 32 blocks/44,298 sites/0 Bonf', (lm['n_species'], lm['n_sites'], lm['n_bonf']) == (32, 44298, 0), (32, 44298, 0), (lm['n_species'], lm['n_sites'], lm['n_bonf']))
chk('LMM lambda 1.15', abs(lm['lambda_gc'] - 1.147) < 0.01, 1.15, lm['lambda_gc'])
chk('LMM text', has('32 blocks containing 44,298 sites') and has('1.62 × 10⁻⁴') and has('λ = 1.15'), 'LMM sentence')
s2 = pd.read_csv(os.path.join(T, 'Table_S2_site_level_summary.tsv'), sep='\t')
chk('Table S2 has Qin 44298', '44298' in s2.to_string(), '44298')

# callability
co = json.load(open(os.path.join(V3, 'diag/site_callable_overall_primary.json')))
chk('callability median 7', co['percentiles']['50'] == 7 and has('median of 7 of 237'), 7, co['percentiles']['50'])
chk('callability 6,416,133 sites', co['n_sites_total'] == 6416133 and has('6,416,133'), 6416133, co['n_sites_total'])

rs = pd.read_csv(os.path.join(V, 'robustness_summary.tsv'), sep='\t')
chk('Table S9a rows 15', len(rs) == 15, 15, len(rs))
# 2026-12-23 19:0x Results de-densification: per-layer enumeration moved to Table S9; assert conclusions from source table
_q = rs[rs.cohort == 'qin'].set_index('layer')['n_nominal_p05'].to_dict()
chk('Qin sensitivity layer counts from Table S9', list(_q.values()) == [8, 9, 4, 6, 9], '[8,9,4,6,9]', _q)
_nom_rng = {co: (int(g['n_nominal_p05'].min()), int(g['n_nominal_p05'].max())) for co, g in rs.groupby('cohort')}
chk('sensitivity nominal ranges text', _nom_rng == {'qin': (4, 9), 'loomba': (5, 8), 'epos': (23, 28)}
    and has('Qin 4–9 of 31') and has('Loomba 5–8 of 69') and has('EPoS 23–28 of 203'), 'ranges', _nom_rng)
_rho = rs['spearman_rho_vs_baseline']
chk('sensitivity rho range text', abs(_rho.min() - 0.791) < 0.005 and abs(_rho.max() - 0.993) < 0.01
    and has('ρ 0.79–0.99'), '0.79-0.99', (round(float(_rho.min()), 3), round(float(_rho.max()), 3)))
chk('102057 layer Bonferroni retained', bool((rs.loc[rs.cohort == 'qin', 'n_Bonferroni'] == 1).all())
    and has('102057 retained Bonferroni-level significance in all four layers (p ≤ 0.00095'), 'p<=0.00095')

eb = pd.read_csv(os.path.join(V, 'equivalence_bounds.tsv'), sep='\t')
chk('equivalence 302/303', (int(eb['within_bound'].sum()), len(eb)) == (302, 303), '302/303', (int(eb['within_bound'].sum()), len(eb)))
sj = json.load(open(os.path.join(V, 'shrinkage_summary.json')))
chk('shrinkage n CI excl 0 all zero', [sj[k]['n_post_ci_excl0'] for k in ['Qin', 'Loomba', 'EPoS']] == [0, 0, 0], '0/0/0')
chk('shrinkage Qin max 0.0064', abs(sj['Qin']['max_abs_shrunk'] - 0.00641) < 0.00005, 0.0064, sj['Qin']['max_abs_shrunk'])

pf = json.load(open(os.path.join(V, 'planning_dense_fit.json')))
pn = {k: int(round(pf[k]['pairs_needed']['0.05'])) for k in ['qin', 'loomba', 'epos']}
chk('planning pairs needed 175/197/160', pn == {'qin': 175, 'loomba': 197, 'epos': 160}, '175/197/160', pn)
chk('planning c 0.66/0.63', abs(pf['qin']['c'] - 0.6622) < 0.001 and abs(pf['epos']['c'] - 0.6327) < 0.001, '0.66/0.63')
chk('planning text', has('175, 197–241 and 160 pairs'), 'planning sentence')
chk('Table 1 planning row', has('| Matched pairs needed to exclude δ = 0.05 (δ80 ≈ c/√P) | 175 | 197–241 | 160 |'), 'row')
_sn = open(os.path.join(ROOT, 'docs/submission/Supplementary_Note_S1.md'), encoding='utf-8').read()
chk('planning four-target values in Supplementary Note',
    all(s in _sn for s in ['274, 307–376 and 250', '487, 546–669 and 445', '1,096, 1,229–1,505 and 1,001'])
    and 'given in Results' not in _sn and 'given in Results' not in md, 'sup note')

s5 = pd.read_csv(os.path.join(T, 'Table_S5_meta_three_cohort.tsv'), sep='\t')
mc = dict(n=len(s5), nom=int((s5['p_re'] < 0.05).sum()), bh=int((s5['q_re'] < 0.05).sum()), same=int(s5['same_sign'].sum()))
chk('meta 73 species/4 nominal/0 BH/30 same sign', (mc['n'], mc['nom'], mc['bh'], mc['same']) == (73, 4, 0, 30), (73, 4, 0, 30), mc)
chk('meta text', has('73 species testable in ≥2 cohorts') and has('4 nominal p < 0.05') and has('30 of 73 species (41%)'), 'meta sentences')

s10 = pd.read_csv(os.path.join(T, 'Table_S10_102057_candidate.tsv'), sep='\t')
chk('Table S10 rows 10', len(s10) == 10, 10, len(s10))
chk('102057 text 12,831 sites', has('12,831'), '12,831')
chk('102057 text 17 of 12,831', has('17 of 12,831'), '17 sites')
s11 = pd.read_csv(os.path.join(T, 'Table_S11_severity_gradient.tsv'), sep='\t')
chk('Table S11 rows 32', len(s11) == 32, 32, len(s11))
s12 = pd.read_csv(os.path.join(T, 'Table_S12_taxonomy.tsv'), sep='\t')
tx = json.load(open(os.path.join(V, 'taxonomy_summary.json')))
chk('taxonomy shared 73', tx['n'] == 73, 73, tx['n'])
s14 = pd.read_csv(os.path.join(T, 'Table_S14_matching_sensitivity.tsv'), sep='\t')
chk('Table S14 rows 15', len(s14) == 15, 15, len(s14))
s16 = pd.read_csv(os.path.join(T, 'Table_S16_qin_unique_sample_sensitivity.tsv'), sep='\t')
chk('Table S16 rows 27', len(s16) == 27, 27, len(s16))
s17 = pd.read_csv(os.path.join(T, 'Table_S17_abundance_positive_control_qin.tsv'), sep='\t')
chk('Table S17 rows 546', len(s17) == 546, 546, len(s17))
chk('abundance text 210 species', has('210 species differed at BH q < 0.05'), '210')
chk('Table S15 rows 12', len(pd.read_csv(os.path.join(T, 'Table_S15_minimum_reporting.tsv'), sep='\t')) == 12, 12)

def _wc(t):
    keep = [ln for ln in t.split('\n') if not ln.strip().startswith('|') and not ln.strip().startswith('![')
            and not re.match(r'^\*\*Table \d+\.', ln.strip()) and not ln.strip().startswith('Note: ')]
    t = '\n'.join(keep)
    t = re.sub(r'^#{1,6}\s*', '', t, flags=re.M).replace('**', '').replace('`', '').replace('|', ' ')
    return len(t.split())
_i = md.index('## Introduction'); _j = md.index('## Results', _i); _k = md.index('## Discussion', _j); _l = md.index('## Materials and Methods', _k)
main = _wc(md[_i:_j]) + _wc(md[_j:_k]) + _wc(md[_k:_l])
chk('main text <= 5000 words', main <= 5000, '<=5000', main)

# ---- derived statements recomputed from source (added 2026-12-23 after logic/reviewer audit) ----
d80 = s1['delta80']
d80_range = f"{d80.min():.3f}\u2013{d80.max():.3f}"
chk('delta80 range from Table S1', d80_range == '0.032\u20130.416' and has(d80_range) and has('median 0.10'),
    '0.032\u20130.416 (median 0.10)', d80_range)
chk('delta80 102438 range', abs(s1[s1.species_id == '102438'].delta80.min() - 0.0725) < 5e-4 and has('7\u201315 percentage points for 102438'), '0.0725\u20130.1536')
chk('no stale delta80 range', 'δ80 0.072–0.154' not in md, 'absent')

def _first100(df, col):
    h = df[df[col] >= 1.0 - 1e-9].sort_values('n_sites_injected')
    return int(h['n_sites_injected'].iloc[0])

tm = {'qin': pd.read_csv(os.path.join(V3, 'species/qin_canon_102438_titration.tsv'), sep='\t'),
      'epos': pd.read_csv(os.path.join(ROOT, 'results/v15_20261222/canon/epos_102438_titration.tsv'), sep='\t'),
      'loomba': pd.read_csv(os.path.join(ROOT, 'results/v15_20261222/canon/loomba_102438_titration.tsv'), sep='\t')}
ta = {'qin': pd.read_csv(os.path.join(V3, 'diag/qin_positive_titration.tsv'), sep='\t'),
      'epos': pd.read_csv(os.path.join(ROOT, 'results/v15_20261222/titfull_epos_titration.tsv'), sep='\t'),
      'loomba': pd.read_csv(os.path.join(ROOT, 'results/v15_20261222/titfull_loomba_titration.tsv'), sep='\t')}
for thr in ['detection_frac_p05', 'detection_frac_p01', 'detection_frac_p001']:
    m = [_first100(tm[c], thr) for c in ['qin', 'epos', 'loomba']]
    a = [_first100(ta[c], thr) for c in ['qin', 'epos', 'loomba']]
    chk(f'matched titration {thr}', m == {'detection_frac_p05': [4, 8, 40], 'detection_frac_p01': [20, 20, 80], 'detection_frac_p001': [40, 40, 200]}[thr], 'see code', m)
    chk(f'all-sample titration {thr}', a == {'detection_frac_p05': [8, 20, 40], 'detection_frac_p01': [20, 20, 80], 'detection_frac_p001': [40, 40, 200]}[thr], 'see code', a)
chk('matched titration text', has('4 injected sites in Qin, 8 in EPoS and 40 in Loomba') and has('p < 0.01 at 20, 20 and 80 sites') and has('p < 0.001 at 40, 40 and 200 sites'), 'sentence')
chk('Table 1 note titration', has('requires 4 (Qin), 40 (Loomba) and 8 (EPoS) injected sites'), 'note')
chk('all-sample titration text', has('8, 20 and 40 at p < 0.05, 20, 20 and 80 at p < 0.01, and 40, 40 and 200 at p < 0.001'), 'sentence')
v8 = float(ta['qin'][ta['qin'].n_sites_injected == 8].delta_f_median.iloc[0])
v40 = float(ta['qin'][ta['qin'].n_sites_injected == 40].delta_f_median.iloc[0])
v4m = float(tm['qin'][tm['qin'].n_sites_injected == 4].delta_f_median.iloc[0])
chk('titration delta_f text', has(f'\u03b4f = {v8:.3f}') and has(f'\u03b4f = {v40:.3f}') and has(f'\u03b4f = {v4m:.3f}'),
    f'{v8:.3f}/{v40:.3f}/{v4m:.3f}')
chk('no stale titration text', 'two altered sites' not in md and has('8 altered sites out of 4,000'), 'ok')
qj = json.load(open(os.path.join(V3, 'species/qin_canon_titration.json')))
aj = json.load(open(os.path.join(V3, 'diag/qin_positive_titration.json')))
chk('null p95 matched/all-sample', abs(qj['null_p95_delta_f'] - 0.0619) < 2e-3 and abs(aj['null_p95_delta_f'] - 0.0544) < 1e-3,
    '0.062/0.054', (round(qj['null_p95_delta_f'], 4), round(aj['null_p95_delta_f'], 4)))
chk('null p95 text', has('0.062 (matched) and 0.054 (all-sample)') and 'full-subject' not in md and '0.055' not in md,
    '0.062/0.054')

# --- delivery-layer checks (2026-12-23 16:17) ---
import zipfile
def _wc(t):
    keep=[ln for ln in t.split('\n') if not ln.strip().startswith('|') and not ln.strip().startswith('![') and not re.match(r'^\*\*Table \d+\.',ln.strip()) and not ln.strip().startswith('Note: ')]
    t='\n'.join(keep); t=re.sub(r'^#{1,6}\s*','',t,flags=re.M).replace('**','').replace('`','').replace('|',' ')
    return len(t.split())
i=md.index('## Introduction'); j=md.index('## Results',i); k=md.index('## Discussion',j); l=md.index('## Materials and Methods',k)
main_wc=_wc(md[i:j])+_wc(md[j:k])+_wc(md[k:l])
ab_wc=len(ab.split()); imp_wc=len(imp.split())
cl=open(os.path.join(ROOT,'docs/submission/01_Cover_Letter.md'),encoding='utf-8').read()
chk('cover letter counts match computed', f'{main_wc:,} words' in cl and f'abstract {ab_wc} words' in cl and f'Importance {imp_wc} words' in cl, f'{main_wc}/{ab_wc}/{imp_wc}')
chk('cover letter md no draft notes', 'Draft notes' not in cl, 'absent')
zx=zipfile.ZipFile(os.path.join(ROOT,'docs/submission/word/01_Cover_Letter_v3.0.docx'))
xmlx=zx.read('word/document.xml').decode('utf-8')
chk('cover letter docx no draft notes & counts current', 'Draft notes' not in xmlx and f'{main_wc:,}' in xmlx and f'abstract {ab_wc} words' in xmlx, 'ok')
f5=open(os.path.join(ROOT,'scripts/extra_make_figS5.py'),encoding='utf-8').read()
chk('Fig S5 in-figure text current', all(t in f5 for t in ['0.032-0.416','0.072-0.154 for 102438']) and not any(t in f5 for t in ['5-15','No species with |delta| > delta80','5-8 Gb']), 'ok')
chk('abstract calibration species named', 'In the calibration species 102438' in ab, 'yes')
chk('Table 1 delta80 row labeled', has('Species-level boundary \u03b480 (species 102438)'), 'yes')
chk('depth range unified', '5\u20138 Gb' not in md and '4\u20138 Gb' in md, '4-8 Gb')
chk('Fig 6B species labeled', has('(B) \u03b480 of species 102438 by minor-allele-frequency stratum'), 'yes')
chk('Fig S5 in-figure version tag removed', 'Robustness layers (v1.6)' not in f5 and 'Robustness layers:' in f5, 'absent')
chk('Fig S5 caption wording unified', 'reference species' not in md and 'the calibration species 102438' in md, 'calibration')

# --- supplementary citation order / completeness (2026-12-23 19:0x renumbering) ---
_legend_pos = md.index('## Supplementary figure and table legends')
_body = md[:_legend_pos]
def _first_order(body, kind):
    if kind == 'Fig':
        rx = r'(?:Fig\.|Figure)\s+S(\d+)'
    else:
        rx = r'Table\s+S(\d+)[AB]?'
    seen = []
    for m in re.finditer(rx, body):
        n = int(m.group(1))
        if n not in seen:
            seen.append(n)
    return seen
_fo = _first_order(_body, 'Fig'); _to = _first_order(_body, 'Table')
chk('supplementary figures cited in ascending order and complete', _fo == list(range(1, 7)), '1..6', _fo)
chk('supplementary tables cited in ascending order and complete', _to == list(range(1, 18)), '1..17', _to)
chk('no malformed pointer to Supplementary S', 'Supplementary S' not in md, 'absent', md.count('Supplementary S'))
_leg = md[_legend_pos:]
_lf = [int(x) for x in re.findall(r'- \*\*Figure S(\d+)\.\*\*', _leg)]
_lt = [int(x) for x in re.findall(r'- \*\*Table S(\d+)\.\*\*', _leg)]
chk('legend section lists S numbers in ascending order', _lf == list(range(1, 7)) and _lt == list(range(1, 18)), 'figs 1..6, tables 1..17', f'{_lf}/{_lt}')

# --- consistency corrections after 2026-12-23 20:3x logic-check ---
chk('Table 1 note sensitivity rho/layers', has('Spearman ρ 0.79–0.99') and 'Spearman ρ 0.90–0.99' not in md
    and has('5-kb and 1-kb thinning') and has('the sensitivity row shows the 1-kb layer'), '0.79-0.99 incl 1-kb')
chk('matching 1:2/1:3 limited to Loomba',
    has('In Loomba, the 1:2 and 1:3 schemes left no testable species.')
    and 'The 1:2 and 1:3 schemes left no testable species.' not in md, 'In Loomba')
chk('matching EPoS binomial upper bound', has('EPoS 21–33 of 139–203 (p ≤ 2.3 × 10⁻⁴)')
    and 'p ≤ 6 × 10⁻⁶' not in md, '2.3e-4')
chk('threshold sensitivity six gates / 1.3e-6',
    has('Six alternative gates in EPoS kept 188–215 species and 27–31 nominal (binomial p ≤ 1.3 × 10⁻⁶)')
    and '1.3 × 10⁻⁷' not in md and 'Seven alternative gates' not in md, 'six / 1.3e-6')
chk('Fig S3 caption baseline plus six',
    md.count('baseline plus six alternative gates') == 2
    and 'eight alternative gates' not in md and 'seven alternative gates' not in md, 'baseline+6')
chk('Methods threshold config matches Table S10',
    'pairs ≥60/≥80/≥100' not in md
    and has('baseline gate (≥20 matched pairs, ≥200 eligible sites) and six alternative gates')
    and has('six alternative gates (pairs ≥60 or ≥80; used sites ≥200 or ≥1,000; carriers ≥150 or ≥200)'), '6 gates')
chk('no under-each-gate / strictest-gate claim',
    'Under each gate' not in md and 'The strictest gate' not in md
    and has('In the four alternative gates that retained 102057, it remained the only Bonferroni-level species'), 'four gates')
chk('three reporting numbers stated explicitly',
    has('the genotyped carrier count per group, and the cohort n'), 'three numbers')
chk('BH reference cited as (19) after renumbering', '19. Benjamini Y, Hochberg Y. 1995.' in md and has('Benjamini–Hochberg (19)'), '(19)')
_s17 = open(os.path.join(T, 'Table_S8_reproducibility.tsv'), encoding='utf-8').read()
chk('Supplementary Note S1 EPoS matching p bound', 'p ≤ 2.3 × 10⁻⁴' in open(os.path.join(ROOT, 'docs/submission/Supplementary_Note_S1.md'), encoding='utf-8').read() and '6 × 10⁻⁶' not in open(os.path.join(ROOT, 'docs/submission/Supplementary_Note_S1.md'), encoding='utf-8').read(), '2.3e-4')
chk('Table S17 Qin denominator 31', 'Bonferroni denominators: 31 (Qin)' in _s17 and '27 (Qin)' not in _s17, '31 (Qin)')
chk('Table S17 meta 73 species (57+16)', 'BH q across 73 species' in _s17
    and '73 species in >=2 canonical sets (57 in 2, 16 in 3)' in _s17 and '71 species' not in _s17, '73 (57+16)')
chk('Table S17 robustness canonical 31/69/203', 'canonical species of each cohort (31/69/203)' in _s17
    and '(27/69/203)' not in _s17, '31/69/203')
chk('Table S17 Qin threshold no pairs>=100', 'pairs >=60/80/100' not in _s17
    and 'Qin: pairs >=60/80' in _s17, 'no /100')

# --- consistency corrections after 2026-12-23 20:4x final review ---
chk('EPoS testable Qin species 7 of 8', has('seven were testable in EPoS')
    and 'six were testable in EPoS' not in md and has('The remaining one (102580) was not testable.'), 'seven/one')
chk('Bacteroidota count 16', has('Bacteroidota (16)') and 'Bacteroidota (15)' not in md, '16')
chk('meta largest pooled p is 100271', has('and 100271 the largest (0.66)') and '103694 the largest' not in md, '100271 (0.66)')
chk('matching excess not in Loomba', has('The nominal excess persisted in Qin and EPoS, not in Loomba.')
    and 'persisted in every estimable configuration' not in md, 'Qin+EPoS only')
chk('Loomba nominal binomial p stated', has('6 of 69 nominal (expected 3.5; binomial p = 0.13)'), 'p=0.13')
chk('cover letter Loomba p corrected', 'non-significant elevation in Loomba (6/69 against 3.5 expected; *p* = 0.13)' in cl
    and '0.0032' not in cl and 'nominal excess in every cohort' not in cl
    and 'though not in Loomba (3–6/63–69; *p* ≥ 0.13)' in cl, '0.13')
_bo = md.split('## References')[0]
_tg = {32,34,42,71,81,87,125,159,167,173,179,265,271,285}
_seen = []
for _i, _line in enumerate(_bo.split('\n'), 1):
    if _i not in _tg: continue
    _hits = []
    for _m in re.finditer(r'\((\d{1,2}(?:,\s*\d{1,2})*)\)', _line):
        _hits.append((_m.start(), _m.group(1)))
    for _m in re.finditer(r';\s*(\d{1,2}(?:,\s*\d{1,2})*)\s*[\)\]]', _line):
        _hits.append((_m.start(), _m.group(1)))
    for _m in re.finditer(r'\[(\d{1,2})\]', _line):
        _hits.append((_m.start(), _m.group(1)))
    for _, _g in sorted(_hits):
        if _i == 179 and _g == '86': continue
        for _n in [int(x) for x in _g.split(',')]:
            if _n not in _seen: _seen.append(_n)
chk('references numbered by first appearance', _seen == list(range(1, 29)), '1..28', _seen[:6])
chk('reference list reordered 15-28', all(s in md for s in [
    '19. Benjamini Y, Hochberg Y. 1995.', '20. Phipson B, Smyth GK. 2010.',
    '21. Stuart EA. 2010.', '22. DerSimonian R, Laird N. 1986.',
    '23. Higgins JP, Thompson SG. 2002.', '24. Zhang J, Liang M, Cheng C, Huang X, Zhao Z, Chen X, Wang J. 2026.',
    '25. Nychas E,', '26. Olenik M,', '27. Chen S, Zhou Y, Chen Y, Gu J. 2018.',
    '28. Chaumeil PA, Mussig AJ, Hugenholtz P, Parks DH. 2020.']), '19-28 mapped')

# --- consistency corrections after 2026-12-23 20:5x re-review ---
_ns = open(os.path.join(ROOT, 'docs/submission/Supplementary_Note_S1.md'), encoding='utf-8').read()
chk('Note S1 Bacteroidota count 16', 'Firmicutes_A (49) and Bacteroidota (16) dominate' in _ns
    and 'Bacteroidota (15)' not in _ns, 'Note S1 (16)')
chk('Note S1 matching excess excludes Loomba', 'persisted in Qin and EPoS (not in Loomba, p ≥ 0.13), but single-species thresholds did not.' in _ns
    and 'The cohort-level excess persisted, but single-species thresholds did not.' not in _ns, 'Note S1 Qin+EPoS')
chk('threshold gate sentence labels species p', has('left 2 nominal species (smallest species p = 0.023, 102545).'), 'smallest species p')

# --- audit -> assess wording (2026-12-23 21:0x, user request) ---
chk('main text uses assess, no audit', ('audit' not in md.lower())
    and has('We assessed three public chronic liver disease cohorts—237 unique subjects in Qin')
    and has('Here we assess this premise in three public chronic liver disease cohorts'), 'assess x2')
chk('cover letter uses assess, no audit', ('audit' not in cl.lower())
    and 'We assessed three public chronic-liver-disease cohorts — a Chinese cirrhosis cohort' in cl, 'CL assess')

# --- 2026-12-23 21:2x: binomial test convention + Qin sites>=200 gate ---
chk('Methods states upper-tail binomial test for nominal excess',
    has('Nominal species (permutation p < 0.05) were counted, and their excess over the 5% expectation was tested against the upper tail of the binomial distribution.'), 'upper tail')
chk('Methods states HiSeq/same-block binomial tests were two-sided',
    has('for these two subsets the binomial test of nominal excess was two-sided'), 'two-sided')
_s6 = pd.read_csv(os.path.join(T, 'Table_S6_threshold_sensitivity.tsv'), sep='\t', dtype=str)
_q = _s6[_s6.cohort == 'Qin'].set_index('config')
_b, _g = _q.loc['Qin baseline (31 species)'], _q.loc['Qin sites_used>=200']
chk('Qin sites>=200 gate equals baseline and is named',
    (_g['n'], _g['nominal'], _g['binom_p'], _g['min_species']) == (_b['n'], _b['nominal'], _b['binom_p'], _b['min_species'])
    and has('The ≥200 used-sites gate reproduced the baseline (31 species, 8 nominal)'),
    '31/8 same p', (_g['n'], _g['nominal']))

# --- 2026-12-23 22:xx: public archive URL/DOI and machine-path cleanup ---
chk('Data availability gives GitHub repo + tag and Zenodo concept DOI',
    has('https://github.com/JunzhongWang/microbial-strain-variants-in-public-liver-disease-metagenomes')
    and has('tag v3.0.1') and '10.5281/zenodo.25568363' in md and re.search(r'10\.5281/zenodo\.\d+', md) is not None
    and 'will be deposited' not in md and 'persistent DOI' not in md, 'GitHub+Zenodo DOI')
chk('main text has no /mnt paths and correct LD script name',
    '/mnt/' not in md and 'extra_ld_equiv_tax_v16.py' in md and 'extra_ld_top_sites.py' not in md
    and os.path.exists(os.path.join(ROOT, 'scripts/extra_ld_equiv_tax_v16.py')), 'extra_ld_equiv_tax_v16.py')
_s17 = open(os.path.join(T, 'Table_S8_reproducibility.tsv'), encoding='utf-8').read()
chk('Table S17 has no machine paths or Cloud archive references',
    '/mnt/' not in _s17 and 'Cloud archive' not in _s17 and 'salvaged_data' not in _s17
    and _s17.count('Archived working copy (MD5-verified); available from the corresponding author on request.') == 10,
    '10 archived-copy rows')
chk('cover letter data availability updated to archive',
    'will be archived in a public repository' not in cl and 'tag v3.0.1' in cl
    and re.search(r'10\.5281/zenodo\.\d+', cl) is not None, 'CL archive')

# --- 2026-12-23 23:2x: CRediT final (user-confirmed writing roles) ---
chk('CRediT final writing roles: Junzhong Wang only',
    has('Writing – original draft: Junzhong Wang. Writing – review & editing: Junzhong Wang.')
    and 'Writing – original draft: Jing Zhang' not in md
    and 'Writing – review & editing: all authors' not in md
    and has('All authors read and approved the final manuscript.'), 'CRediT writing x2')

# --- 2026-12-23 23:5x: workflow figure displayed as Fig. S6 must be titled S6 ---
import fitz as _fitz
_wfpdf = os.path.join(ROOT, 'docs/figures/figS5_workflow.pdf')
_wftxt = ' '.join(_pg.get_text() for _pg in _fitz.open(_wfpdf))
chk('workflow figure (displayed Fig. S6) internally titled S6, not S5',
    "ax.set_title('Figure S6  Analysis workflow and decision chain'" in f5
    and 'Figure S5  Analysis workflow' not in f5
    and 'Figure S6  Analysis workflow and decision chain' in _wftxt and 'Figure S5' not in _wftxt,
    'Fig. S6 title in image')
_supp = _fitz.open(os.path.join(ROOT, 'docs/submission/pdf/M3A_Supplementary_Materials_v3.0.pdf'))
_supp_txt = '\n'.join(_pg.get_text() for _pg in _supp)
chk('supplementary PDF 60 pages with Fig. S6 workflow legend',
    _supp.page_count == 60 and 'Figure S6. Analysis workflow and decision chain.' in _supp_txt
    and 'Figure S5. Analysis workflow' not in _supp_txt, '60 pages, Fig. S6 legend')

out = pd.DataFrame(checks)
out.to_csv(os.path.join(V3, 'number_audit_v3.tsv'), sep='\t', index=False)
print(out.to_string())
print('PASS', (out.status == 'PASS').sum(), 'FAIL', (out.status == 'FAIL').sum())
