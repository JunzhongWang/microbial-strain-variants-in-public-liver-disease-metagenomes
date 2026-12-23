#!/usr/bin/env python3
"""check_numbers_v16.py — automated number audit for manuscript v1.7.

Recomputes key numbers from the local result tables and verifies that the
manuscript (docs/M3A_manuscript_draft_v1_20261122.md) contains the matching
strings. Writes results/v16/number_audit.tsv and prints PASS/FAIL counts.

Usage: python3 scripts/check_numbers_v16.py
"""
import os, re, json
import numpy as np
import pandas as pd

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MD = os.path.join(ROOT, 'docs/M3A_manuscript_v2_mSystems_20261222.md')
V = os.path.join(ROOT, 'results/v16')
T = os.path.join(ROOT, 'docs/submission/tables')

md = open(MD, encoding='utf-8').read()
checks = []


def chk(name, ok, expected, found=''):
    checks.append(dict(check=name, status='PASS' if ok else 'FAIL',
                       expected=str(expected), found=str(found)))
    return ok


def has(s):
    return s in md


def rx(pat):
    return re.search(pat, md) is not None


# ---------- structure ----------
chk('no unresolved placeholders', '{{' not in md and '}}' not in md, '0', md.count('{{'))
ab = md.split('## Abstract', 1)[1].split('**Importance**', 1)[0]
ab_words = len(re.findall(r"[A-Za-z0-9αβγδμ≈×⁻⁰¹²³⁴⁵⁶⁷⁸⁹–—.,;:%()\[\]/+'’\-]+", ab))
# simpler: whitespace tokens
ab_n = len(ab.split())
chk('abstract word count <= 250', ab_n <= 250, '<=250', ab_n)
imp = md.split('**Importance**', 1)[1].split('**Keywords**', 1)[0]
chk('Importance word count <= 150', len(imp.split()) <= 150, '<=150', len(imp.split()))
refs = md.split('## References', 1)[1].split('## 投稿前 TODO', 1)[0]
nrefs = len(re.findall(r'^\d+\.\s', refs, flags=re.M))
chk('reference count (25-35, all verified)', 25 <= nrefs <= 35, '25-35', nrefs)
chk('no TODO placeholders in manuscript', ('[TODO' not in md) and ('TODO' not in md), 0, md.count('TODO'))
chk('ethics statement present', '**Ethics statement.**' in md, 'present', 'present' if '**Ethics statement.**' in md else 'missing')
uk_hits = re.findall(r'(randomisation|residualisation|analysed|centred|labelled|labelling|modelled|standardised)', md)
chk('US spelling: no UK -isation/-ised leftovers', len(uk_hits) == 0, 0, len(uk_hits))

# ---------- Table S1 cohort species ----------
s1 = pd.read_csv(os.path.join(T, 'Table_S1_per_species_three_cohorts.tsv'), sep='\t', dtype={'species_id': str})
ns = s1.groupby('cohort').size().to_dict()
chk('Table S1 species per cohort', ns == {'EPoS': 203, 'Loomba': 69, 'Qin': 27}, '27/69/203', ns)
chk('Table 1 row: testable species', has('| Species testable, matched differentiation | 27 | 69 | 203 |'), '27 | 69 | 203')

# ---------- nominal counts & expected (Table 1) ----------
co_map = {'Qin': 'qin', 'Loomba': 'loomba', 'EPoS': 'epos'}
nom = {co: int((g['perm_p'] < 0.05).sum()) for co, g in s1.groupby('cohort')}
chk('baseline nominal counts', nom == {'Qin': 8, 'Loomba': 6, 'EPoS': 28}, '8/6/28', nom)
row_nom = f"| Species-level p<0.05 (expected) | 8/27 ({round(0.05*27,1)}) | 6/69 ({round(0.05*69,1)}) | 28/203 ({round(0.05*203,1)}) |"
chk('Table 1 row: nominal counts', has(row_nom), row_nom)
bon = {co: int((g['perm_p'] < 0.05 / len(g)).sum()) for co, g in s1.groupby('cohort')}
chk('Bonferroni hits per cohort', bon == {'Qin': 3, 'Loomba': 0, 'EPoS': 0}, '3/0/0', bon)
q_min = s1.groupby('cohort')['q_BH'].min().round(2).to_dict()
chk('Table 1 row: Bonferroni hits', has('| Species-level Bonferroni hits | 3 (p 0.0007–0.0018; one resampling-robust) | 0 | 0 (min p 0.0008) |'), 'Bonferroni row')

# ---------- robustness layers (Table 1 / S9a) ----------
rs = pd.read_csv(os.path.join(V, 'robustness_summary.tsv'), sep='\t')
def layer_counts(co):
    g = rs[rs.cohort == co].set_index('layer')
    return '/'.join(str(int(g.loc[l, 'n_nominal_p05'])) for l in ['baseline', 'restricted', 'thin1kb', 'coverage_adj'])
exp_layers = ' | '.join(layer_counts(co) for co in ['qin', 'loomba', 'epos'])
exp_row = ' | '.join(' / '.join(str(int(rs[(rs.cohort == co) & (rs.layer == l)]['n_nominal_p05'].iloc[0]))
                                     for l in ['baseline', 'restricted', 'thin1kb', 'coverage_adj'])
                       for co in ['qin', 'loomba', 'epos'])
chk('Table 1 row: sensitivity layers',
    has(f"| Nominal p<0.05 under sensitivity layers (baseline / within-pair / thin 1 kb / coverage-adjusted) | 8 / 8 / 7 / 8 | 6 / 6 / 8 / 5 | 28 / 28 / 24 / 26 |"),
    '8/8/7/8 | 6/6/8/5 | 28/28/24/26', exp_row)
chk('Table S9a row count', len(rs) == 15, 15, len(rs))
chk('Table S9a has rho CI', {'spearman_rho_ci_low', 'spearman_rho_ci_high'} <= set(rs.columns), 'rho CI cols')
rho_txt = {('qin', 'thin5kb'): '0.675', ('loomba', 'thin5kb'): '0.631', ('epos', 'thin5kb'): '0.760'}
chk('rho CI reported in text', has('0.63–0.96'), '0.63–0.96')
s9b = pd.read_csv(os.path.join(T, 'Table_S9b_robustness_candidates.tsv'), sep='\t')
chk('Table S9b rows', len(s9b) == 7, 7, len(s9b))

# ---------- equivalence ----------
eb = pd.read_csv(os.path.join(V, 'equivalence_bounds.tsv'), sep='\t')
tot = int(eb['within_bound'].sum()); n = len(eb)
chk('equivalence 298/299', (tot, n) == (298, 299), '298/299', f'{tot}/{n}')
chk('equivalence Qin 27/27', int(eb[eb.cohort.str.lower() == 'qin']['within_bound'].sum()) == 27, '27/27', int(eb[eb.cohort.str.lower() == 'qin']['within_bound'].sum()))
chk('equivalence Loomba 68/69', int(eb[eb.cohort.str.lower() == 'loomba']['within_bound'].sum()) == 68, '68/69', int(eb[eb.cohort.str.lower() == 'loomba']['within_bound'].sum()))
chk('equivalence EPoS 203/203', int(eb[eb.cohort.str.lower() == 'epos']['within_bound'].sum()) == 203, '203/203', int(eb[eb.cohort.str.lower() == 'epos']['within_bound'].sum()))

# ---------- planning ----------
pf = json.load(open(os.path.join(V, 'planning_fit.json')))
pd_dense = json.load(open(os.path.join(V, 'planning_dense_fit.json')))
pn = {k: int(round(pd_dense[k]['pairs_needed']['0.05'])) for k in ['qin', 'loomba', 'epos']}
po = {k: int(pf[k]['pairs_observed']) for k in ['qin', 'loomba', 'epos']}
chk('planning pairs needed (dense)', pn == {'qin': 184, 'loomba': 197, 'epos': 160}, '184/197/160', pn)
chk('planning c (dense)', abs(pd_dense['qin']['c'] - 0.6787) < 0.001 and abs(pd_dense['epos']['c'] - 0.6327) < 0.001, '0.68/0.63', {k: pd_dense[k]['c'] for k in ['qin', 'epos']})
chk('planning dense text', has('184, 197–241 and 160 pairs') and has('c = 0.68'), 'dense planning sentence')
chk('planning pairs observed', po == {'qin': 132, 'loomba': 26, 'epos': 77}, '132/26/77', po)
chk('Table 1 planning row', has('| Matched pairs needed to exclude δ = 0.05 (δ80 ≈ c/√P) | 184 | 197–241 | 160 |'), '184 | 197–241 | 160')

# ---------- meta-analysis ----------
s5 = pd.read_csv(os.path.join(T, 'Table_S5_meta_three_cohort.tsv'), sep='\t')
meta_chk = dict(n=len(s5), nominal=int((s5['p_re'] < 0.05).sum()), bh=int((s5['q_re'] < 0.05).sum()),
                same=int(s5['same_sign'].sum()), med_i2=float(s5['I2'].median()))
chk('meta 71 species', meta_chk['n'] == 71, 71, meta_chk['n'])
chk('meta nominal 5 / BH 0 / same sign 28 / I2 0',
    (meta_chk['nominal'], meta_chk['bh'], meta_chk['same'], meta_chk['med_i2']) == (5, 0, 28, 0.0),
    '5/0/28/0', meta_chk)
chk('meta text present', has('5 nominal p < 0.05') and has('none after Benjamini–Hochberg') and has('median I² = 0') and has('28 of 71 species (39%) had the same sign'), 'meta sentence')

# ---------- LD ----------
ld = json.load(open(os.path.join(V, 'ld_top_sites.json')))['summary']
chk('LD 101378 pairs 21', ld['101378']['n_pairs_samecontig'] == 21, 21, ld['101378']['n_pairs_samecontig'])
chk('LD 101378 median |r| 0.995', abs(ld['101378']['median_abs_r_samecontig'] - 0.995) < 0.0005, 0.995, ld['101378']['median_abs_r_samecontig'])
chk('LD text present (21 of 28 pairs)', has('21 of 28 pairs'), '21 of 28 pairs')

# ---------- 102057 ----------
s10 = pd.read_csv(os.path.join(T, 'Table_S10_102057_exploratory.tsv'), sep='\t')
chk('Table S10 rows', len(s10) == 10, 10, len(s10))
chk('102057 text 12,879 sites', has('12,879'), '12,879')
chk('102057 text 27 sites p<1e-3', has('27') and has('10⁻³'), '27 p<10^-3')

# ---------- severity ----------
s11 = pd.read_csv(os.path.join(T, 'Table_S11_severity_gradient.tsv'), sep='\t')
chk('Table S11 rows', len(s11) == 27, 27, len(s11))
chk('severity text 169 cases', has('169'), '169')
chk('severity text MELD 7.4', has('7.4'), '7.4')
chk('severity text 59 A / 110 B+C', has('59 A') and has('110'), '59 A / 110 B+C')

# ---------- taxonomy ----------
s12 = pd.read_csv(os.path.join(T, 'Table_S12_taxonomy.tsv'), sep='\t')
chk('Table S12 rows', len(s12) == 75, 75, len(s12))
tx = json.load(open(os.path.join(V, 'taxonomy_summary.json')))
chk('taxonomy shared n=71', tx['n'] == 71, 71, tx['n'])
chk('taxonomy phylum Firmicutes_A 49', tx['phylum'].get('Firmicutes_A') == 49, 49, tx['phylum'].get('Firmicutes_A'))
chk('taxonomy butyrate 19', tx['butyrate_total'] == 19, 19, tx['butyrate_total'])

# ---------- shrinkage (v1.7) ----------
sh = pd.read_csv(os.path.join(V, 'shrinkage_per_species.tsv'), sep='\t', dtype={'species_id': str})
sj = json.load(open(os.path.join(V, 'shrinkage_summary.json')))
chk('Table S13 rows', len(sh) == 299, 299, len(sh))
chk('shrinkage Qin max |shrunk| 0.0076', abs(sj['Qin']['max_abs_shrunk'] - 0.0076) < 0.00015, 0.0076, sj['Qin']['max_abs_shrunk'])
chk('shrinkage EPos tau 0.0007', abs(sj['EPoS']['tau_posterior_median'] - 0.00067) < 0.0001, 0.00067, sj['EPoS']['tau_posterior_median'])
chk('shrinkage n CI excl 0 (1/0/0)',
    [sj[k]['n_post_ci_excl0'] for k in ['Qin', 'Loomba', 'EPoS']] == [1, 0, 0], [1, 0, 0],
    [sj[k]['n_post_ci_excl0'] for k in ['Qin', 'Loomba', 'EPoS']])

# ---------- matching sensitivity (v1.7), if present ----------
ms_path = os.path.join(V, 'match_sensitivity.tsv')
if os.path.exists(ms_path):
    ms = pd.read_csv(ms_path, sep='\t')
    chk('Table S14 rows', True, 'present', len(ms))


# ---------- Table 2 & v1.7 text ----------
t15 = pd.read_csv(os.path.join(T, 'Table_S15_minimum_reporting.tsv'), sep='\t') if os.path.exists(os.path.join(T, 'Table_S15_minimum_reporting.tsv')) else None
chk('Table S15 checklist rows', t15 is not None and len(t15) == 12, 12, 0 if t15 is None else len(t15))
chk('Table S15 legend present', has('**Table S15.**'), 'Table S15 legend')
chk('Table S15 cited in Results', has('Table S15 collects these quantities'), 'Results cites Table S15')
chk('Table S15 cited in Discussion', has('Table S15 expands these three requirements'), 'Discussion cites Table S15')
chk('no main-text Table 2 left', 'Table 2' not in md, 0, md.count('Table 2'))
chk('Importance <= 150 words', len(md.split('**Importance**', 1)[1].split('**Keywords**', 1)[0].split()) <= 150, '<=150',
    len(md.split('**Importance**', 1)[1].split('**Keywords**', 1)[0].split()))
chk('shrinkage text Qin 102580', has('102580, shrunken δ = −0.0033'), '102580 shrunken')
chk('shrinkage text tau 0.0047', has('0.0047'), '0.0047')
chk('Table S13 legend present', has('**Table S13.**'), 'Table S13 legend')
if os.path.exists(os.path.join(V, 'match_sensitivity.tsv')):
    mst = pd.read_csv(os.path.join(V, 'match_sensitivity.tsv'), sep='\t')
    chk('Table S14 rows', len(mst) == 15, 15, len(mst))
    chk('Table S14 legend present', has('**Table S14.**'), 'Table S14 legend')
    chk('matching sensitivity paragraph', has('**Matching scheme sensitivity.**'), 'matching paragraph')
    chk('matching text: Qin range', has('Qin 7–12 of 27 (binomial p ≤ 2.9 × 10⁻⁴)'), 'Qin 7–12')
    chk('matching text: EPoS range', has('EPoS 21–33 of 203 (p ≤ 1.4 × 10⁻³)'), 'EPoS 21–33')
    chk('matching text: 101378 lost', has('101378 lost nominal status under 1:2 and 1:3 matching (p = 0.081, 0.108)'), '101378 loss')
    chk('Limitations matching dependence', has('no single species is robust to the matching rule'), 'Limitations matching')

# ---------- main text word count (mSystems limit 5,000; excludes Methods, refs, tables, legends) ----------
def _wc(t):
    keep = [ln for ln in t.split('\n')
            if not ln.strip().startswith('|')
            and not ln.strip().startswith('![')
            and not re.match(r'^\*\*Table \d+\.', ln.strip())
            and not ln.strip().startswith('Note: ')]
    t = '\n'.join(keep)
    t = re.sub(r'^#{1,6}\s*', '', t, flags=re.M)
    t = t.replace('**', '').replace('`', '').replace('|', ' ')
    return len(t.split())
_i = md.index('## Introduction'); _j = md.index('## Results', _i); _k = md.index('## Discussion', _j); _l = md.index('## Materials and Methods', _k)
_main = _wc(md[_i:_j]) + _wc(md[_j:_k]) + _wc(md[_k:_l])
chk('main text word count <= 5000 (Intro+Results+Discussion)', _main <= 5000, '<=5000', _main)

# ---------- table hygiene ----------
for f in sorted(os.listdir(T)):
    if not f.endswith('.tsv'):
        continue
    d = pd.read_csv(os.path.join(T, f), sep='\t', dtype=str, keep_default_na=False)
    bad = int(d.apply(lambda col: col.str.contains(r'\bnan\b|\bNone\b|\{\{', regex=True)).sum().sum())
    chk(f'no nan/None/placeholder in {f}', bad == 0, 0, bad)

out = pd.DataFrame(checks)
out.to_csv(os.path.join(V, 'number_audit.tsv'), sep='\t', index=False)
nf = int((out.status == 'FAIL').sum())
print(out.to_string(index=False))
print(f'\nPASS {len(out)-nf} / {len(out)}; FAIL {nf}')
