#!/usr/bin/env python3
"""check_v5_text_gates.py — consistency gates for the v5 manuscript texts.

Guards: (1) the Claude-v5 edits are present verbatim; (2) the six findings of
the 2026-12-25 review are closed and the superseded strings are gone;
(3) word limits; (4) arithmetic closure of the BH gained/lost counts.
Run from m3_snv/: python3 scripts/v5/check_v5_text_gates.py
"""
from pathlib import Path

D = Path(__file__).resolve().parents[2] / 'docs' / 'revision_v5'
md = (D / 'M3A_manuscript_v5_mSystems_20261225.md').read_text(encoding='utf-8')
sn = (D / 'Supplementary_Note_S1_v5.md').read_text(encoding='utf-8')
cl = (D / 'Cover_Letter_v5_mSystems_20261225.md').read_text(encoding='utf-8')
s17 = (D / 'tables' / 'Table_S17_reproducibility_v4.tsv').read_text(encoding='utf-8')

BAN_MD = [
    'European-American', 'both European cohorts', '2.4 M variants',
    'Odds ratios of 0 or >10', 'case OR 0, 9,709', 'only strong spline',
    '≤0.06% for all others', 'replicate in an independent cohort',
    '*Faecalibacterium prausnitzii* A and C,', 'Among 123 cases, 123 had',
    '42–144/237', '18–61%, median 26%', 'about 6% of the log-odds',
    'the lower edge of the observed per-species median callable counts',
    'Covariate was mean species coverage', '14, 15)',
    'The case term was similarly small and negative in EPoS',
    # v5c (2026-12-25 22:4x): undefined term and inexact thinning medians
    'reference-aligned', '116–175', '88–132',
]
for b in BAN_MD:
    assert b not in md, b
for b in ['European pairs', 'both European cohorts', '(10, 14, 15)',
          'underestimates the high-abundance species', 'overestimates the lowest tail',
          'halving the pairs from 75 to 8', '87–132', '116–175']:
    assert b not in sn, b
for b in ['247 words', 'both European cohorts', 'reference-aligned']:
    assert b not in cl, b

REQ_MD = [
    # Claude v5 edits
    'passed Bonferroni and false-discovery control',
    'Inverting the same curve indicates',
    '53 after BH correction, with effects in both directions, and inverse-variance meta-analysis gave OR 0.97 (95% CI 0.94–0.99)',
    'it is equivalent to a 2–6% lower read share (see below)',
    'as expected for a commensal-depleted cirrhosis microbiome',
    'The boundary δ80 = √(q₁₋α(T) − q₂₀(T)) is the coherent shift of δ across sites that would be detected in 80% of experiments at the Bonferroni α.',
    '**No severity gradient within Qin.** All 123 cases had a valid',
    'Covariates were mean species coverage plus age, sex and BMI in Qin',
    'within the lower part of the range of observed per-species median callable counts (21–157/237, i.e. 9–66%, median 28%; Table S2;',
    'bases; *p* species relative abundance; L genome length)',
    'previously published studies (10, 14–16)',
    # review fixes
    '(case OR 9,709 for 101334, 741 for 101987 and 237 for 104194; numerically 0 for 100441, 103958 and 104507, with a spline OR of 1.07 × 10¹³ for 100441), each carrying',
    'Extreme odds ratios (case OR 9,709 for 101334, 741 for 101987 and 237 for 104194; numerically 0 for 100441, 103958 and 104507, with a spline OR of 1.07 × 10¹³ for 100441) arise from sparse-species quasi-complete separation;',
    'GT-Pro pangenome catalog (881 gut species) → Step 1',
    'The US cohort (14) comprises 86 samples',
    'Because Qin carries the opposite sign to both non-Qin cohorts,',
    'for the 18, 29 and 61 species with ≥30 shared eligible sites (Table S18)',
    'Species enter this site-level panel on ≥30 shared eligible sites, not on the species-level testability criteria of Table S2 (16 of the 18 Qin–Loomba and 59 of the 61 Loomba–EPoS species are testable in both cohorts; 100133 is testable in both but has <30 shared sites); restricted to species testable in both cohorts the median correlations are −0.08, −0.03 and 0.01.',
    '*Faecalibacterium prausnitzii* A, C and D,',
    'in Qin both *F. prausnitzii* A and B were nominal (*P* = 0.044 and 0.023; BH q = 0.17 and 0.11; Table S2), while A, C and D were depleted in abundance (q ≤ 0.0014; Table S5)',
    # paragraph breaks (three new paragraph starts)
    '\n\nIn EPoS the same model (170 samples;',
    '(Table S31).\n\nOn the abundance scale the residual equals a 2.2% lower read share',
    'rather than single-locus signal.\n\nEPoS had 50 blocks',
    # 2026-12-25 22:0x: Table S25 citation added at the Loomba 3-block sentence
    '(Table S1; Fig. S1; Table S25).',
    # v5c: exact 5-kb/10-kb median site counts
    'reduced the median site count per species to 116.5–175 and 87.5–132, respectively',
]
for r in REQ_MD:
    assert md.count(r) == 1, (md.count(r), r[:80])
# v5c: the shift term is now used identically in Abstract and Results
assert md.count('coherent, sign-consistent shift') == md.count('coherent, sign-consistent'), md.count('coherent, sign-consistent')
assert md.count('coherent, sign-consistent shift') >= 3

REQ_SN = [
    'with the two Qin-containing pairs opposite in sign to the Loomba–EPoS pair',
    # v5c: Poisson bias direction, pair-count wording, exact 10-kb medians
    'the fixed-λ Poisson prediction overestimates the high-abundance species',
    'and underestimates the lowest tail (356 species',
    'reducing the pairs from 75 to 8 (about one-ninth) raises the boundary',
    'fell to 116.5–175 at 5 kb and 87.5–132 at 10 kb',
    'Among the seven φ > 10⁴ species, 103990 had the only large spline odds ratio',
    'giving 99 of 682 species after BH (100 of 683 if the degenerate fit is counted',
]
for r in REQ_SN:
    assert r in sn, r

REQ_CL = ['The revised Abstract is 249 words and the Importance is 142 words.',
          'because Qin is opposite in sign to both non-Qin cohorts',
          'coherent, sign-consistent shift',
          '**Date**: 25 December 2026']
for r in REQ_CL:
    assert r in cl, r

assert 'C34 v5 text and legend corrections' in s17
assert 'C36 v5c text corrections' in s17

lines = md.split('\n')
assert lines[20].startswith('Strain-level variants')
na = len(lines[20].replace('*', '').split())
ni = len(lines[23].replace('*', '').split())
assert na == 249 and na <= 250, na
assert ni == 142 and ni <= 150, ni
# arithmetic closure
assert 89 + 24 - 14 == 99 and 89 + 25 - 14 == 100
print(f'v5 text gates OK | Abstract {na} words | Importance {ni} words')

# ---- panel-level citation gate (v5b, 2026-12-25) ---------------------------------
# Every labelled panel (A), (B), ... declared in a figure legend must be cited in the
# main text as Figure/Fig. <number><letter> (ranges such as S4A–B count), and the
# first-citation order of the panels must equal the legend order.
import re as _re

_CITE = _re.compile(r'(?:Fig\.?|Figure)\s*(S?\d+)([A-Z](?:\s*[\u2013\u2014-]\s*[A-Z])?(?:\s*(?:,|and|&)\s*[A-Z])*)?')


def _legend_panels(text):
    out = {}
    for line in text.split('\n'):
        ls = line.strip()
        m = _re.match(r'!\[\*\*Figure\s*(S?\d+)\.\*\*', ls) or _re.match(r'-\s*\*\*Figure\s*(S?\d+)\.\*\*', ls)
        if m:
            panels = _re.findall(r'\(([A-Z])\)', ls)
            if panels:
                out[m.group(1)] = panels
    return out


def _panel_cites(body):
    cites = {}
    for m in _CITE.finditer(body):
        fig, cap = m.group(1), m.group(2)
        if not cap:
            continue
        letters = []
        for part in _re.split(r'\s*(?:,|and|&)\s*', cap.strip()):
            if _re.search(r'[\u2013\u2014-]', part):
                a, b = _re.split(r'\s*[\u2013\u2014-]\s*', part)
                letters += [chr(c) for c in range(ord(a), ord(b) + 1)]
            elif part:
                letters.append(part)
        for L in letters:
            cites.setdefault(fig, []).append((m.start(), L))
    return cites


_lines = md.split('\n')
_cut = next(i for i, l in enumerate(_lines) if l.strip() == '## Supplementary figure and table legends')
_body = '\n'.join(l for l in _lines[:_cut] if not l.strip().startswith('!['))
_cites = _panel_cites(_body)
_legends = _legend_panels(md)
assert _legends, 'no lettered figure legends found'
for _fig in sorted(_legends, key=lambda x: (x.startswith('S'), int(x.lstrip('S')))):
    _panels = _legends[_fig]
    _occ = sorted(_cites.get(_fig, []))
    _seen = []
    for _pos, _L in _occ:
        if _L not in _seen:
            _seen.append(_L)
    _missing = [p for p in _panels if p not in _seen]
    _extra = [L for L in _seen if L not in _panels]
    assert not _missing, f'Figure {_fig}: labelled panels never cited in text: {_missing}'
    assert not _extra, f'Figure {_fig}: citations to undeclared panel letters: {_extra}'
    assert _seen == _panels, f'Figure {_fig}: first-citation order {_seen} != legend order {_panels}'
print('panel gate OK | ' + ', '.join(f'{k}:{"".join(v)}' for k, v in sorted(_legends.items(), key=lambda kv: (kv[0].startswith("S"), int(kv[0].lstrip("S"))))))

