#!/usr/bin/env python3
"""check_v4_text_gates.py — post-edit consistency gates for the v4 manuscript text.

Guards the four seam fixes of 2026-12-24 (BH arithmetic closure, cohort-qualified
45-fold, 103990 wording, 'replicate' wording) plus word limits.  Run before rebuild.
"""
from pathlib import Path

D = Path(__file__).resolve().parents[2] / 'docs' / 'revision_v4'
md = (D / 'M3A_manuscript_v4_mSystems_20261224.md').read_text(encoding='utf-8')
sn = (D / 'Supplementary_Note_S1_v4.md').read_text(encoding='utf-8')
cl = (D / 'Cover_Letter_v4_mSystems_20261224.md').read_text(encoding='utf-8')

BAN = ['only strong spline', '≤0.06% for all others', 'replicate in an independent cohort',
       'replicates in direction and size', 'replicates in EPoS']
for name, s in (('md', md), ('note', sn), ('cl', cl)):
    for b in BAN:
        assert b not in s, (name, b)

REQ_MD = ['45-fold in Qin and 34-fold in EPoS',
          'A tenfold read-share difference multiplied calling odds by a median 34-fold (IQR 17–69; Table S31).',
          '25 species gained and 14 lost BH significance, or 24 gained and 14 lost',
          'giving 99 of 682 species after BH (100 of 683 if the degenerate fit is counted)',
          'only large spline odds ratio', 'smallest for 103813: spline OR 0.52, q = 0.050',
          '≤0.061% for all others', 'exploratory single-species effect',
          'The case term was similarly small and negative in EPoS',
          'that was also present in EPoS', 'which was also present in EPoS']
for r in REQ_MD:
    assert md.count(r) >= 1, ('md missing', r)

REQ_SN = ['25 species gained and 14 lost BH significance, or 24 gained and 14 lost',
          'giving 99 of 682 species after BH (100 of 683 if the degenerate fit is counted',
          'only large spline odds ratio', '≤0.061% for all others',
          'similarly small and negative in both cohorts (median OR 0.96 in Qin, 0.99 in EPoS)']
for r in REQ_SN:
    assert r in sn, ('note missing', r)

lines = md.split('\n')
na = len(lines[20].replace('*', '').split())
ni = len(lines[23].replace('*', '').split())
assert lines[20].startswith('Strain-level variants') and lines[23].startswith('Public stool metagenomes')
assert na <= 250, na
assert ni <= 150, ni
assert f'The revised Abstract is {na} words and the Importance is {ni} words.' in cl
assert 'gave a similarly small negative case term' in cl
# arithmetic closure checks
assert 89 + 24 - 14 == 99 and 89 + 25 - 14 == 100
print(f'text gates OK | Abstract {na} words | Importance {ni} words')
