#!/usr/bin/env python3
"""apply_v5c_20261225.py — text-only fixes to Note S1 and Cover Letter (2026-12-25).

Prepared after the v5 self-review found four defects in the supplementary Note
and one undefined term in the Abstract / Cover Letter:

  N1  Note S1 S1.5: Poisson bias direction reversed
      ("underestimates the high-abundance species ... overestimates the lowest tail"
       -> overestimates high-abundance, underestimates lowest tail; matches main text
       and the Note's own numbers, observed/predicted 0.33-0.50 and predicted 2.5e-4
       vs observed 0.0084)
  N2  Note S1 S1.5: "halving the pairs from 75 to 8" -> "reducing the pairs from 75
      to 8 (about one-ninth)"
  N3  Note S1 S1.5: 10-kb thinning range 87-132 -> 87.5-132 (Table S32 exact median;
      main text 88-132 -> 88.5? no: 87.5-132; same change applied to the manuscript
      by apply_v5_20261225.py layer C, together with 116-175 -> 116.5-175)
  C1  Cover Letter: "coherent, reference-aligned shift" -> "coherent, sign-consistent
      shift" (same term as Abstract; the phrase is used once in the manuscript and
      was otherwise undefined)

Run from m3_snv/ with: python3 scripts/v5/apply_v5c_20261225.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
D = ROOT / 'docs' / 'revision_v5'
NOTE = D / 'Supplementary_Note_S1_v5.md'
COVER = D / 'Cover_Letter_v5_mSystems_20261225.md'

NOTE_EDITS = [
    ("the fixed-λ Poisson prediction underestimates the high-abundance species",
     "the fixed-λ Poisson prediction overestimates the high-abundance species"),
    ("and overestimates the lowest tail (356 species",
     "and underestimates the lowest tail (356 species"),
    ("Because δ80 scales as c/√P, halving the pairs from 75 to 8 raises the boundary",
     "Because δ80 scales as c/√P, reducing the pairs from 75 to 8 (about one-ninth) raises the boundary"),
    ("fell to 116–175 at 5 kb and 87–132 at 10 kb",
     "fell to 116.5–175 at 5 kb and 87.5–132 at 10 kb"),
]
COVER_EDITS = [
    ("coherent, reference-aligned shift",
     "coherent, sign-consistent shift"),
]


def patch(path, edits):
    s = path.read_text(encoding='utf-8')
    for old, new in edits:
        c = s.count(old)
        if c != 1:
            raise SystemExit(f'count={c} for {old[:90]!r} in {path.name}')
        s = s.replace(old, new)
    path.write_text(s, encoding='utf-8')
    print(f'patched {path.name}: {len(edits)} replacements')


if __name__ == '__main__':
    patch(NOTE, NOTE_EDITS)
    patch(COVER, COVER_EDITS)
