#!/usr/bin/env python3
"""apply_v6_20261226.py — build the v6 manuscript markdown from the v5c source.

Text-only edits (no analysis, no table values recomputed):

  (A) the eight tracked edits made by Claude in
      ~/Desktop/M3A_manuscript_v6_mSystems_revised.docx, with the two
      mis-stated ones replaced by accurate wording (see B below):
      A1  103990 "estimate was null" -> "not statistically significant"
      A2  18/182: "binomial P" -> "two-sided binomial P"
      A3  Fig. 4C legend: "sample accession" -> "run accession"
      A4  100133 sentence (Table S18 legend): pinpoint cohorts and exclusion
      A5  Fig. 6C legend: "matched pairs injected" -> "sites injected"
      A6  Fig. 6D legend: state that only the two species with pooled P<0.10 print
      A7  Ref. 11: T~H~1 is rendered as a true subscript by the builders
      A8  Fig. 4D legend: mean rho stated as the mean of the 20 per-split
          correlations (Claude's "smoothed" was not what the plotting code does)
  (B) P0/P1 fixes from the 2026-12-26 internal audit:
      B1  "eight run-ordered blocks" -> "six run-ordered blocks" (3 places:
          Results, Fig. 4C legend, Methods) and "~40 samples" -> "~40 subjects"
          (Qin has 237 subjects; blocks are 237 // 40 = 6)
      B2  Fig. 1C: histogram no longer truncated at 120 callable samples
          (the script now draws the full 0-237 range, max observed 221)
      B3  Fig. 2B: near-origin inset added; legend mentions it with the exact
          values (102057: T_obs = 0.00774, q_bon = 0.00731)
      B4  Fig. 4D legend: "mean Spearman rho = 0.47" -> "across the 20 per-split
          correlations"
      B5  Fig. 6D legend/axis footnote: use "pooled" (not "meta") and state
          that the printed values are the two species with pooled P < 0.10
      B6  Table S18 legend: say 100133 is not in the Loomba-EPoS panel
  (C) all main-figure image paths point to docs/revision_v6/figures/
  (D) Cover Letter date updated to 26 December 2026

Run from m3_snv/ with: python3 scripts/v6/apply_v6_20261226.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'docs/revision_v5/M3A_manuscript_v5_mSystems_20261225.md'
DST = ROOT / 'docs/revision_v6/M3A_manuscript_v6_mSystems_20261226.md'
COVER = ROOT / 'docs/revision_v6/Cover_Letter_v6_mSystems_20261226.md'

EDITS = [
    # ---- A1
    ("and its linear-model estimate was null (OR 11.4",
     "and its linear-model estimate was not statistically significant (OR 11.4"),
    # ---- A2
    ("5% expectation; binomial *P* = 0.0057), down from 28 of 203",
     "5% expectation; two-sided binomial *P* = 0.0057), down from 28 of 203"),
    # ---- A3 + B1 (Fig. 4C legend)
    ("(C) Qin sample accession number against outcome (AUC = 0.953; median bars; eight run-ordered blocks of ~40 samples: χ² *P* = 1.3 × 10⁻³⁵)",
     "(C) Qin run accession number against outcome (AUC = 0.953; median bars; six run-ordered blocks of ~40 subjects: χ² *P* = 1.3 × 10⁻³⁵)"),
    # ---- A8 + B4 (Fig. 4D legend)
    ("(mean Spearman ρ = 0.47; sign concordance 57% for signed δ); red, the eight Qin nominal species.",
     "(mean Spearman ρ = 0.47 across the 20 per-split correlations; sign concordance 57% for signed δ); red, the eight Qin nominal species."),
    # ---- A5 (Fig. 6C legend)
    ("x, matched pairs injected with a coherent shift (of 4,000; 11 levels on a log2 axis, 20 draws per level)",
     "x, sites injected with a coherent shift (of 4,000; 11 levels on a log2 axis, 20 draws per level)"),
    # ---- A6 + B5 (Fig. 6D legend)
    ("Values for Qin nominal species are printed in the panel: 102545",
     "Values for the two Qin nominal species with a pooled *P* < 0.10 are printed in the panel: 102545"),
    # ---- A4 + B6 (Table S18 legend)
    ("(16 of the 18 Qin–Loomba and 59 of the 61 Loomba–EPoS species are testable in both cohorts; 100133 is testable in both but has <30 shared sites)",
     "(16 of the 18 Qin–Loomba and 59 of the 61 Loomba–EPoS panel species are testable in both cohorts; 100133 is testable in Loomba and EPoS but has <30 shared sites, so it is not in the Loomba–EPoS panel)"),
    # ---- B1 (Results + Methods)
    ("and eight run-ordered blocks give χ² *P* = 1.3 × 10⁻³⁵ (Fig. 4C).",
     "and six run-ordered blocks give χ² *P* = 1.3 × 10⁻³⁵ (Fig. 4C)."),
    ("in eight run-ordered blocks of ~40 subjects (χ² test of block × outcome)",
     "in six run-ordered blocks of ~40 subjects (χ² test of block × outcome)"),
    # ---- B3 (Fig. 2 legend: inset statement + exact values)
    ("(B) T_obs against the Bonferroni null threshold of T (q_bon); dashed line, T_obs = q_bon; points above the diagonal exceed the null boundary (species 102057).",
     "(B) T_obs against the Bonferroni null threshold of T (q_bon); dashed line, T_obs = q_bon; points above the diagonal exceed the null boundary (species 102057); inset, enlargement near the origin (species 102057: T_obs = 0.00774, q_bon = 0.00731)."),
]

OLD_FIG_DIRS = ['docs/revision_v4/figures/', 'docs/revision_v5/figures/']
NEW_FIG_DIR = 'docs/revision_v6/figures/'


def main():
    s = SRC.read_text(encoding='utf-8')
    for old, new in EDITS:
        c = s.count(old)
        if c != 1:
            raise SystemExit(f'count={c} for {old[:110]!r}')
        s = s.replace(old, new)
    n_img = 0
    for d in OLD_FIG_DIRS:
        n_img += s.count(d)
        s = s.replace(d, NEW_FIG_DIR)
    if n_img != 6 or s.count(NEW_FIG_DIR) != 6:
        raise SystemExit(f'figure path replacement count: {n_img}, now {s.count(NEW_FIG_DIR)}')
    for d in OLD_FIG_DIRS:
        if d in s:
            raise SystemExit(f'old image dir still present: {d}')
    DST.write_text(s, encoding='utf-8')
    print(f'wrote {DST} ({len(EDITS)} text replacements + {n_img} figure paths)')

    c = COVER.read_text(encoding='utf-8')
    old_date, new_date = '**Date**: 25 December 2026', '**Date**: 26 December 2026'
    if c.count(old_date) != 1:
        raise SystemExit(f'cover date count={c.count(old_date)}')
    c = c.replace(old_date, new_date)
    COVER.write_text(c, encoding='utf-8')
    print(f'wrote {COVER} (date 25 -> 26 December 2026)')


if __name__ == '__main__':
    main()
