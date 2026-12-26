#!/usr/bin/env python3
"""apply_selfreview_20261224.py — fix the four self-review seams introduced by the
R3 pass: (1) BH gained/lost arithmetic closure, (2) cohort qualification of the
tenfold read-share odds (~45-fold Qin, ~34-fold EPoS), (3) 103990 wording
(large spline OR, smallest P = 103813 with q = 0.050, <=0.061% share),
(4) 'replicate' wording for the small negative case term.  Text-only edits.
"""
from pathlib import Path

D = Path('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4')
MD = D / 'M3A_manuscript_v4_mSystems_20261224.md'
SN = D / 'Supplementary_Note_S1_v4.md'
CL = D / 'Cover_Letter_v4_mSystems_20261224.md'

MD_REPS = [
    # 2. Abstract: qualify 45-fold
    ("raised calling odds about 45-fold, whereas case–control status",
     "raised calling odds 45-fold in Qin and 34-fold in EPoS, whereas case–control status"),
    # trims to keep Abstract <= 250
    ("Most sites were callable in few subjects, and only a minority of species entered testing.",
     "Most sites were callable in few subjects, and few species entered testing."),
    ("excluding a coherent shift of δ = 0.05 would require 160–241 matched pairs",
     "excluding a shift of δ = 0.05 would require 160–241 matched pairs"),
    # 2. Importance: qualify 45-fold
    ("a tenfold read-share difference changes calling odds about 45-fold, whereas",
     "a tenfold read-share difference changes calling odds 45-fold in Qin and 34-fold in EPoS, whereas"),
    # 2. EPoS Results: give the 34-fold value a source in text
    ("a cubic spline for read share gave a median OR of 0.98 (IQR 0.87–1.14) and meta-analytic OR 0.994 (95% CI 0.979–1.010).",
     "a cubic spline for read share gave a median OR of 0.98 (IQR 0.87–1.14) and meta-analytic OR 0.994 (95% CI 0.979–1.010). A tenfold read-share difference multiplied calling odds by a median 34-fold (IQR 17–69; Table S31)."),
    # 1 + 4. HiSeq BH arithmetic and 'replicate' sentence
    ("Restricting to the 155 HiSeq 2500 samples (all 15 excluded NovaSeq 6000 samples were controls) gave a nearly unchanged median OR of 0.993 (IQR 0.83–1.19; all-sample 0.992) at slightly lower dispersion (median φ 102); 25 species gained and 14 lost BH significance relative to all samples, giving 99 of 682 species after BH, or 100 of 683 if one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero) is counted. The BH change therefore reflects precision reweighting rather than a larger case effect (Table S31). The direction and small size of the case term thus replicate in an independent cohort.",
     "Restricting to the 155 HiSeq 2500 samples (all 15 excluded NovaSeq 6000 samples were controls) gave a nearly unchanged median OR of 0.993 (IQR 0.83–1.19; all-sample 0.992) at slightly lower dispersion (median φ 102); against the all-sample BH set, 25 species gained and 14 lost BH significance, or 24 gained and 14 lost after excluding one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero), giving 99 of 682 species after BH (100 of 683 if the degenerate fit is counted). The BH change therefore reflects precision reweighting rather than a larger case effect (Table S31). The case term was similarly small and negative in EPoS (median OR 0.99; meta-analytic OR 0.973, 95% CI 0.950–0.996), as in Qin."),
    # 3. 103990 wording
    ("Among the seven φ > 10⁴ species, 103990 had the only strong spline effect (OR 6.9, *P* = 9.7 × 10⁻⁵³; the other six *P* ≥ 0.009), which was robust to depth (excluding the top depth decile: OR 7.2, *P* = 2.1 × 10⁻⁴⁶) but driven by three read-share outliers (1.1–1.5% vs ≤0.06% for all others; two cases, one control; excluding them: linear φ 2.6, spline OR 0.79, *P* = 0.15), and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999).",
     "Among the seven φ > 10⁴ species, 103990 had the only large spline odds ratio (OR 6.9, *P* = 9.7 × 10⁻⁵³); the other six had *P* ≥ 0.009 (smallest for 103813: spline OR 0.52, q = 0.050). This exploratory single-species effect was robust to depth (excluding the top depth decile: OR 7.2, *P* = 2.1 × 10⁻⁴⁶) but driven by three read-share outliers (1.1–1.5% vs ≤0.061% for all others; two cases, one control; excluding them: linear φ 2.6, spline OR 0.79, *P* = 0.15), and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999)."),
    # 4. Discussion and Limitations wording
    ("that replicates in EPoS and cannot be separated from run-level structure",
     "that was also present in EPoS and cannot be separated from run-level structure"),
    ("which replicates in EPoS (0.973, 95% CI 0.950–0.996)",
     "which was also present in EPoS (0.973, 95% CI 0.950–0.996)"),
    # 3. Table S31 legend
    ("Of the seven φ > 10⁴ species, 103990 had the only strong spline term (spline φ 5.6, *P* = 9.7 × 10⁻⁵³; the other six *P* ≥ 0.009); its effect was carried by three read-share outliers (Note S1).",
     "Of the seven φ > 10⁴ species, 103990 had the only large spline odds ratio (spline φ 5.6, OR 6.9, *P* = 9.7 × 10⁻⁵³; the other six *P* ≥ 0.009, 103813 OR 0.52, q = 0.050); its effect was carried by three read-share outliers (Note S1)."),
]

SN_REPS = [
    ("25 species gained and 14 lost BH significance relative to all samples, giving 99 of 682 species after BH, or 100 of 683 if one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero; OR per tenfold share not estimable) is counted (Table S31).",
     "against the all-sample BH set, 25 species gained and 14 lost BH significance, or 24 gained and 14 lost after excluding one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero; OR per tenfold share not estimable), giving 99 of 682 species after BH (100 of 683 if the degenerate fit is counted; Table S31)."),
    ("Among the seven φ > 10⁴ species, 103990 had the only strong spline effect (OR 6.9, *P* = 9.7 × 10⁻⁵³; the other six *P* ≥ 0.009), which was robust to depth (excluding the top depth decile: OR 7.2, *P* = 2.1 × 10⁻⁴⁶) but driven by three read-share outliers (1.1–1.5% vs ≤0.06% for all others; two cases, one control; excluding them: linear φ 2.6, spline OR 0.79, *P* = 0.15), and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999). The small negative case term thus replicates in direction and size in an independent cohort.",
     "Among the seven φ > 10⁴ species, 103990 had the only large spline odds ratio (OR 6.9, *P* = 9.7 × 10⁻⁵³); the other six had *P* ≥ 0.009 (smallest for 103813: spline OR 0.52, q = 0.050). This exploratory single-species effect was robust to depth (excluding the top depth decile: OR 7.2, *P* = 2.1 × 10⁻⁴⁶) but driven by three read-share outliers (1.1–1.5% vs ≤0.061% for all others; two cases, one control; excluding them: linear φ 2.6, spline OR 0.79, *P* = 0.15), and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999). The case term was similarly small and negative in both cohorts (median OR 0.96 in Qin, 0.99 in EPoS)."),
]

CL_REPS = [
    ("The same model in EPoS (170 samples, 683 species) replicated the small negative case term:",
     "The same model in EPoS (170 samples, 683 species) gave a similarly small negative case term:"),
]


def apply(path, reps, allow_multi=False):
    s = path.read_text(encoding='utf-8')
    bak = path.with_name(path.name + '.bak_selfreview_20261224')
    if not bak.exists():
        bak.write_text(s, encoding='utf-8')
    for old, new in reps:
        c = s.count(old)
        if c != 1 and not (allow_multi and c > 1):
            raise SystemExit(f'count={c} for: {old[:70]!r} in {path.name}')
        s = s.replace(old, new)
    path.write_text(s, encoding='utf-8')
    print('updated', path.name, len(reps), 'reps')


def main():
    apply(MD, MD_REPS)
    apply(SN, SN_REPS)
    apply(CL, CL_REPS)
    lines = MD.read_text(encoding='utf-8').split('\n')
    na = len(lines[20].replace('*', '').split())
    ni = len(lines[23].replace('*', '').split())
    print('Abstract words:', na, '| Importance words:', ni)
    assert lines[20].startswith('Strain-level variants')
    assert lines[23].startswith('Public stool metagenomes')
    assert na <= 250
    cl = CL.read_text(encoding='utf-8')
    old = 'The revised Abstract is 249 words and the Importance is 137 words.'
    new = f'The revised Abstract is {na} words and the Importance is {ni} words.'
    if old not in cl:
        raise SystemExit('cover-letter word-count sentence not found')
    CL.write_text(cl.replace(old, new), encoding='utf-8')
    print('word-count sentence:', old, '->', new)


if __name__ == '__main__':
    main()
