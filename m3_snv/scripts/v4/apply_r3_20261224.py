#!/usr/bin/env python3
"""apply_r3_20261224.py — apply the R3 (Google reviewer-3) text fixes that were
accepted: Abstract/Importance EPoS sync (<=250 words), EPoS dispersion and
HiSeq-subset explanation, q <= 0.011, S31 legend, British-spelling fix, and
Cover Letter synchronisation.  Pure text edits; no numbers in tables are
changed here.
"""
from pathlib import Path

D = Path('/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4')
MD = D / 'M3A_manuscript_v4_mSystems_20261224.md'
SN = D / 'Supplementary_Note_S1_v4.md'
CL = D / 'Cover_Letter_v4_mSystems_20261224.md'

MD_REPS = [
    # ---- Abstract: EPoS sync + compression to <=250 words
    ("a signed, coverage-weighted allele-frequency difference δ",
     "a coverage-weighted allele-frequency difference δ"),
    ("whereas case–control status at the same abundance shifted them only slightly (Qin, 553 species: median odds ratio 0.96; species-level meta-analysis 0.97, 95% CI 0.94–0.99), a residual inseparable from run-level structure.",
     "whereas case–control status at the same abundance shifted them only slightly in Qin (553 species; median odds ratio 0.96; meta-analysis 0.97, 95% CI 0.94–0.99) and EPoS (683 species; median 0.99; meta-analysis 0.973, 95% CI 0.950–0.996; spline 0.994), a residual inseparable from run-level structure in Qin."),
    ("In Qin, most sites were callable in few subjects and only a minority of species entered site-level testing.",
     "Most sites were callable in few subjects, and only a minority of species entered testing."),
    ("One Qin species, Oscillibacter sp. GCA_001916835.1 (ID 102057), passed false-discovery control but did not replicate in EPoS (*P* = 0.313) and was not supported by meta-analysis (*P* = 0.93).",
     "One Qin species, Oscillibacter sp. (ID 102057), passed false-discovery control but did not replicate in EPoS (*P* = 0.313) or meta-analysis (*P* = 0.93)."),
    ("95% bounds lay inside the corresponding boundary in 301 of 303",
     "95% bounds lay inside the boundary in 301 of 303"),

    # ---- Importance: EPoS sync
    ("whereas case–control status at the same abundance shifts them only slightly (Qin, median odds ratio 0.96) and cannot be separated from run-level structure.",
     "whereas case–control status at the same abundance shifts them only slightly (median odds ratio 0.96 in Qin and 0.99 in EPoS; meta-analytic OR 0.97 and 0.973; spline OR 0.994 in EPoS), a residual inseparable from run-level structure in Qin."),

    # ---- Results: EPoS dispersion + HiSeq subset explanation
    ("Excluding 12 species with |log OR| > 2 left the meta-analytic OR at 0.974 (0.952–0.997); restricting to the 155 HiSeq 2500 samples gave a median OR of 0.99 (IQR 0.83–1.19) and 100 of 683 species after BH (Table S31). The direction and small size of the case term thus replicate in an independent cohort.",
     "Excluding 12 species with |log OR| > 2 left the meta-analytic OR at 0.974 (0.952–0.997). Dispersion was comparable to Qin (median φ 110, IQR 19–376); seven species had φ > 10⁴, and excluding them left the meta-analytic OR at 0.973 (95% CI 0.950–0.996). Restricting to the 155 HiSeq 2500 samples (all 15 excluded NovaSeq 6000 samples were controls) gave a nearly unchanged median OR of 0.993 (IQR 0.83–1.19; all-sample 0.992) at slightly lower dispersion (median φ 102); 25 species gained and 14 lost BH significance relative to all samples, giving 99 of 682 species after BH, or 100 of 683 if one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero) is counted. The BH change therefore reflects precision reweighting rather than a larger case effect (Table S31). The direction and small size of the case term thus replicate in an independent cohort."),

    # ---- q threshold
    ("window-permutation q ≤ 0.01 at both windows",
     "window-permutation q ≤ 0.011 at both windows"),

    # ---- spelling
    ("the realised per-site coverage",
     "the realized per-site coverage"),

    # ---- Table S31 legend
    ("- **Table S31.** Case–status effect on callability at comparable abundance in EPoS (170 genotyped samples, 683 species with ≥50 eligible sites and reads in ≥30 samples): per species, eligible sites, samples, cases and controls, case odds ratio, *P* and BH q from the quasi-binomial model with log₁₀ read share and log₁₀ total assigned reads (sample-level dispersion), dispersion φ, and the case odds ratio, *P* and q from the cubic-spline variant.",
     "- **Table S31.** Case–status effect on callability at comparable abundance in EPoS (683 species with ≥50 eligible sites and reads in ≥30 samples): per species, eligible sites; for all 170 genotyped samples, samples, cases and controls, case odds ratio, *P* and BH q from the quasi-binomial model with log₁₀ read share and log₁₀ total assigned reads (sample-level dispersion), dispersion φ, odds ratio per tenfold read share and the case odds ratio, *P* and q from the cubic-spline variant; for the 155 HiSeq 2500 samples, samples, cases and controls, case odds ratio, *P*, BH q, dispersion φ and odds ratio per tenfold read share. In the HiSeq-only subset, species 100162 gave a numerically degenerate fit (OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero; OR per tenfold share not estimable) and was excluded from the HiSeq summary counts (99 of 682 after BH; median OR 0.993)."),
]

SN_REPS = [
    ("In EPoS the same quasi-binomial model (170 genotyped samples; 683 species with ≥50 eligible sites and reads in ≥30 samples) gave a median case OR of 0.99 (IQR 0.84–1.17); 137 of 683 species were nominal and 89 after BH, and inverse-variance meta-analysis gave OR 0.973 (95% CI 0.950–0.996; I² = 76%). The cubic-spline variant gave a median OR of 0.98 (IQR 0.87–1.14) and meta-analytic OR 0.994 (95% CI 0.979–1.010). Excluding 12 species with |log OR| > 2 left the meta-analytic OR at 0.974 (0.952–0.997; 84 after BH), and restricting to the 155 HiSeq 2500 samples (all 15 NovaSeq 6000 samples are controls) gave a median OR of 0.99 (IQR 0.83–1.19) and 100 of 683 species after BH (Table S31). The small negative case term thus replicates in direction and size in an independent cohort.",
     "In EPoS the same quasi-binomial model (170 genotyped samples; 683 species with ≥50 eligible sites and reads in ≥30 samples) gave a median case OR of 0.99 (IQR 0.84–1.17); 137 of 683 species were nominal and 89 after BH, and inverse-variance meta-analysis gave OR 0.973 (95% CI 0.950–0.996; I² = 76%). Dispersion was comparable to Qin (median φ 110, IQR 19–376); seven species had φ > 10⁴, and excluding them left the meta-analytic OR at 0.973 (95% CI 0.950–0.996). The cubic-spline variant gave a median OR of 0.98 (IQR 0.87–1.14) and meta-analytic OR 0.994 (95% CI 0.979–1.010). Excluding 12 species with |log OR| > 2 left the meta-analytic OR at 0.974 (0.952–0.997; 84 after BH). Restricting to the 155 HiSeq 2500 samples (all 15 NovaSeq 6000 samples are controls) gave a nearly unchanged median OR of 0.993 (IQR 0.83–1.19; all-sample 0.992) at slightly lower dispersion (median φ 102); 25 species gained and 14 lost BH significance relative to all samples, giving 99 of 682 species after BH, or 100 of 683 if one numerically degenerate fit (100162: OR 9.4 × 10⁻¹⁴, φ 6.1 × 10⁸, *P* and q numerically zero; OR per tenfold share not estimable) is counted (Table S31). The BH change therefore reflects precision reweighting rather than a larger case effect. The small negative case term thus replicates in direction and size in an independent cohort."),
    ("q ≤ 0.01", "q ≤ 0.011"),
]

CL_REPS = [
    ("the realised per-site coverage", "the realized per-site coverage"),
    ("window-permutation q ≤ 0.01", "window-permutation q ≤ 0.011"),
    ("and 100 of 683 species after BH on the 155 HiSeq 2500 samples (Table S31).",
     "and a nearly unchanged median OR of 0.993 (IQR 0.83–1.19) at slightly lower dispersion (median φ 102), with 99 of 682 species after BH on the 155 HiSeq 2500 samples (100 of 683 including one numerically degenerate fit; Table S31 now reports all-sample and HiSeq-2500 columns, OR per tenfold read share and the EPoS dispersion summary, median φ 110, IQR 19–376)."),
]


def apply(path, reps, allow_multi=False):
    s = path.read_text(encoding='utf-8')
    for old, new in reps:
        n = s.count(old)
        if allow_multi:
            if n == 0:
                raise SystemExit(f'count=0 for: {old[:90]!r}')
        elif n != 1:
            raise SystemExit(f'count={n} for: {old[:90]!r}')
        if old == new:
            raise SystemExit('identical old/new')
        s = s.replace(old, new)
    path.write_text(s, encoding='utf-8')


def main():
    s0 = MD.read_text(encoding='utf-8')
    if 'median odds ratio 0.96; meta-analysis 0.97, 95% CI 0.94–0.99) and EPoS' in s0:
        raise SystemExit('already applied')
    apply(MD, MD_REPS)
    apply(SN, SN_REPS, allow_multi=True)
    apply(CL, CL_REPS)

    lines = MD.read_text(encoding='utf-8').split('\n')
    na = len(lines[20].replace('*', '').split())
    ni = len(lines[23].replace('*', '').split())
    print('Abstract words:', na, '| Importance words:', ni)
    assert lines[20].startswith('Strain-level variants'), lines[20][:60]
    assert lines[23].startswith('Public stool metagenomes'), lines[23][:60]
    cl = CL.read_text(encoding='utf-8')
    old = 'The revised Abstract is 244 words and the Importance is 121 words.'
    new = f'The revised Abstract is {na} words and the Importance is {ni} words.'
    if old not in cl:
        raise SystemExit('cover-letter word-count sentence not found')
    CL.write_text(cl.replace(old, new), encoding='utf-8')
    print('updated Cover Letter word counts:', old, '->', new)


if __name__ == '__main__':
    main()
