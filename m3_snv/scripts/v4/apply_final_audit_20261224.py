# Final self-audit round (2026-12-24): P1 + P2 text edits only.
# No numeric results, figures, or supplementary tables are changed.
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
MD = ROOT / 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
CL = ROOT / 'docs/revision_v4/Cover_Letter_v4_mSystems_20261224.md'

REPS = [
    # ---- P1-1: "303 species" -> "303 species-cohort tests (214 distinct species)" ----
    # Abstract
    ("No site passed Bonferroni correction across the three cohorts, and the nominal species-level excess seen in Qin (8 of 31) did not replicate.",
     "No site passed Bonferroni correction in any cohort, and the nominal species-level excess seen in Qin (8 of 31) did not replicate."),
    ("Across 303 species the 80%-power boundary δ80 for a coherent, reference-aligned shift ranged from 0.032 to 0.416 (median 0.10); 95% bounds lay inside each species' own boundary in 301 of 303, and no credible interval excluded zero after shrinkage.",
     "Across 303 species–cohort tests (214 distinct species), the 80%-power boundary δ80 for a coherent, reference-aligned shift ranged from 0.032 to 0.416 (median 0.10); 95% bounds lay inside the corresponding boundary in 301 of 303, and no credible interval excluded zero after shrinkage."),
    # Table S2 note
    ("upper 95% bounds of |δ| lay below the species' own δ80 in 301/303 species;",
     "upper 95% bounds of |δ| lay below the species' own δ80 in 301/303 species–cohort tests;"),
    # Results: Monte Carlo calibration paragraph
    ("Across the 303 species the Monte Carlo boundary had median 1.032× the analytic value (IQR 1.016–1.067), reaching 1.26× (species 101294), and at the analytic δ80 the rejection rate fell below 0.55 in 50 species (16.5%; minimum 0.47).",
     "Across the 303 species–cohort tests (214 distinct species: 31 Qin, 69 Loomba, 203 EPoS) the Monte Carlo boundary had median 1.032× the analytic value (IQR 1.016–1.067), reaching 1.26× (species 101294), and at the analytic δ80 the rejection rate fell below 0.55 in 50 of 303 tests (16.5%; minimum 0.47)."),
    ("Across the 303 canonical species, δ80 ranged 0.032–0.416 (median 0.10)",
     "Across the 303 species–cohort tests, δ80 ranged 0.032–0.416 (median 0.10)"),
    # Shrinkage paragraph
    ("No species' 95% credible interval excluded zero (0 of 303).",
     "No test's 95% credible interval excluded zero (0 of 303)."),
    # Equivalence-bounds paragraph
    ("lay below δ80 in 301 of 303 canonical species (31/31 Qin, 68/69 Loomba, 202/203 EPoS;",
     "lay below δ80 in 301 of 303 species–cohort tests (31/31 Qin, 68/69 Loomba, 202/203 EPoS;"),
    ("the upper bound lay inside δ80 in all 303 species.",
     "the upper bound lay inside δ80 in all 303 tests."),
    ("incompatible with these data in 301 of 303 species.",
     "incompatible with these data in 301 of 303 tests."),
    # Figure/table legends
    ("points below the diagonal lie inside the boundary (301/303 species).",
     "points below the diagonal lie inside the boundary (301/303 species–cohort tests)."),
    ("0.032–0.416 across the 303 species; 0.072–0.154 for the calibration species 102438",
     "0.032–0.416 across the 303 species–cohort tests; 0.072–0.154 for the calibration species 102438"),
    ("for all 303 canonical species are in the archived Table S13 TSV.",
     "for all 303 species–cohort tests are in the archived Table S13 TSV."),

    # ---- P1-2: restore disclosures lost in the Limitations compression ----
    ("Beyond these, the read-share proxy rests on a single profiler, the fixed-λ Poisson model leaves about half the variance unexplained (R² = 0.52), δ80 is mildly optimistic (Monte Carlo boundary up to 1.26× analytic; rejection at the analytic boundary about 0.67 rather than 0.80; power below 0.55 in 50 of 303 species, 16.5%), meta-analytic I² rests on k = 2 for most species, top-site annotations are computational, and the planning curve was calibrated in one abundant species per cohort.",
     "Beyond these, no orthogonal variant caller was compared, the read-share proxy rests on a single profiler, age, sex and BMI were available only in Qin, the fixed-λ Poisson model leaves about half the variance unexplained (R² = 0.52) and is overdispersed in the low-abundance tail, δ80 is mildly optimistic (Monte Carlo boundary up to 1.26× analytic; rejection at the analytic boundary about 0.67 rather than 0.80; power below 0.55 in 50 of 303 species–cohort tests, 16.5%), meta-analytic I² rests on k = 2 for most species, top-site annotations are computational, and the planning curve was calibrated in and extrapolated from one abundant species per cohort."),

    # ---- P1-3: "passed replication" vs 101378 nominal in both cohorts ----
    ("Within that boundary no variant or species passed replication,",
     "Within that boundary no variant or species passed multiplicity-controlled replication,"),

    # ---- P1-4: Importance final sentence grammar ----
    ("A Poisson lower bound, D_eff ≈ 4.3·L/p, gives the depth for 80% callable samples and a short reporting checklist.",
     "A Poisson lower bound, D_eff ≈ 4.3·L/p, gives the depth for 80% callable samples. We also provide a short reporting checklist."),

    # ---- P1-5: Methods weight definition (T uses harmonic mean, as in code and delta) ----
    ("T = Σ w·(p_case − p_ctrl)²/Σ w with w = per-group genotyped counts;",
     "T = Σ w·(p_case − p_ctrl)²/Σ w with w = 2·n_case·n_ctrl/(n_case + n_ctrl), the harmonic mean of per-group genotyped counts;"),

    # ---- P2-1: "Four controls" topic sentence ----
    ("Four controls assessed whether technical artifacts could explain the Qin enrichment.",
     "Four controls probed detectability and technical artifacts behind the Qin enrichment."),

    # ---- P2-2: uncorrelated -> no detectable rank concordance ----
    ("Across shared species the permutation *P* values were uncorrelated (Qin–EPoS ρ = 0.26, n = 29; Qin–Loomba ρ = −0.30, n = 16; Loomba–EPoS ρ = −0.22, n = 60)",
     "Across shared species the permutation *P* values showed no detectable rank concordance (Qin–EPoS ρ = 0.26, n = 29; Qin–Loomba ρ = −0.30, n = 16; Loomba–EPoS ρ = −0.22, n = 60)"),
    ("Cross-cohort permutation *P* values showed no rank concordance, consistent with",
     "Cross-cohort permutation *P* values showed no detectable rank concordance, consistent with"),
    ("a nominal excess appeared in two cohorts without cross-cohort rank concordance",
     "a nominal excess appeared in two cohorts without detectable cross-cohort rank concordance"),

    # ---- P2-3: EPoS residual excess wording ----
    ("so residual run-block structure accounts for a substantial share of the EPoS excess (Table S4).",
     "so residual run-block structure accounts for a substantial share of, but does not eliminate, the EPoS excess (Table S4)."),

    # ---- P2-4: citation attribution for (8, 9, 24, 25) ----
    ("a planning problem that public-data reanalyses have so far treated implicitly (8, 9, 24, 25)",
     "a planning problem that earlier work on public-data depth and cross-cohort portability has so far treated implicitly (8, 9, 24, 25)"),

    # ---- P2-5: "fails a >=5x gate" -> loses significance ----
    ("it fails a ≥5× species-coverage gate (8 pairs, *P* = 0.051; untestable at ≥10×; δ80 ≈ 0.19 at 8 pairs)",
     "it loses significance at a ≥5× species-coverage gate (8 pairs, *P* = 0.051; untestable at ≥10×; δ80 ≈ 0.19 at 8 pairs)"),

    # ---- P2-6: 220,281 cohort-wise scans ----
    ("Across 220,281 tested sites no single variant passed Bonferroni correction;",
     "Across the three cohort-wise scans (220,281 sites) no single variant passed Bonferroni correction;"),

    # ---- P2-7: soften "that rule" ----
    ("Our contribution is that rule and its calibration.",
     "Our contribution is an explicit statement of that rule and its empirical calibration."),
]

CL_REPS = [
    ("in 301 of 303 species (exceptions: Loomba 100133 and EPoS 100027",
     "in 301 of 303 species–cohort tests (exceptions: Loomba 100133 and EPoS 100027"),
]

def apply(path, reps):
    s = path.read_text(encoding='utf-8')
    for old, new in reps:
        n = s.count(old)
        if n != 1:
            raise SystemExit(f'count={n} for: {old[:90]!r}')
        if old == new:
            raise SystemExit('identical old/new')
        s = s.replace(old, new)
    path.write_text(s, encoding='utf-8')

def wc_split(text):
    t = re.sub(r'\*', '', text)
    return len(t.split())

if __name__ == '__main__':
    # idempotence guard: if any new string already present, abort
    s0 = MD.read_text(encoding='utf-8')
    if 'species–cohort tests (214 distinct species: 31 Qin, 69 Loomba, 203 EPoS)' in s0:
        raise SystemExit('already applied')
    apply(MD, REPS)
    apply(CL, CL_REPS)

    s = MD.read_text(encoding='utf-8')
    lines = s.split('\n')
    abstract = lines[20]
    importance = lines[23]
    na = wc_split(abstract)
    ni = wc_split(importance)
    print('Abstract words (whitespace):', na)
    print('Importance words (whitespace):', ni)
    cl = CL.read_text(encoding='utf-8')
    old_count = 'The revised Abstract is 242 words and the Importance is 119 words.'
    new_count = f'The revised Abstract is {na} words and the Importance is {ni} words.'
    if old_count not in cl:
        raise SystemExit('cover-letter word-count sentence not found')
    cl = cl.replace(old_count, new_count)
    CL.write_text(cl, encoding='utf-8')
    print('Cover letter updated:', old_count, '->', new_count)
