#!/usr/bin/env python3
"""apply_v5_20261225.py — build the v5 manuscript markdown from the v4 source.

Two layers of text-only edits (no analysis, no numbers recomputed):

  (A) the edits made by Claude in
      ~/Desktop/M3A_manuscript_v5_mSystems_revised.docx (tracked changes,
      accepted view) — reconstructed verbatim on the markdown source;
  (B) the fixes to the remaining points from the v5 review (2026-12-25):
      B1  six quasi-complete-separation species paired with their odds ratios
      B2  Table S30 legend criterion made numeric (was "0 or >10^3")
      B3  Fig. S6 legend / figure label: drop "2.4 M variants"
      B4  European-American -> US; "both European cohorts" -> "both non-Qin"
      B5  Table S18 / shared-site counts: state the >=30-shared-site rule
      B6  F. prausnitzii: add P/q and add strain D to the depleted list
      B7  Methods: cite Table S2 for the 21-157/237 range
      B8  split the 806-word case-callability paragraph into 3 and the
          551-word Loomba paragraph into 2

Run from m3_snv/ with: python3 scripts/v5/apply_v5_20261225.py
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
DST = ROOT / 'docs/revision_v5/M3A_manuscript_v5_mSystems_20261225.md'

EDITS = [
    # ---------------------------------------------------------------- layer A
    # A1 Abstract: "passed Bonferroni and false-discovery control"
    ("(ID 102057), passed false-discovery control but did not replicate",
     "(ID 102057), passed Bonferroni and false-discovery control but did not replicate"),
    # A2 drop the duplicated upper-decile sentence
    ("In the upper five read-share deciles, however, the observed callable fraction was only 0.33–0.50 of the prediction, and inverting the same curve indicates",
     "Inverting the same curve indicates"),
    # A3 "with effects in both directions"
    ("53 after BH correction, in both directions, and inverse-variance meta-analysis gave OR 0.97 (95% CI 0.94–0.99); a cubic-spline model",
     "53 after BH correction, with effects in both directions, and inverse-variance meta-analysis gave OR 0.97 (95% CI 0.94–0.99); a cubic-spline model"),
    # A4 "about 6% of the log-odds shift ..." -> "equivalent to a 2-6% lower read share"
    ("it is about 6% of the log-odds shift produced by a tenfold abundance difference and does not change the abundance floor (Table S30).",
     "it is equivalent to a 2–6% lower read share (see below) and does not change the abundance floor (Table S30)."),
    # A5 delete the EPoS restatement sentence (values stay in the EPoS sentence above)
    (" The case term was similarly small and negative in EPoS (median OR 0.99; meta-analytic OR 0.973, 95% CI 0.950–0.996), as in Qin.",
     ""),
    # A6 commensal-depleted
    ("as expected for a *Faecalibacterium*-depleted cirrhosis microbiome",
     "as expected for a commensal-depleted cirrhosis microbiome"),
    # A7 delta80 definition (Methods)
    ("The permutation null of T was inverted into a detection boundary. A coherent shift of δ across sites is detected at this boundary in 80% of experiments at the Bonferroni α. This boundary equals δ80 = √(q₁₋α(T) − q₂₀(T)). δ50 and δ95 were defined against q50 and q05.",
     "The permutation null of T was inverted into a detection boundary. The boundary δ80 = √(q₁₋α(T) − q₂₀(T)) is the coherent shift of δ across sites that would be detected in 80% of experiments at the Bonferroni α. δ50 and δ95 were defined against q50 and q05."),
    # A8 severity paragraph wording
    ("**No severity gradient within Qin.** Among 123 cases, 123 had a valid Model for End-Stage Liver Disease (MELD) score",
     "**No severity gradient within Qin.** All 123 cases had a valid Model for End-Stage Liver Disease (MELD) score"),
    # A9 covariates were
    ("Covariate was mean species coverage plus age, sex and BMI in Qin",
     "Covariates were mean species coverage plus age, sex and BMI in Qin"),
    # A10 Poisson self-consistency: 42-144 -> 21-157 etc, and *P* -> *p*
    ("predicts 22% callable (51/237), the lower edge of the observed per-species median callable counts (42–144/237, i.e. 18–61%, median 26%;",
     "predicts 22% callable (51/237), within the lower part of the range of observed per-species median callable counts (21–157/237, i.e. 9–66%, median 28%; Table S2;"),
    ("bases; *P* species relative abundance; L genome length)",
     "bases; *p* species relative abundance; L genome length)"),
    # A11 Ethics citations
    ("previously published studies (10, 14, 15)",
     "previously published studies (10, 14–16)"),
    # ---------------------------------------------------------------- layer B
    # B1 six species with their own odds ratios (Results)
    ("(case OR 0, 9,709, 741, 237, or a spline OR of 1.07 × 10¹³; species 100441, 101334, 101987, 104194, 103958 and 104507), each carrying",
     "(case OR 9,709 for 101334, 741 for 101987 and 237 for 104194; numerically 0 for 100441, 103958 and 104507, with a spline OR of 1.07 × 10¹³ for 100441), each carrying"),
    # B2 Table S30 legend (replaces Claude's partially corrected list + wrong criterion)
    ("Odds ratios of 0 or >10³ (six species, including 100441, 101334, 101987, 103958 and 104507) arise from sparse-species quasi-complete separation;",
     "Extreme odds ratios (case OR 9,709 for 101334, 741 for 101987 and 237 for 104194; numerically 0 for 100441, 103958 and 104507, with a spline OR of 1.07 × 10¹³ for 100441) arise from sparse-species quasi-complete separation;"),
    # B3 Figure S6 legend: drop "2.4 M variants"
    ("GT-Pro pangenome catalog (881 species, 2.4 M variants) → Step 1",
     "GT-Pro pangenome catalog (881 gut species) → Step 1"),
    # B4 cohort labels
    ("The European-American cohort (14) comprises 86 samples",
     "The US cohort (14) comprises 86 samples"),
    ("Because Qin carries the opposite sign to both European cohorts,",
     "Because Qin carries the opposite sign to both non-Qin cohorts,"),
    # B5 shared-site panel: state the >=30-site rule in Results and in Table S18
    ("the median Spearman correlation across species was −0.08 (Qin–Loomba, 18 species), −0.03 (Qin–EPoS, 29) and 0.00 (Loomba–EPoS, 61); restricting to sites shared by all three cohorts gave −0.11, −0.02 and −0.02 (18 species; Table S18).",
     "the median Spearman correlation across species was −0.08 (Qin–Loomba), −0.03 (Qin–EPoS) and 0.00 (Loomba–EPoS) for the 18, 29 and 61 species with ≥30 shared eligible sites (Table S18); restricting to sites shared by all three cohorts gave −0.11, −0.02 and −0.02 (18 species)."),
    ("the lower block repeats the correlations on sites eligible in all three cohorts. The LD-thinned companion analysis",
     "the lower block repeats the correlations on sites eligible in all three cohorts. Species enter this site-level panel on ≥30 shared eligible sites, not on the species-level testability criteria of Table S2 (16 of the 18 Qin–Loomba and 59 of the 61 Loomba–EPoS species are testable in both cohorts; 100133 is testable in both but has <30 shared sites); restricted to species testable in both cohorts the median correlations are −0.08, −0.03 and 0.01. The LD-thinned companion analysis"),
    # B6 F. prausnitzii
    ("butyrate producers were depleted (*Faecalibacterium prausnitzii* A and C,",
     "butyrate producers were depleted (*Faecalibacterium prausnitzii* A, C and D,"),
    ("in Qin both *F. prausnitzii* A and B were nominal, so we do not contradict that observation.",
     "in Qin both *F. prausnitzii* A and B were nominal (*P* = 0.044 and 0.023; BH q = 0.17 and 0.11; Table S2), while A, C and D were depleted in abundance (q ≤ 0.0014; Table S5), so we do not contradict that observation."),
    # B8 paragraph splits (two splits in the case-callability paragraph, one in the Loomba paragraph)
    ("leaves the case summary unchanged. In EPoS the same model (170 samples;",
     "leaves the case summary unchanged.\n\nIn EPoS the same model (170 samples;"),
    ("(Table S31). On the abundance scale the residual equals a 2.2% lower read share",
     "(Table S31).\n\nOn the abundance scale the residual equals a 2.2% lower read share"),
    ("rather than single-locus signal. EPoS had 50 blocks",
     "rather than single-locus signal.\n\nEPoS had 50 blocks"),
    # B9 (2026-12-25 21:5x) cite Table S25 at the Loomba 3-block result sentence:
    # it was the only supplementary table never cited in the main text
    ("against 424.1 expected (Table S1; Fig. S1). The initial 15-block Loomba run",
     "against 424.1 expected (Table S1; Fig. S1; Table S25). The initial 15-block Loomba run"),
]

# ---------------------------------------------------------------- layer C (v5b, 2026-12-25)
# Panel-level citations: every labelled panel is cited in the narrative, in legend order
# A -> B -> C -> D. Fig. 1 panels B and C are physically swapped in the figure
# (make_figures_v4.py with M3_FIG1_SWAP=1) so that the narrative order (cohorts -> species
# attrition -> per-site callability -> Poisson) matches the panel order.
PANEL_EDITS = [
    # Fig. 1A at the cohort paragraph; 1B at species attrition; 1C at site callability
    ("of which 170 were genotyped (84 and 86; 7.4 Gb per sample).",
     "of which 170 were genotyped (84 and 86; 7.4 Gb per sample; Fig. 1A)."),
    ("Genotyping against the GT-Pro catalog (881 species; 17) left progressively fewer testable species.",
     "Genotyping against the GT-Pro catalog (881 species; 17) left progressively fewer testable species (Fig. 1B)."),
    ("for 102057 and 119 (96–144) for 102545.",
     "for 102057 and 119 (96–144) for 102545 (Fig. 1C)."),
    # Fig. 1 legend: swap the (B) and (C) panel descriptions
    ("(B) Distribution of the number of subjects in which a qualifying variant site was callable (≥3× coverage) in Qin (6.42 million sites; log scale; median 7 of 237, IQR 4–15, 95th percentile 44; vertical lines: median 7 and 24 = 10% of subjects). (C) Species attrition in Qin: 881 catalog species → 862 detected → 682 carried (≥3×) in ≥40 subjects → 305 breadth-balanced (≥20 carriers per group) → 32 blocks with ≥50 passing sites; the matched species-level design retained 31 (Qin), 69 (Loomba) and 203 (EPoS) species. ",
     "(B) Species attrition in Qin: 881 catalog species → 862 detected → 682 carried (≥3×) in ≥40 subjects → 305 breadth-balanced (≥20 carriers per group) → 32 blocks with ≥50 passing sites; the matched species-level design retained 31 (Qin), 69 (Loomba) and 203 (EPoS) species. (C) Distribution of the number of subjects in which a qualifying variant site was callable (≥3× coverage) in Qin (6.42 million sites; log scale; median 7 of 237, IQR 4–15, 95th percentile 44; vertical lines: median 7 and 24 = 10% of subjects). "),
    # Fig. 1 image now lives in docs/revision_v5/figures (v4 figure untouched)
    ("(docs/revision_v4/figures/fig1_callability.png)",
     "(docs/revision_v5/figures/fig1_callability.png)"),
    # Fig. 2: panels A and B at the Qin result sentences; C at the coverage-trend sentence
    ("binomial *P* = 1.1 × 10⁻⁴), and one passed Bonferroni correction (0.05/31 = 1.61 × 10⁻³) and BH-FDR: species 102057 (*Oscillibacter* sp., GCA_001916835.1), *P* = 0.0008, q = 0.025.",
     "binomial *P* = 1.1 × 10⁻⁴; Fig. 2A), and one passed Bonferroni correction (0.05/31 = 1.61 × 10⁻³) and BH-FDR: species 102057 (*Oscillibacter* sp., GCA_001916835.1), *P* = 0.0008, q = 0.025 (Fig. 2B)."),
    ("BH-FDR retained only 102057 (q = 0.025; next smallest 0.11).",
     "BH-FDR retained only 102057 (q = 0.025; next smallest 0.11). Permutation *P* showed no trend against species coverage (Spearman ρ = 0.08, *P* = 0.65; Fig. 2C)."),
    # Fig. 3: panels A and B inline with the two correlations shown
    ("(Qin–EPoS ρ = 0.26, n = 29; Qin–Loomba ρ = −0.30, n = 16; Loomba–EPoS ρ = −0.22, n = 60)",
     "(Qin–EPoS ρ = 0.26, n = 29, Fig. 3A; Qin–Loomba ρ = −0.30, n = 16, Fig. 3B; Loomba–EPoS ρ = −0.22, n = 60)"),
    # Fig. 5B at the three-bar EPoS batch sentence (Fig. 5A already cited in Results)
    ("12 of 135 (8.9%, +3.9 points; two-sided binomial *P* = 0.047).",
     "12 of 135 (8.9%, +3.9 points; two-sided binomial *P* = 0.047; Fig. 5B)."),
    # Fig. S3B at the Qin threshold-sensitivity sentence (S3A already cited)
    ("requiring ≥80 pairs retained 13 species and 2 nominal (0.023, 102545) with no Bonferroni hit.",
     "requiring ≥80 pairs retained 13 species and 2 nominal (0.023, 102545) with no Bonferroni hit (Fig. S3B)."),
    # Fig. S5A-C in the first-run incident paragraph (Methods)
    ("The run gave 49 blocks with carrier compositions as extreme as 28 cases : 1 control, GEMMA returning degenerate solutions (|beta| up to 2.3, se ≈ 0.03), and 15 sites at *P* = 9.6 × 10⁻⁸ to 2.2 × 10⁻²², all spurious and produced by selection rather than biology.",
     "The run gave 49 blocks with carrier compositions as extreme as 28 cases : 1 control (Fig. S5A) and genotyped n and case counts distinct from the 32 breadth-stratified blocks (Fig. S5B), GEMMA returning degenerate solutions (|beta| up to 2.3, se ≈ 0.03), and 15 sites at *P* = 9.6 × 10⁻⁸ to 2.2 × 10⁻²² (Fig. S5C), all spurious and produced by selection rather than biology."),
]


# layer C (2026-12-25 22:4x, post-review text-only): unify the shift term with
# the definition used throughout the text and report the 5-kb/10-kb thinning
# medians to the exact half-integer (Table S32: 116.5-175 and 87.5-132).
V5C_EDITS = [
    ("coherent, reference-aligned shift",
     "coherent, sign-consistent shift"),
    ("reduced the median site count per species to 116–175 and 88–132, respectively",
     "reduced the median site count per species to 116.5–175 and 87.5–132, respectively"),
]


def main():
    s = SRC.read_text(encoding='utf-8')
    for old, new in EDITS + PANEL_EDITS + V5C_EDITS:
        c = s.count(old)
        if c != 1:
            raise SystemExit(f'count={c} for {old[:100]!r}')
        s = s.replace(old, new)
    # tidy any double blank lines introduced by the deletion
    while '\n\n\n' in s:
        s = s.replace('\n\n\n', '\n\n')
    DST.write_text(s, encoding='utf-8')
    print(f'wrote {DST} ({len(EDITS)} + {len(PANEL_EDITS)} + {len(V5C_EDITS)} replacements)')


if __name__ == '__main__':
    main()
