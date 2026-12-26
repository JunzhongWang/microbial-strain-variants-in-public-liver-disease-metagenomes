#!/usr/bin/env python3
"""apply_covgate_text.py — insert coverage-gated sensitivity (Tables S26-S27),
tighten LD sentence, and add S26/S27 legends; add cover letter item 7."""
M = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
C = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4/Cover_Letter_v4_mSystems_20261224.md'

s = open(M, encoding='utf-8').read()

def rep(old, new, cnt=1):
    global s
    assert s.count(old) == cnt, (old[:70], s.count(old))
    s = s.replace(old, new)

RESULTS = (
    "**Coverage-threshold sensitivity.** Because a 3× call with a 0.2 alternate-dosage threshold can turn one "
    "error read in three into an apparent heterozygote, we repeated the species-level test with stricter "
    "coverage gates, restricting the baseline matched pairs to pairs in which both members had species mean "
    "coverage ≥5× or ≥10× (Table S26). At ≥5×, 31 species remained testable and 5 were nominal; at ≥10×, 26 "
    "were testable and 3 nominal (smallest p = 0.0034, 100041). No species reached Bonferroni significance at "
    "either gate, and species 102057 was no longer significant at ≥5× (8 pairs, p = 0.051) and was untestable "
    "at ≥10× (1 pair). A variant that re-matched pairs within the high-coverage pool left 22 (≥5×) and 4 "
    "(≥10×) species testable, with 4 and 1 nominal and no Bonferroni hit. As a single-species error-rate "
    "proxy, the fraction of intermediate-dosage calls (0.2 < dosage < 0.8) in species 102438 fell from 10.8% "
    "at species mean coverage <5× to 1.3% at ≥10×, whereas in 102057 it stayed at 16–18% (only five samples "
    "≥10×; Table S27). The candidate signal therefore does not survive a stricter coverage gate, consistent "
    "with the permissive 3× call setting a lower bound on genotyping quality.\n\n"
)

rep("ecies is retained.\n\n**Robustness layers.**",
    "ecies is retained.\n\n" + RESULTS + "**Robustness layers.**")

# Methods: append coverage-gate sentence to species-level paragraph
rep("Nominal species (permutation p < 0.05) were counted, and their excess over the 5% expectation was tested against the upper tail of the binomial distribution.\n\n### Matching-scheme sensitivity",
    "Nominal species (permutation p < 0.05) were counted, and their excess over the 5% expectation was tested against the upper tail of the binomial distribution.\n\n"
    "**Coverage-threshold sensitivity.** The same species-level test was repeated after restricting the baseline matched pairs to pairs whose two members both had species mean coverage ≥5× or ≥10×, and in a re-matched variant that rebuilt 1:1 pairs within the high-coverage pool (same caliper). As a genotype-error proxy, the fraction of intermediate-dosage calls (0.2 < dosage < 0.8) was tabulated by species-coverage bin (Tables S26 and S27).\n\n### Matching-scheme sensitivity")

# Limitations
rep("The alternate-dosage threshold of 0.2 at ≥3× depth is permissive, because one error read among three can change a call, and no orthogonal caller concordance was assessed.",
    "The alternate-dosage threshold of 0.2 at ≥3× depth is permissive, because one error read among three can change a call; under ≥5× or ≥10× species-coverage gates no species reached Bonferroni significance and 102057 was no longer significant (Table S26), so the single candidate depends on permissive 3× calls, and no orthogonal caller concordance was assessed.")

# LD precision
rep("in 102580 the eight sites were spread over five contigs (maximum |r| = 0.21);",
    "in 102580 the eight sites were spread over five contigs (maximum |r| = 0.34 across contigs and 0.21 within a contig);")

# Legends
rep("- **Table S25.** Breadth-stratified Loomba site-level LMM block summary (3 blocks): species, carriers, cases and controls, sites tested, minimum p, sites at p < 0.05 versus expected, median-based λ and trimmed λ.\n",
    "- **Table S25.** Breadth-stratified Loomba site-level LMM block summary (3 blocks): species, carriers, cases and controls, sites tested, minimum p, sites at p < 0.05 versus expected, median-based λ and trimmed λ.\n"
    "- **Table S26.** Coverage-threshold sensitivity of the Qin species-level permutation test (31 canonical species): baseline (all matched pairs) and restrictions to matched pairs whose two members both had species mean coverage ≥5× or ≥10×; pairs, high-coverage cases and controls, eligible and used sites, T, permutation p and testability. A re-matched variant that rebuilt 1:1 pairs within the high-coverage pool left 22 (≥5×) and 4 (≥10×) species testable (4 and 1 nominal, no Bonferroni hit; 102057 untestable).\n"
    "- **Table S27.** Intermediate-dosage (0.2 < dosage < 0.8) call fraction as a genotype-error proxy in species 102438 and 102057 by species mean-coverage bin (<5×, 5–10×, ≥10×): samples, called calls, intermediate calls and fraction.\n")

open(M, 'w', encoding='utf-8').write(s)
print('manuscript patched')

c = open(C, encoding='utf-8').read()
anchor = "so the distribution reflects block heterogeneity and the null behaviour of the small-sample binary-outcome Wald test rather than single-locus signal.\n"
assert c.count(anchor) == 1
item7 = (
    "\n7. **Stricter coverage gates.** Because a 3× call with a 0.2 alternate-dosage threshold can turn one error "
    "read in three into an apparent heterozygote, we repeated the species-level test restricting the baseline "
    "matched pairs to pairs in which both members had species mean coverage ≥5× or ≥10× (Table S26). At ≥5×, "
    "31 species remained testable and 5 were nominal; at ≥10×, 26 were testable and 3 nominal; no species "
    "reached Bonferroni significance at either gate, and species 102057 was no longer significant at ≥5× "
    "(8 pairs, p = 0.051) and untestable at ≥10× (1 pair). Re-matching within the high-coverage pool left 22 "
    "(≥5×) and 4 (≥10×) species testable, with no Bonferroni hit. As a single-species error-rate proxy, the "
    "intermediate-dosage (0.2 < dosage < 0.8) call fraction in 102438 fell from 10.8% at <5× to 1.3% at ≥10× "
    "coverage, whereas it stayed at 16–18% in 102057 (five samples ≥10×; Table S27).\n"
)
c = c.replace(anchor, anchor + item7)
open(C, 'w', encoding='utf-8').write(c)
print('cover letter patched')
