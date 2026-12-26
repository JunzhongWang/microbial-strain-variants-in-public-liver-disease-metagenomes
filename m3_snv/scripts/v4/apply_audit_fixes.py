#!/usr/bin/env python3
"""apply_audit_fixes.py — post-review audit fixes (2026-12-24 evening).

1. Fix Figure S6 script stale numbers (302/303 -> 301/303; 200x -> 2,000-resample;
   Qin 8 gates -> 7 gates).
2. Manuscript text fixes:
   - direct case-callability test replaces the untested "abundance rather than disease" claim
     (Abstract, Importance, Introduction, Results paragraph, Methods subsection, Limitations)
   - 102057 coverage-gate result written back into the candidate paragraph and Discussion
   - coverage-gate "lower bound" -> "upper bound"; add delta80 power note (8 pairs)
   - LD 44 bp -> 27 bp
   - 18,026 eligible and 12,831 testable denominators defined
   - 308 runs defined (Methods)
   - Fig S6 caption block order labelled by cohort
   - Fig 6C citation aligned (Table S29)
   - batch-inflation direction sentence in Limitations
   - scope sentence in Abstract
   - Table S29/S30 legends added
"""
import re

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MD = f'{ROOT}/docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
FIG = f'{ROOT}/scripts/v4/make_figS6_workflow_v4.py'

def sub(path, pairs, must=True):
    s = open(path, encoding='utf-8').read()
    for old, new in pairs:
        if old not in s:
            print('MISSING:', old[:90])
            if must:
                raise SystemExit('missing target; abort')
        if s.count(old) > 1:
            print('WARN multiple matches:', s.count(old), old[:70])
        s = s.replace(old, new)
    open(path, 'w', encoding='utf-8').write(s)
    print('updated', path)

# ---------------- 1. Figure S6 script ----------------
sub(FIG, [
    ("'with 200x pair-bootstrap SE.'", "'with 2,000-resample pair-bootstrap SE.'"),
    ("'- threshold sensitivity (EPoS 7 gates; Qin 8 gates)'",
     "'- threshold sensitivity (EPoS 7 gates; Qin 7 gates)'"),
    ("'95% CI inside own delta80 for 302/303 species.'",
     "'95% CI inside own delta80 for 301/303 species.'"),
])

# ---------------- 2. Manuscript ----------------
md = open(MD, encoding='utf-8').read()

# --- Abstract
old_ab = ("Callability tracked abundance rather than disease: in Qin, most qualifying sites were "
          "callable in only a handful of subjects, and only a minority of species entered site-level testing.")
new_ab = ("Callability was dominated by abundance: a tenfold difference in a species' read share raised "
          "the odds that a site was called about 45-fold, and case\u2013control status at the same abundance "
          "shifted them only slightly (median odds ratio 0.96, interquartile range 0.78\u20131.17). In Qin, "
          "most qualifying sites were callable in only a handful of subjects, and only a minority of species "
          "entered site-level testing.")
assert md.count(old_ab) == 1
md = md.replace(old_ab, new_ab)

old_last = "At these depths, detectability limits strain-level inference in public liver disease metagenomes."
new_last = "In three public cohorts sequenced at 4.8\u20137.4 Gb, detectability limits strain-level inference from such metagenomes."
assert md.count(old_last) == 1
md = md.replace(old_last, new_last)

# --- Importance (replace whole line)
old_imp = ("Public stool metagenomes from patients with liver disease are usually sequenced at 4 to 8 Gb per "
           "sample, well below the depth that strain-level association studies assume. Using three cohorts and a "
           "simple coverage model, we show that callability is governed by species abundance rather than disease "
           "status. Most variant sites are callable in only a few samples, and many species therefore cannot be "
           "tested even in a large cohort. Per-site mixed models and abundance-matched species tests find no "
           "reproducibly shared signal; nominal excesses recur in each cohort but do not agree on species, and the "
           "one cohort-specific species that passes multiplicity correction does not replicate. A Poisson planning "
           "rule for effective depth, D_eff \u2248 4.3\u00b7L/p, gives the depth required for \u22653\u00d7 coverage "
           "in 80% of samples, together with a short reporting checklist for strain-level claims.")
new_imp = ("Public stool metagenomes from patients with liver disease are usually sequenced at 4 to 8 Gb per "
           "sample, well below the depth that strain-level association studies assume. We show that callability "
           "is governed mainly by species abundance: a tenfold read-share difference changes calling odds about "
           "45-fold, whereas disease status at the same abundance shifts them only slightly (median odds ratio "
           "0.96). Most variant sites are callable in only a few samples, and many species cannot be tested even "
           "in a large cohort. Per-site mixed models and abundance-matched species tests find no reproducibly "
           "shared signal. A Poisson planning rule, D_eff \u2248 4.3\u00b7L/p, gives the depth needed for 80% "
           "callable samples, with a short reporting checklist.")
assert md.count(old_imp) == 1
md = md.replace(old_imp, new_imp)

# --- Introduction
old_intro = "We quantify the callable fraction empirically and show that it tracks abundance rather than disease status."
new_intro = "We quantify the callable fraction empirically and show that it tracks abundance, with disease status adding only a small further shift."
assert md.count(old_intro) == 1
md = md.replace(old_intro, new_intro)

# --- Results: new paragraph after the Poisson/read-share paragraph
anchor = "For a species with effective host-filtered depth D_eff"
i = md.find(anchor)
assert i > 0
j = md.find("\n", i)
assert j > 0
new_para = ("\n\n**Case\u2013control status adds little callability beyond abundance.** We then asked directly whether "
            "disease status changes the probability that a site is called at comparable abundance. For each of the "
            "553 Qin species with \u226550 eligible sites and reads in \u226530 subjects, the per-sample callable "
            "fraction (sites called over eligible sites) was fitted as a quasi-binomial with case status, "
            "log\u2081\u2080 read share and log\u2081\u2080 total GT-Pro-assigned reads as covariates and dispersion "
            "estimated at the sample level (Materials and Methods). Abundance dominated: a tenfold change in read "
            "share multiplied the odds that a site was called by a median 45-fold (IQR 20\u201382). Conditional on "
            "it, case status shifted the odds by a median OR of 0.96 (IQR 0.78\u20131.17); 97 of 553 species were "
            "nominal at p < 0.05 and 53 after BH correction, in both directions, and inverse-variance meta-analysis "
            "gave OR 0.97 (95% CI 0.94\u20130.99); a cubic-spline model for read share gave a median OR of 0.95 "
            "(IQR 0.73\u20131.10). In the 32 testable block species the residual was slightly larger (median OR 0.92; "
            "meta-analysis 0.89, 95% CI 0.86\u20130.93; spline 0.93, 0.91\u20130.96). Because Qin sample identifiers "
            "and run accessions encode outcome almost perfectly and no library metadata exist, this case term cannot "
            "be separated from run-level technical structure; it is about 6% of the log-odds shift produced by a "
            "tenfold abundance difference and does not change the abundance floor (Table S30).")
md = md[:j] + new_para + md[j:]

# --- Methods: new subsection before "### Software"
sw = "\n### Software\n"
assert md.count(sw) == 1
new_sub = ("\n### Case\u2013callability test\n\n"
           "For each of the 553 Qin species with \u226550 eligible sites (prevalence \u22650.10 and minor-allele "
           "frequency \u22650.05 among the 237 primary runs) and reads in \u226530 subjects, the callable fraction of "
           "sample i was y_is = k_is/n_s, where k_is counts eligible sites with a non-NA dosage call and n_s is the "
           "number of eligible sites of the species. Per species we fitted a quasi-binomial model logit(y_is) = "
           "\u03b2\u2080 + \u03b2\u2081\u00b7case_i + \u03b2\u2082\u00b7log\u2081\u2080 s_is + \u03b2\u2083\u00b7log\u2081\u2080 T_i, "
           "with s_is the species read share and T_i the total GT-Pro-assigned reads of the sample; binomial variance "
           "weights are n_s, and overdispersion \u03c6 = X\u00b2/(n_obs \u2212 4) is estimated at the sample level, so "
           "that the 237 samples and not the sites set the precision. A spline variant replaced log\u2081\u2080 s_is "
           "with a 3-df cubic spline. Per-species case odds ratios exp \u03b2\u2081 were summarised and combined across "
           "species by DerSimonian\u2013Laird random-effects meta-analysis (Table S30).\n")
md = md.replace(sw, new_sub + sw)

# --- coverage-threshold paragraph ending
old_cov = ("The candidate signal therefore does not survive a stricter coverage gate, consistent with the permissive "
           "3\u00d7 call setting a lower bound on genotyping quality.")
new_cov = ("The candidate signal therefore does not survive a stricter coverage gate, so the permissive 3\u00d7 call "
           "sets only an upper bound on genotyping quality (a floor on genotyping error). At 8 pairs, however, the "
           "\u22655\u00d7 design has little power: with \u03b480 \u221d 1/\u221aP, the boundary for 102057 rises from "
           "0.063 at 75 pairs to about 0.19, so the stricter gate fails to confirm the locus rather than refuting it.")
assert md.count(old_cov) == 1
md = md.replace(old_cov, new_cov)

# --- 102057 summary paragraph
old_102 = ("It remained significant after multiplicity correction in Qin and in all four robustness layers. "
           "It did not replicate in EPoS (p = 0.313) and was not supported by the meta-analysis (p = 0.93).")
new_102 = ("It remained significant after multiplicity correction in Qin and in all four robustness layers, but not "
           "under the stricter species-coverage gates (\u22655\u00d7: 8 pairs, p = 0.051; \u226510\u00d7: 1 pair, "
           "untestable; Table S26), where the loss of pairs also reduces power (\u03b480 rises from 0.063 to about "
           "0.19). It did not replicate in EPoS (p = 0.313) and was not supported by the meta-analysis (p = 0.93).")
assert md.count(old_102) == 1
md = md.replace(old_102, new_102)

# --- denominators
old_den = "with 4,000 of 18,026 eligible sites drawn"
new_den = "with 4,000 of 18,026 eligible sites (sites called in \u22655 carriers per group among the 75 pairs) drawn"
assert md.count(old_den) == 1
md = md.replace(old_den, new_den)

old_t = "It had 17 of 12,831 testable sites at p < 10\u207b\u00b3 (12.8 expected)"
new_t = "It had 17 of 12,831 testable sites (those genotyped in \u22655 matched pairs) at p < 10\u207b\u00b3 (12.8 expected)"
assert md.count(old_t) == 1
md = md.replace(old_t, new_t)

# --- Discussion 102057
old_d = "Species 102057 survives all four layers but not alternative matching schemes."
new_d = ("Species 102057 survives all four layers but not alternative matching schemes, and is not significant "
         "under a \u22655\u00d7 coverage gate (8 pairs, p = 0.051; Table S26), where power is much reduced.")
assert md.count(old_d) == 1
md = md.replace(old_d, new_d)

# --- LD bp
old_ld = "In 101378, seven of eight sites lay on one contig in two clusters (five within 44 bp; two 6 bp apart)"
new_ld = "In 101378, seven of eight sites lay on one contig in two clusters (five spanning 27 bp; two 6 bp apart)"
assert md.count(old_ld) == 1
md = md.replace(old_ld, new_ld)

# --- Limitations
old_lb = "The 3\u00d7 coverage gate is a permissive lower bound, and the Poisson model ignores GC content"
new_lb = "The 3\u00d7 coverage gate is a permissive threshold, and the Poisson model ignores GC content"
assert md.count(old_lb) == 1
md = md.replace(old_lb, new_lb)

old_lim1 = "though without library metadata replicate-level structure cannot be fully separated from subject biology."
new_lim1 = ("though without library metadata replicate-level structure cannot be fully separated from subject biology. "
            "Batch structure of this kind inflates the permutation null, which widens \u03b480 and makes the exclusion "
            "bounds conservative; the same structure may also contribute to the small residual case\u2013callability "
            "association (median OR 0.96; Table S30), which we cannot separate from biology.")
assert md.count(old_lim1) == 1
md = md.replace(old_lim1, new_lim1)

old_lim2 = ("so the single candidate depends on permissive 3\u00d7 calls, and no orthogonal caller concordance was assessed.")
new_lim2 = ("so the single candidate depends on permissive 3\u00d7 calls, although the \u22655\u00d7 gate leaves only "
            "8 pairs for 102057 (\u03b480 \u2248 0.19), and no orthogonal caller concordance was assessed.")
assert md.count(old_lim2) == 1
md = md.replace(old_lim2, new_lim2)

# --- Fig S6 caption block order
old_cap = "breadth balance, 32/50/3 LMM blocks and 31/69/203 canonical species, 220,281 sites)"
new_cap = "breadth balance, LMM blocks 32 Qin / 3 Loomba / 50 EPoS and 31/69/203 canonical species, 220,281 sites)"
assert md.count(old_cap) == 1
md = md.replace(old_cap, new_cap)

# --- Fig 6C citation
old_f6 = "and p < 0.001 at 40, 40 and 200 sites (Fig. 6C). With all samples,"
new_f6 = ("and p < 0.001 at 40, 40 and 200 sites (Table S29; Fig. 6C plots the p < 0.01 threshold). "
          "With all samples,")
assert md.count(old_f6) == 1
md = md.replace(old_f6, new_f6)

# --- 308 runs definition
old_308 = ("The 314-run analysis is retained only as the run-level sensitivity in Table S6 and as the reference for "
           "the exploratory annotation history.")
new_308 = ("The run-level sensitivity analysis (Table S6) uses the 308 of the 314 deposited runs that have genotype "
           "calls in the dosage matrix; six additional libraries of already-represented subjects lacked calls. The "
           "run-level analysis is retained only as this sensitivity and as the reference for the exploratory "
           "annotation history.")
assert md.count(old_308) == 1
md = md.replace(old_308, new_308)

# --- table legends for S29 and S30
old_leg = "- **Supplementary Note S1.** How to read the null:"
new_leg = ("- **Table S29.** Positive-control titration in species 102438 (matched design; 11 injected-site levels, "
           "20 draws per level, three cohorts): number of injected sites, draws, and draws detected at p < 0.05, "
           "p < 0.01 and p < 0.001 (out of 20); source data for Fig. 6C and for the titration counts in Results.\n"
           "- **Table S30.** Case\u2013status effect on callability at comparable abundance (Qin, 237 primary runs, "
           "553 species with \u226550 eligible sites and reads in \u226530 subjects): per species, eligible sites, "
           "samples with reads, case odds ratio, p and BH q from the quasi-binomial model with log\u2081\u2080 read "
           "share and log\u2081\u2080 total assigned reads as covariates (sample-level dispersion), the odds ratio "
           "per 10-fold read share (exp \u03b2\u2082), and the case odds ratio and p from the cubic-spline variant.\n"
           "- **Supplementary Note S1.** How to read the null:")
assert md.count(old_leg) == 1
md = md.replace(old_leg, new_leg)

open(MD, 'w', encoding='utf-8').write(md)
print('manuscript updated')

# --- word counts
lines = md.split('\n')
for k in (20, 23):
    pass
imp_line = [l for l in lines if l.startswith('Public stool metagenomes from patients with liver disease are usually sequenced')][0]
print('importance words:', len(imp_line.split()))
ab_line = [l for l in lines if l.startswith('Strain-level variants are increasingly tested')][0]
print('abstract words:', len(ab_line.split()))
