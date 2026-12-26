#!/usr/bin/env python3
"""apply_loomba_diag_text.py — apply the Loomba diagnostic (Steps 1-3) write-up
to the v4 manuscript (PH-04 / Major 7). Backs up the md first."""
import shutil
import os

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
P = os.path.join(ROOT, 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md')
shutil.copy(P, P + '.bak_loomba_diag')
s = open(P, encoding='utf-8').read()

# 1) Results: replace the Loomba sentence block
old = ("Loomba yielded 15 blocks and 133,740 sites, again with no hit (minimum p = 2.08 × 10⁻⁶ against a threshold of 3.74 × 10⁻⁷; "
       "4,002 sites at p < 0.05 against 6,687 expected; median-based λ = 1.25). The deficit was not uniform across blocks: "
       "block-level median-based λ ranged 0.51–1.65, 13 of 15 blocks had fewer p < 0.05 sites than expected, and block 103681 "
       "exceeded expectation (629 versus 306); the net deficit was concentrated in the largest blocks, so it reflects block-level "
       "heterogeneity rather than a single global attenuation.")
new = ("Loomba yielded 15 blocks and 133,740 sites, again with no hit (minimum p = 2.08 × 10⁻⁶ against a threshold of 3.74 × 10⁻⁷), "
       "but its site-level p-value distribution was unusual: 4,002 sites at p < 0.05 against 6,687 expected, yet median-based λ = 1.25. "
       "Mean-imputation attenuation cannot by itself produce a high median together with a depleted tail, and block-level diagnostics "
       "showed that it does not explain the shape (Figs. S1 and S7; Tables S22–S24). Median-based λ ranged 0.51–1.65 across blocks "
       "(trimmed λ, after removing sites with p > 0.5, 0.59–1.42); 13 of 15 blocks had fewer p < 0.05 sites than expected, whereas two "
       "exceeded expectation (103681, 629 versus 306; 101374, 66 versus 48.5). Per-block call rate (mean 0.66–0.94) and the "
       "imputed-genotype fraction were uncorrelated with λ and with the p < 0.05 deficit (|Spearman ρ| ≤ 0.21). Removing kinship "
       "(linear model) left the pattern unchanged (633, 1,235 and 735 sites at p < 0.05 in blocks 103681, 102506 and 102321), as did a "
       "per-SNP complete-case Wald test deleting samples with a missing genotype (526, 1,332 and 733 sites). Label permutation of the "
       "same LMM pipeline reproduced the apparent paradox under the null: in block 103681 (1,000 permutations) the null median λ was "
       "1.08 and the median count of p < 0.05 sites was 199 (95% range 33–626) rather than the nominal 306, and the two largest blocks "
       "behaved similarly (200 permutations each; null medians 2,194 and 673 against nominal 2,837 and 1,183). The observed count of "
       "629 lay at the edge of this null (empirical P = 0.025) and its trimmed λ exceeded the null (1.42 versus median 0.99; empirical "
       "P = 0.007), but the smallest site-level p (0.00197) was typical of permutations (empirical P = 0.66), so no individual variant "
       "stood out. The distribution therefore reflects block heterogeneity and the null behaviour of the small-sample binary-outcome "
       "Wald test rather than single-locus signal.")
assert s.count(old) == 1, s.count(old)
s = s.replace(old, new)

# 2) Methods: new subsection after the site-level LMM paragraph
anchor = "Multiple testing: Bonferroni at 0.05/(total sites); BH-FDR; genomic inflation λ = median χ²₁ / 0.4549.\n"
assert s.count(anchor) == 1
meth = anchor + """
### Diagnostics for the Loomba site-level distribution

Per-block summaries of the Loomba site-level LMM used the median-based λ (median χ²₁/0.4549) and a trimmed λ (median χ²₁ among sites with p ≤ 0.5 divided by 1.3233, the median of χ²₁ truncated at p = 0.5), with observed and expected counts at p < 0.05 and p < 0.001, median p and the fraction p ≥ 0.999 (Fig. S7; Table S22). For each block we recomputed, for the carrier set analysed by GEMMA, the per-site call rate, imputed fraction, carrier coverage and eigen-diagnostics of the kinship matrix, and correlated them with block-level λ and the p < 0.05 deficit (Spearman, n = 15 blocks). Three sensitivity analyses used the three largest blocks (103681, 102506, 102321): (i) a linear model without kinship (GEMMA -lm 1); (ii) a per-SNP complete-case Wald test deleting samples with a missing genotype at that site, because GEMMA fills NA genotypes at the SNP mean internally (a GEMMA run on the un-imputed genotypes with -miss 1 reproduced the mean-imputed baseline): y_S = C_S b + x_S β + ε with covariance σ_e²(λK_SS + I), λ fixed at the block null-model estimate pve/(1 − pve) from GEMMA, and the Wald statistic referred to a t distribution with n − 3 df as in GEMMA; and (iii) label permutation of the outcome vector across carriers (1,000 permutations for 103681; 200 each for 102506 and 102321) through the same GEMMA LMM pipeline, recording the median-based λ, trimmed λ, count of p < 0.05 sites and minimum p (Tables S23 and S24).
"""
s = s.replace(anchor, meth)

# 3) Legends: Figure S7 before the Table S1 legend bullet; Tables S22-S24 before the Note S1 legend bullet
anchor_t1 = "- **Table S1.** Site-level association results:"
assert s.count(anchor_t1) == 1
figs7 = ("- **Figure S7.** Per-block quantile–quantile plots of the Loomba site-level LMM (15 species blocks; observed −log₁₀ p against "
         "expected under the null; dashed line, identity). Each panel gives the species block, number of sites, median-based λ, trimmed λ "
         "(sites with p ≤ 0.5), sites observed/expected at p < 0.05 and the fraction of sites with p ≥ 0.999. Block-level statistics and "
         "call-rate diagnostics are in Table S22, sensitivity models in Table S23 and permutation null summaries in Table S24.\n")
s = s.replace(anchor_t1, figs7 + anchor_t1)

anchor_note = "- **Supplementary Note S1.** How to read the null:"
assert s.count(anchor_note) == 1
tabs = ("- **Table S22.** Loomba site-level LMM block diagnostics (15 blocks): sites, carriers, median allele frequency, mean and median "
        "per-site call rate, fraction of sites with call rate < 0.60, median carrier coverage, median dosage SD, median-based λ, trimmed λ, "
        "observed and expected sites at p < 0.05 and p < 0.001, deficit (%), smallest and median p, and fraction p ≥ 0.999.\n"
        "- **Table S23.** Loomba sensitivity analyses in blocks 103681, 102506 and 102321: GEMMA LMM baseline (mean-imputed); GEMMA linear "
        "model without kinship; GEMMA with NA genotypes (filled at the SNP mean internally); GLS Wald complete-case test (per-SNP deletion of "
        "missing samples); OLS complete case without kinship; and GLS Wald on all samples (mean-imputed). Columns: sites, sites at p < 0.05, "
        "expected, smallest p, median-based λ, trimmed λ, median p.\n"
        "- **Table S24.** Label-permutation calibration of the Loomba block-level LMM (1,000 permutations for 103681; 200 each for 102506 "
        "and 102321): observed value and null median (2.5th–97.5th percentile) for median-based λ, trimmed λ, sites at p < 0.05 and smallest "
        "p, with the empirical P (fraction of permutations at least as extreme); last column, mean null p-value bin fractions in the nine "
        "bins from p < 10⁻⁴ to p > 0.8.\n")
s = s.replace(anchor_note, tabs + anchor_note)

# 4) Figure S1 legend pointer
old_f1 = "Loomba (133,740 sites; λ = 1.25 but a depleted tail, 4,002 sites at p < 0.05 against 6,687 expected)"
assert s.count(old_f1) == 1
s = s.replace(old_f1, "Loomba (133,740 sites; λ = 1.25 but a depleted tail, 4,002 sites at p < 0.05 against 6,687 expected; per-block QQ in Fig. S7)")

# 5) Limitations: append sentence to the "On the statistic side" paragraph
old_lim = "Short reads cannot phase complete-LD variants, functional annotation is computational and unvalidated, and the planning curve concerns coherent shifts, with δ80 ≈ c/√P calibrated in one abundant species per cohort and extrapolated."
assert s.count(old_lim) == 1
s = s.replace(old_lim, old_lim + " In Loomba the site-level p-value distribution is governed by block heterogeneity and by the null behaviour of the small-sample binary-outcome Wald test (null median-based λ > 1 with fewer p < 0.05 sites than nominal under label permutation; Fig. S7; Table S24), not by mean-imputation attenuation.")

open(P, 'w', encoding='utf-8').write(s)
print('applied; len', len(s))
