#!/usr/bin/env python3
"""apply_v4_text_v2.py — fourth-round text updates on the v4 working manuscript."""
import shutil, sys

P = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'
shutil.copyfile(P, P + '.bak_3v4')
s = open(P, encoding='utf-8').read()
rep = []

rep.append((
 "95% bounds lay inside each species' own boundary in 302 of 303",
 "95% bounds lay inside each species' own boundary in 301 of 303"))

rep.append((
 "The model is a ceiling, not a calibrated prediction: across the 799 species with passing sites, observed callable fractions lay below the Poisson curve at every coverage level (median 0.8% observed versus 75% predicted at the median coverage of 3.9×; Spearman ρ = −0.10, P = 0.003), indicating stronger site-level overdispersion than Poisson, while the 32 breadth-selected testable blocks sat closer to the ceiling (median 28%; Fig. 1D).",
 "The model was tested against an abundance proxy computed without the dosage matrix: each species' share of GT-Pro-assigned reads (mean over the 237 primary runs), which is orthogonal to the per-site coverage and genotype tables. Predicted and observed callable fractions agreed across the 799 species with passing sites (Spearman ρ = 0.68; Fig. 1D): evaluating the Poisson prediction at each species' own per-sample read share (λ_is = D_eff·p_is/L, no free parameter) gave a median observed/predicted ratio of 0.80 across species and 0.96 for the 32 breadth-selected testable blocks. The read-share proxy also separated testable from untestable species (median 0.18% versus 0.012% of assigned reads; Table S19)."))

rep.append((
 "(D) Observed callable fraction (median over sites of the fraction of samples with ≥3× coverage) against the species' median mean coverage (×, log scale) for the 799 species with passing sites; grey, other species; orange, the 32 testable blocks; curve, Poisson probability of ≥3× coverage at the observed mean coverage (no fitted parameters); observed fractions lie below the curve at all coverage levels, indicating overdispersion. Dotted line: 80% callable threshold.",
 "(D) Observed callable fraction (median over sites of the fraction of samples with ≥3× coverage) against the species' mean share of GT-Pro-assigned reads (%, log scale), an abundance proxy computed from raw read counts independently of the dosage matrix, for the 799 species with passing sites; grey, other species; orange, the 32 testable blocks; dashed line with circles, Poisson prediction (probability of ≥3× coverage averaged over each species' own per-sample read shares, λ_is = D_eff·p_is/L, no fitted parameters; Spearman ρ = 0.68 against observed; median observed/predicted ratio 0.80 overall and 0.96 for the blocks). Dotted line: 80% callable threshold."))

rep.append((
 "the smallest Benjamini–Hochberg (19) false-discovery rate (BH-FDR) q was 0.88 (Table S1).",
 "the smallest Benjamini–Hochberg (19) false-discovery rate (BH-FDR) q was 0.88 (Table S1). Restricting the Qin model to mean species coverage as the only covariate (removing age, sex and BMI) gave the same picture: 44,298 sites in 32 blocks, minimum p = 6.09 × 10⁻⁵ (101337|472306|T>C), 42 sites at p < 10⁻³ and 2,709 at p < 0.05, λ = 1.20, and no Bonferroni hit; site-level p values correlated closely with the main model (r = 0.86 on −log₁₀ p; 16 sites at p < 10⁻³ in common; Table S1)."))

rep.append((
 "and had a signed δ of −0.00143 (standard error [SE] 0.00205).",
 "and had a signed δ of −0.00143 (standard error [SE] 0.00195)."))

rep.append((
 "its uncertainty by pair bootstrap (200 resamples).",
 "its uncertainty by pair bootstrap (2,000 resamples)."))

rep.append((
 "δ50 and δ95 were defined against q50 and q05.",
 "δ50 and δ95 were defined against q50 and q05. A semi-synthetic Monte Carlo check validated the null calibration and quantified the approximation: with 2,000 permutation draws per species and a coherent shift added to every site's case–control difference (T_alt = T + 2δM + δ², where M is the weighted signed mean difference), the rejection rate at δ = 0 was 0.2% (Qin), 0.1% (Loomba) and <0.1% (EPoS) against nominal 0.16%, 0.07% and 0.025%; at the analytic δ80 it was 0.67, 0.68 and 0.67 rather than 0.80, and the Monte Carlo 80% boundary was 1.04×, 1.03× and 1.03× the analytic value (Table S20). The analytic δ80 is therefore mildly optimistic, and the exclusions below are conservative."))

rep.append((
 "4 nominal p < 0.05 (smallest 0.0051, species 100076)",
 "4 nominal p < 0.05 (smallest 0.0050, species 100076)"))

rep.append((
 "The median I² was 0, and 14 species had I² > 50%.",
 "The median I² was 0, and 12 species had I² > 50%."))

rep.append((
 "gave a pooled δ of −0.00007 (95% confidence interval [CI] −0.0030 to 0.0029; p = 0.96; I² = 0).",
 "gave a pooled δ of −0.00013 (95% confidence interval [CI] −0.0030 to 0.0027; p = 0.93; I² = 0)."))

rep.append((
 "102545 gave the smallest pooled p (0.034) and 100271 the largest (0.66)",
 "102545 gave the smallest pooled p (0.027) and 100271 the largest (0.65)"))

rep.append((
 "102580 was testable only in Qin (Fig. 6D). None survived multiplicity correction.",
 "102580 was testable only in Qin (Fig. 6D). None survived multiplicity correction.\n\n**Unsigned differentiation and site-level concordance.** Because the signed δ averages site-level differences, shifts in opposite directions cancel. We therefore examined two complementary quantities. The unsigned root-mean-square differentiation δ_RMS = √(max(T_obs − mean(T_null), 0)) was positive in 20/31 Qin species (median 0.022, maximum 0.062 for 102057), 27/69 Loomba (median 0, maximum 0.149 for 100133) and 131/203 EPoS (median 0.022, maximum 0.185 for 104533); in every species it stayed below its own δ80 (largest δ_RMS/δ80 0.98, 0.84 and 0.84; Table S2), so even sign-inconsistent differentiation did not reach the coherent-shift boundary. At site level, the signed difference Δ_s = p_case − p_ctrl on sites eligible in both cohorts showed no cross-cohort concordance: the median Spearman correlation across species was −0.08 (Qin–Loomba, 18 species), −0.03 (Qin–EPoS, 29) and 0.00 (Loomba–EPoS, 61); restricting to sites shared by all three cohorts gave −0.11, −0.02 and −0.02 (18 species; Table S18)."))

rep.append((
 "Because these sites rest on 5–13 pairs and the species did not replicate, we do not interpret them functionally.",
 "Because these sites rest on 5–13 pairs and the species did not replicate, we do not interpret them functionally. Dosage linkage disequilibrium (LD) among the top sites was computed directly (Table S21). In 101378, seven of eight sites lay on one contig in two clusters (five within 44 bp; two 6 bp apart) and all 21 same-contig pairs had |r| = 0.62–1.00 (median 0.995); in 103694 the eight sites sat on two contigs with median same-contig |r| = 0.30 and one pair 6 bp apart at r = 1.00; in 102580 the eight sites were spread over five contigs (maximum |r| = 0.21); and in 102057 the ten candidate sites lay on five contigs, with one pair 3 bp apart at r = 0.996 and three pairs at |r| ≥ 0.8, two of them across contigs. Top-site signals therefore either cluster on a few haplotypes or reflect coverage-linked dosage correlation, and short reads cannot separate true co-inheritance from shared abundance effects."))

rep.append((
 "with 8/31 species at p < 0.05 both before and after", "with 8/31 species at p < 0.05 both before and after"))

# Fig 6 legend D text
rep.append((
 "Values for Qin nominal species are printed in the panel: 102545, δ = −0.0065 (95% CI −0.0124 to −0.0005), p = 0.034; 101378, δ = −0.0061 (−0.0130 to 0.0007), p = 0.081.",
 "Values for Qin nominal species are printed in the panel: 102545, δ = −0.0067 (95% CI −0.0126 to −0.0008), p = 0.027; 101378, δ = −0.0063 (−0.0134 to 0.0009), p = 0.085."))

rep.append((
 "the posterior median between-species SD τ was 0.0037 in Qin, 0.0015 in Loomba and 0.0007 in EPoS. Posterior mean |δ| was at most 0.0064, 0.0013 and 0.0005,",
 "the posterior median between-species SD τ was 0.0038 in Qin, 0.0015 in Loomba and 0.0008 in EPoS. Posterior mean |δ| was at most 0.0062, 0.0013 and 0.0007,"))

rep.append((
 "the upper 95% bound of |δ| lay below δ80 in 302 of 303 canonical species (31/31 Qin, 68/69 Loomba, 203/203 EPoS; median upper bound 0.0188, 0.0318 and 0.0296 against median δ80 of 0.064, 0.110 and 0.105; Fig. S4C). The exception was Loomba 100133 (δ = 0.150, CI 0.012–0.287, δ80 = 0.252, p = 0.020); among the 42 nominal species across cohorts, 41 had bounds below the boundary. At the cohort's α this converts absence of association into an exclusion: a coherent, sign-consistent shift larger than δ80 is incompatible with these data in 302 of 303 species.",
 "the upper 95% bound of |δ| lay below δ80 in 301 of 303 canonical species (31/31 Qin, 68/69 Loomba, 202/203 EPoS; median upper bound 0.0179, 0.0305 and 0.0301 against median δ80 of 0.064, 0.110 and 0.105; Fig. S4C). The exceptions were Loomba 100133 (δ = 0.150, CI 0.033–0.266, δ80 = 0.252, p = 0.020) and EPoS 100027 (δ = 0.110, CI −0.020 to 0.240, δ80 = 0.240, p = 0.034), the latter exceeding its bound by 0.0008; among the 42 nominal species across cohorts, 40 had bounds below the boundary. Using the Monte Carlo boundary of Table S20, the upper bound lay inside δ80 in all 303 species. At the cohort's α this converts absence of association into an exclusion: a coherent, sign-consistent shift larger than δ80 is incompatible with these data in 301 of 303 species."))

# Table 1 rows & note
rep.append((
 "| Species with δ 95% CI inside own δ80 | 31/31 | 68/69 | 203/203 |",
 "| Species with δ 95% CI inside own δ80 | 31/31 | 68/69 | 202/203 |"))
rep.append((
 "upper 95% bounds of |δ| lay below the species' own δ80 in 302/303 species;",
 "upper 95% bounds of |δ| lay below the species' own δ80 in 301/303 species;"))

# Discussion numbers
rep.append((
 "the upper 95% bound lay inside the species' own δ80 in 302 of 303, so a coherent, sign-consistent shift above that boundary is excluded rather than merely not found.",
 "the upper 95% bound lay inside the species' own δ80 in 301 of 303 (all 303 with the slightly wider Monte Carlo boundary), so a coherent, sign-consistent shift above that boundary is excluded rather than merely not found."))

rep.append((
 "The alternate-dosage threshold of 0.2 at ≥3× depth is permissive, because one error read among three can change a call, and no orthogonal caller concordance was assessed.",
 "The alternate-dosage threshold of 0.2 at ≥3× depth is permissive, because one error read among three can change a call, and no orthogonal caller concordance was assessed. The read-share abundance proxy is computed from GT-Pro read counts and is independent of the dosage matrix but not of GT-Pro itself; no second profiler (e.g. MetaPhlAn 4 or Kraken 2) was run."))

rep.append((
 "The alternate-dosage threshold of 0.2",
 "The alternate-dosage threshold of 0.2"))

rep.append((
 "On the statistic side, δ80 assumes one coherent shift of equal size and sign and is read from the same permutation null as p; species with >4,000 eligible sites use one 4,000-site draw; pair-bootstrap SEs (200 resamples) may understate uncertainty;",
 "On the statistic side, δ80 assumes one coherent shift of equal size and sign and is read from the same permutation null as p; species with >4,000 eligible sites use one 4,000-site draw; pair-bootstrap SEs (2,000 resamples) are stable across resample counts; the analytic δ80 ignores the cross-term 2δM and the Monte Carlo check shows it is mildly optimistic (rejection at δ80 = 0.67 rather than 0.80), which makes the exclusions conservative;"))

# Methods: site-level LMM covariate sensitivity
rep.append((
 "Qin (237 subjects): 32 blocks / 44,298 sites; Loomba: 15 blocks / 133,740 sites; EPoS: 50 blocks / 167,501 sites. Multiple testing: Bonferroni at 0.05/(total sites); BH-FDR; genomic inflation λ = median χ²₁ / 0.4549.",
 "Qin (237 subjects): 32 blocks / 44,298 sites; Loomba: 15 blocks / 133,740 sites; EPoS: 50 blocks / 167,501 sites. In Qin a covariate sensitivity model repeated the same 32 blocks and 44,298 sites with mean species coverage as the only covariate (age, sex and BMI omitted). Multiple testing: Bonferroni at 0.05/(total sites); BH-FDR; genomic inflation λ = median χ²₁ / 0.4549."))

# Methods: matched design add delta_s comparison
rep.append((
 "Cases and controls matched 1:1 on log₁₀ species mean coverage (nearest neighbor, caliper 0.25 SD) before permutation. Qin: 31 species, 31–95 matched pairs; Loomba: 69 species, 20–36 pairs; EPoS: 203 species, 23–79 pairs.",
 "Cases and controls matched 1:1 on log₁₀ species mean coverage (nearest neighbor, caliper 0.25 SD) before permutation. Qin: 31 species, 31–95 matched pairs; Loomba: 69 species, 20–36 pairs; EPoS: 203 species, 23–79 pairs. Per-site signed differences Δ_s = p_case − p_ctrl were retained for sites with ≥5 genotyped samples per group on the matched-pair analysis set; for each species-pair with ≥30 sites eligible in both cohorts, Δ_s values were correlated across cohorts (Pearson r and Spearman ρ; Table S18)."))

# Methods: signed effect size section
rep.append((
 "Uncertainty was a pair bootstrap: 200 multinomial resamples of the matched pairs as units, recomputing group counts, site frequencies, weights and δ. Detectability boundaries were read from the 20,000-permutation null of T:",
 "Uncertainty was a pair bootstrap: 2,000 multinomial resamples of the matched pairs as units, recomputing group counts, site frequencies, weights and δ. Unsigned differentiation was δ_RMS = √(max(T_obs − mean(T_null), 0)), the root-mean-square weighted site-level difference above the null mean. Detectability boundaries were read from the 20,000-permutation null of T:"))

# Methods: add Monte Carlo subsection before Three-cohort meta-analysis
rep.append((
 "### Three-cohort meta-analysis",
 "### Monte Carlo check of δ80\n\nFor each canonical species with δ80 > 0, the matched-pair site set (at most 4,000 eligible sites) was drawn through 2,000 label permutations, giving (T_k, M_k) pairs where T_k = Σw d²/Σw and M_k = Σw d/Σw for the permuted labels with the same per-permutation weights w. A coherent shift δ at every site maps each null draw to T_alt(k) = T_k + 2δM_k + δ². For a grid δ = m·δ80 (m = 0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2) the rejection rate was the fraction of draws with T_alt(k) ≥ q_bon (the same per-species Bonferroni threshold used in the main analysis). The Monte Carlo 80% boundary is the 80th percentile of the per-draw roots r_k = −M_k + √(M_k² + q_bon − T_k) (r_k = 0 when T_k ≥ q_bon). This keeps the observed overdispersion and site heterozygosity because the null draws come from the real genotype matrix; it ignores between-site correlation of the shift and treats the observed genotype structure as fixed (Table S20).\n\n### Three-cohort meta-analysis"))

# Methods LD
rep.append((
 "Read-backed phasing was not attempted: the short-read GT-Pro genotypes at 5–15× per-site coverage do not link sites whose dosages are already perfectly correlated, so LD is reported as dosage correlation and a shared haplotype is inferred only where r ≈ 1 on the same contig.",
 "The same procedure was applied to the ten strongest candidate sites of species 102057 (Qin, 237 subjects). Read-backed phasing was not attempted: the short-read GT-Pro genotypes at 5–15× per-site coverage do not link sites whose dosages are already perfectly correlated, so LD is reported as dosage correlation and a shared haplotype is inferred only where r ≈ 1 on the same contig (Table S21)."))

# Methods callability model add read share
rep.append((
 "### Software",
 "### Orthogonal read-share abundance proxy\n\nFor each of the 237 Qin primary runs, raw GT-Pro genotype output was summed over both allele types per species (first six digits of the genotype identifier) and divided by that run's total count of assigned reads; the species-level proxy is the mean of these shares over the 237 runs. For Fig. 1D the Poisson probability of ≥3× coverage, 1 − e^{−λ_is}(1 + λ_is + λ_is²/2) with λ_is = D_eff·p_is/L, was evaluated at each species' own per-sample share p_is (D_eff = 4.78 Gb, L = 3 Mb, no fitted parameter) and averaged over samples; observed callable fraction is the median over sites of the fraction of the 237 samples with ≥3× coverage (Table S19).\n\n### Software"))

# Supplementary legends
rep.append((
 "- **Figure S3.** Species-inclusion threshold sensitivity. (A) EPoS: baseline plus six alternative gates (matched pairs, eligible sites, carriers) applied to the relaxed 20,000-permutation species table; bars, species with permutation p < 0.05; vertical tick, 5% expectation; text, total species, Bonferroni hits and smallest p. (B) Qin: the 31-species canonical set under baseline plus six alternative gates.",
 "- **Figure S3.** Species-inclusion threshold sensitivity. (A) EPoS: baseline plus six alternative gates (matched pairs, eligible sites, carriers) applied to the relaxed 20,000-permutation species table; the baseline bar uses the canonical 203-species table (minimum p 0.0008) and the alternative gates the relaxed table (minimum p 0.00075); bars, species with permutation p < 0.05; vertical tick, 5% expectation; text, total species, Bonferroni hits and smallest p. (B) Qin: the 31-species canonical set under baseline plus six alternative gates."))

rep.append((
 "points below the diagonal lie inside the boundary (302/303 species).",
 "points below the diagonal lie inside the boundary (301/303 species)."))

rep.append((
 "Step 4 detectability and effect size (δ50/δ80/δ95; 302/303 95% bounds below the boundary;",
 "Step 4 detectability and effect size (δ50/δ80/δ95; 301/303 95% bounds below the boundary;"))

rep.append((
 "- **Table S1.** Site-level association results: Qin (32 blocks, 44,298 sites; min p 1.62 × 10⁻⁴; λ = 1.15), Loomba (15 blocks, 133,740 sites; min p 2.08 × 10⁻⁶; tail depleted), EPoS (50 blocks, 167,501 sites; min p 2.27 × 10⁻⁶; λ = 0.99; no BH hit), and the superseded Qin v1 run (49 blocks; 15 Bonferroni hits; documented as the selection-bias incident).",
 "- **Table S1.** Site-level association results: Qin (32 blocks, 44,298 sites; min p 1.62 × 10⁻⁴; λ = 1.15), the Qin covariate-restricted sensitivity model (same 32 blocks and sites; mean coverage only; min p 6.09 × 10⁻⁵; 42 sites at p < 10⁻³; λ = 1.20; no Bonferroni hit), Loomba (15 blocks, 133,740 sites; min p 2.08 × 10⁻⁶; tail depleted), EPoS (50 blocks, 167,501 sites; min p 2.27 × 10⁻⁶; λ = 0.99; no BH hit), and the superseded Qin v1 run (49 blocks; 15 Bonferroni hits; documented as the selection-bias incident)."))

rep.append((
 "- **Table S2.** Per-species callability and testability details (sites used, matched pairs, T, permutation p, BH q; callability columns: Qin only) for the three cohorts, with the signed allele-frequency difference δ, its pair-bootstrap SE and the species-specific 80%-power boundary δ80.",
 "- **Table S2.** Per-species callability and testability details (sites used, matched pairs, T, permutation p, BH q; callability columns: Qin only) for the three cohorts, with the signed allele-frequency difference δ, its pair-bootstrap SE, the species-specific 80%-power boundary δ80, the unsigned differentiation δ_RMS and the null mean T_null used to compute it."))

rep.append((
 "per-species posterior mean, SD, 95% credible interval, P(|δ| > 0.05), δ80 and permutation p for all 303 canonical species are in `docs/submission/tables/Table_S13_shrinkage.tsv`.",
 "per-species posterior mean, SD, 95% credible interval, P(|δ| > 0.05), δ80 and permutation p for all 303 canonical species are in `docs/revision_v4/tables/Table_S13_shrinkage_v4.tsv`."))

# add new legends before Supplementary Note S1 line
rep.append((
 "- **Supplementary Note S1.** How to read the null:",
 "- **Table S18.** Shared-site signed difference Δ_s across cohorts: for each cohort pair (Qin–Loomba, Qin–EPoS, Loomba–EPoS) and species with ≥30 sites eligible in both cohorts, the number of shared sites and the Pearson and Spearman correlations of Δ_s = p_case − p_ctrl; the lower block repeats the correlations on sites eligible in all three cohorts.\n- **Table S19.** Orthogonal read-share abundance proxy and callability in Qin: per species (799 species with passing sites) the median number of callable samples, observed callable fraction, mean read share (%, 237 runs), Poisson-predicted callability from the per-sample shares and testable-block membership.\n- **Table S20.** Semi-synthetic Monte Carlo check of δ80 per canonical species: analytic δ80, Monte Carlo 50%/80%/95% boundaries, their ratio, and the rejection rates at δ = 0 and δ = δ80.\n- **Table S21.** Linkage disequilibrium (dosage Pearson r) among the top candidate sites of species 101378, 102580, 103694 and 102057: pair, contig, distance, r and number of jointly genotyped samples.\n- **Supplementary Note S1.** How to read the null:"))

ok = 0
for old, new in rep:
    c = s.count(old)
    if c != 1:
        print('MISS', c, repr(old[:90]))
    else:
        s = s.replace(old, new); ok += 1
print('applied', ok, 'of', len(rep))
open(P, 'w', encoding='utf-8').write(s)
