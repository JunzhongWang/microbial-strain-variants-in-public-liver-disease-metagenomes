#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""patch_v4.py — build the v4 (review-response) working manuscript from v3.

Applies the textual corrections agreed on 2026-12-24:
  M1  Poisson planning constant 2.3 -> 4.28/4.3 and Gb values
  M3  Fig. 1D wording (now coverage-based)
  M4  Fig. 4/5 legends and callouts
  M5  candidate 102057 top sites = matched-pair t tests (not LMM)
  M6  EPoS excess attenuation quantified; phenotype heterogeneity
  M7  Loomba block-level diagnostics
  M8  Fig. 2C normalised statistic; fastp/host details; dosage caveat
  Minor: EPoS min p note, Table S2/S8/S9/S10/S14/S15 legends, spelling,
         internal paths removed, Ref. 24 removed and renumbered
"""
import re
import sys

SRC = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/M3A_manuscript_v3_mSystems_20261223.md'
DST = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md'

lines = open(SRC, encoding='utf-8').read().split('\n')


def setline(n, text):
    lines[n - 1] = text


def rep(old, new, count=1):
    global text
    n = text.count(old)
    assert n == count, (n, old[:80])
    text = text.replace(old, new)


# ---------------------------------------------------------------- whole-line replacements
setline(21, (
    "Strain-level variants are increasingly tested for association with liver disease in public gut metagenomes, yet the shallow sequencing of those data may not permit reliable genotype calling. "
    "We assessed three public chronic liver disease cohorts—237 unique subjects in Qin, 86 in Loomba and 170 in EPoS (European Nonalcoholic Fatty Liver Disease Registry)—with per-site mixed models, "
    "an abundance-matched species statistic and a signed, coverage-weighted allele-frequency difference δ. Callability tracked abundance rather than disease: in Qin, most qualifying sites were callable in only a handful of subjects, "
    "and only a minority of species entered site-level testing. No site passed Bonferroni correction across the three cohorts, and the nominal species-level excess seen in Qin (8 of 31) did not replicate. "
    "One Qin species, Oscillibacter sp. GCA_001916835.1 (ID 102057), passed false-discovery control but did not replicate in EPoS (P = 0.313) and was not supported by meta-analysis (P = 0.96). "
    "Across 303 species the 80%-power boundary δ80 for a coherent, reference-aligned shift ranged from 0.032 to 0.416 (median 0.10); 95% bounds lay inside each species' own boundary in 302 of 303, "
    "and no credible interval excluded zero after shrinkage. In the calibration species Parabacteroides distasonis (ID 102438), excluding a coherent shift of δ = 0.05 would require 160–241 matched pairs, "
    "of which 26–95 exist. At these depths, detectability limits strain-level inference in public liver disease metagenomes."
))

setline(24, (
    "Public stool metagenomes from patients with liver disease are usually sequenced at 4 to 8 Gb per sample, well below the depth that strain-level association studies assume. "
    "Using three cohorts and a simple coverage model, we show that callability is governed by species abundance rather than disease status. Most variant sites are callable in only a few samples, "
    "and many species therefore cannot be tested even in a large cohort. Per-site mixed models and abundance-matched species tests find no portable signal; nominal excesses recur in each cohort but do not agree on species, "
    "and the one cohort-private species that passes multiplicity correction does not replicate. A Poisson planning rule for effective depth, D_eff ≈ 4.3·L/p, gives the depth required for ≥3× coverage in 80% of samples, "
    "together with a short reporting checklist for strain-level claims."
))

setline(75, (
    "For a species with effective host-filtered depth D_eff, genome length L ≈ 3 Mb and abundance p, per-site coverage has mean λ = D_eff·p/L, and the probability of ≥3× coverage is 1 − e^{−λ}(1 + λ + λ²/2). "
    "For Qin (D_eff = 4.78 Gb, L ≈ 3 Mb, p = 0.1%), λ ≈ 1.59 and the predicted callable fraction is ≈22% (51 of 237), the lower edge of the observed range. "
    "Setting this probability to 0.80 gives λ ≈ 4.28, hence a planning bound of D_eff ≈ 4.3·L/p: about 1.3 Gb for a species at 1% abundance, 12.8 Gb at 0.1% and 128 Gb at 0.01% (L = 3 Mb). "
    "Because host reads, quality filtering and unaligned reads reduce effective depth, raw sequencing depth must be higher. Many species commonly invoked in dysbiosis mechanisms therefore sit below the depth these cohorts provide. "
    "Across the 799 species with passing sites, the observed callable fraction increased with species median coverage as predicted by the Poisson model (Fig. 1D)."
))

setline(77, (
    "![**Figure 1.** Abundance governs strain-level callability. (A) Subjects genotyped per cohort, stacked by group (123/114 Qin unique subjects; 50/36 Loomba; 84/86 EPoS), with mean depth annotated (4.78 / 7.21 / 7.4 Gb). "
    "(B) Distribution of the number of subjects in which a qualifying variant site was callable (≥3× coverage) in Qin (6.42 million sites; log scale; median 7 of 237, IQR 4–15, 95th percentile 44; vertical lines: median 7 and 24 = 10% of subjects). "
    "(C) Species attrition in Qin: 881 catalog species → 862 detected → 682 carried (≥3×) in ≥40 subjects → 305 breadth-balanced (≥20 carriers per group) → 32 blocks with ≥50 passing sites; the matched species-level design retained 31 (Qin), 69 (Loomba) and 203 (EPoS) species. "
    "(D) Observed callable fraction (median over sites of the fraction of samples with ≥3× coverage) against the species' median mean coverage (×, log scale) for the 799 species with passing sites; grey, other species; orange, the 32 testable blocks; "
    "curve, Poisson probability of ≥3× coverage at the observed mean coverage (no fitted parameters). Dotted line: 80% callable threshold.](docs/revision_v4/figures/fig1_callability.png)"
))

setline(97, (
    "![**Figure 2.** Species-level differentiation in Qin (31 species; 20,000 label permutations on 1:1 abundance-matched carriers). (A) −log₁₀ permutation p, ranked; dashed line: Bonferroni threshold (0.05/31 = 1.61 × 10⁻³); dotted line: 0.05; four highest-ranked species labeled. "
    "(B) T_obs against the Bonferroni null threshold of T (q_bon); dashed line, T_obs = q_bon; points above the diagonal exceed the null boundary (species 102057). "
    "(C) −log₁₀ permutation p against the species' median mean coverage (Spearman ρ = 0.08, P = 0.65): significance shows no trend with coverage.](docs/revision_v4/figures/fig2_qin_species.png)"
))

setline(101, "### Technical controls, batch structure and cohort confounding")

setline(103, (
    "Four controls assessed whether technical artifacts could explain the Qin enrichment. An artificial signal (10% of the sites of species 102438 set to alternate homozygous in cases; 400 of 4,000) moved T from 0.0024 to 0.075 at the permutation floor (p = 5 × 10⁻⁵; Fig. 4A), "
    "and the all-sample titration recovered 8 altered sites out of 4,000 (δf = 0.062) in 20/20 draws at p < 0.05 and 40 sites (δf = 0.098) in 20/20 at p < 0.001 (Fig. 5A). "
    "Permuting labels within sex × age × BMI strata left the ranking unchanged (Spearman ρ = 0.99): nominal species stayed at 8 of 31 and 102057 kept its Bonferroni status (Fig. 4B). "
    "The signed coverage-weighted allele-frequency offset was ≈0 for the nominal species (median fraction of negative-direction sites 0.51 across species), and an abundance-level positive control showed that the cohort carries a conventional disease signal (below)."
))

setline(105, (
    "The deposited identifiers, by contrast, encode outcome almost perfectly. In Qin, sample prefixes HD (83) and HV (31) are all controls, and LD (98) and LV (25) are all cases; run accession alone separates the groups "
    "(area under the receiver operating characteristic curve [AUC] = 0.953), and eight run-ordered blocks give χ² p = 1.3 × 10⁻³⁵ (Fig. 4C). The deposited Validation subset is completely separated while Discovery overlaps, "
    "so Discovery–Validation replication is uninterpretable; no species had ≥20 matched pairs in Validation. Splitting the 31 testable species across matched pairs at random (20 splits) gave a half-to-half T correlation of ρ = 0.47 "
    "(range 0.20–0.75) and 57% sign concordance for signed δ (Fig. 4D). The two halves held 3.75 and 3.85 nominal species on average (0.5 in both); for the eight top species, 2.25 (half A) and 2.8 (half B) were nominal, "
    "with direction concordant in 5.0 of 8. Species-level T is therefore partly reproducible within Qin, but individual species do not hold nominal status."
))

setline(107, (
    "In EPoS, the 15 NovaSeq 6000 samples are all controls. Restricting to HiSeq 2500 gave 18 of 182 species nominal (9.9%, excess +4.9 percentage points above the 5% expectation; binomial p = 0.0057), down from 28 of 203 (13.8%, +8.8 points) unrestricted; "
    "requiring matched pairs within run-accession blocks gave 12 of 135 (8.9%, +3.9 points; two-sided binomial p = 0.047). T was preserved (ρ = 0.955 and 0.851) and showed no relation to the fraction of discordant pairs (ρ = 0.033 and 0.162), "
    "but the excess above expectation was more than halved once same-block pairs were required, so residual run-block structure accounts for a substantial share of the EPoS excess (Table S4)."
))

setline(113, (
    "![**Figure 4.** Technical controls and cohort structure in Qin. (A) Positive control (the 10% anchor of the titration in Fig. 5A): setting 10% of the sites of species 102438 to alt-homozygous in cases moves T from 0.0024 to 0.075, at the permutation floor. "
    "(B) Permutation p values before versus after covariate-stratified permutation (8/31 species at p < 0.05 both before and after; ρ = 0.99). "
    "(C) Qin sample accession number against outcome (AUC = 0.953; median bars; eight run-ordered blocks of ~40 samples: χ² p = 1.3 × 10⁻³⁵). "
    "(D) Split-half reproducibility across the 31 testable species: per-species median T in half A against half B over 20 random splits of the matched pairs (mean Spearman ρ = 0.47; sign concordance 57% for signed δ); red, the eight Qin nominal species.](docs/revision_v4/figures/fig4_controls.png)"
))

setline(115, (
    "![**Figure 5.** Detectability boundary and batch diagnostics (supplementary analyses). (A) Positive-control titration in species 102438 (4,000 sites, 237 subjects; all-sample design; 20,000 permutations; 20 site draws per level): "
    "detection rate at p < 0.05 and p < 0.001 against the injected allele-frequency difference δf = √T (log scale; numbers above points = injected sites). Dashed vertical line: 95th percentile of the uninjected permutation null (δf = 0.054); "
    "shaded band: observed √T of the eight Qin nominal species. (B) EPoS nominal hits in the unrestricted analysis (28/203), restricted to Illumina HiSeq 2500 (18/182) and restricted to within-run-accession-block pairs (12/135), against the 5% expectation (grey bars).](docs/revision_v4/figures/fig5_extra.png)"
))

setline(127, (
    "For Qin species 102057, the ten strongest site-level signals were placed on the predicted genes of the GT-Pro reference genomes. These signals come from exploratory matched-pair t tests on dosage (per site ≥5 genotyped pairs; 5–13 pairs for the ten sites), "
    "not from the site-level LMMs used for genome-wide testing (Table S9). Seven sites were synonymous, two missense and one intergenic; no nonsense change was found (Table S8). Homology assigned the leading sites to scpB (condensin complex subunit, K06024; 88.8% identity), "
    "selB (selenocysteine-specific elongation factor, K03833; 97.3%) and recG (ATP-dependent DNA helicase, K03655; 90.0%). Two missense changes, G230S and L127F, lie in the selB coding sequence, and synonymous sites include I101I/I102I (scpB) and I144I (recG). "
    "The direction of effect was mixed and no top variant was functionally validated. Because these sites rest on 5–13 pairs and the species did not replicate, we do not interpret them functionally."
))

# ---------------------------------------------------------------- in-line replacements
text = '\n'.join(lines)

rep("(fastp; 27) and genotyped", "(fastp; 27; -q 20 -u 30 --detect_adapter_for_pe), host-depleted with bowtie2 (--very-fast) against GRCh38_noalt_as (unmapped pairs retained), and genotyped")

rep("`primary = yes`", "a primary-run flag")

rep("We report it as a cohort-private candidate.", "We report it as the only Qin species passing multiplicity correction.")
rep("were absent (Table S15).", "were absent, whereas three Streptococcus species (S. salivarius, S. thermophilus and GCF_001813525.1) were present (Table S15).")


rep(", the median I² was 0, and 14 species had I² > 50%.", "—close to the null expectation of 32.5 of 73 (44.5%; 57 species in two cohorts × 0.5 plus 16 in three × 0.25). The median I² was 0, and 14 species had I² > 50%.")
rep("30 of 73 species (41%) had the same sign", "30 of 73 species (41%) carried the same sign")

rep("(102993, p = 0.00075) in every configuration (Table S10, Fig. S3A)", "(102993; canonical p = 0.0008, relaxed-table p = 0.00075) in every configuration (Table S10, Fig. S3A)")

rep("and combined Child–Pugh B and C, taxonomy is descriptive", "and combined Child–Pugh B and C; after Benjamini–Hochberg correction across the 31 species no severity association survived (smallest q = 0.19 for Child–Pugh B/C − A; MELD minimum q = 0.81; Table S14). Taxonomy is descriptive")

rep("and was not supported by the meta-analysis (p = 0.96). After shrinkage its credible interval included zero.",
    "and was not supported by the meta-analysis (p = 0.96). After shrinkage its credible interval included zero.")

# Discussion: add signed-shift boundary sentence at end of paragraph l.163
rep("Together with the annotation, this places 102057 among cohort-specific marks whose function is unvalidated.",
    "Together with the annotation, this places 102057 among cohort-specific marks whose function is unvalidated. Because allele polarity is defined relative to a reference genome, a bidirectional strain replacement can cancel in a signed average; these bounds therefore do not exclude strain replacement, and an unsigned metric is needed for that question.")

# Discussion: checklist paragraph (l.167)
rep("Variant-level association studies in public data need at least three numbers with every test, much as microbiome aging clocks need a calibration gate (24). These are the",
    "Variant-level association studies in public data need at least three numbers with every test. These are the")
rep("using D ≈ 2.3·L/p.", "using D_eff ≈ 4.3·L/p.")

# Limitations (l.169)
rep("so D ≈ 2.3·L/p is a planning heuristic.", "so D_eff ≈ 4.3·L/p is a planning heuristic. The alternate-dosage threshold of 0.2 at ≥3× depth is permissive, because one error read among three can change a call, and no orthogonal caller concordance was assessed.")

# Methods: Poisson formula (l.261)
rep("Per-site coverage ≈ Poisson(λ), λ = D·p/L (D per-sample bases; p species relative abundance; L genome length). Callable probability P(X ≥ 3) = 1 − e^{−λ}(1 + λ + λ²/2). Setting P = 0.8 gives λ ≈ 2.3, hence D ≈ 2.3·L/p. Self-consistency: Qin (D = 4.78 Gb, L ≈ 3 Mb, p = 0.1%) predicts 22% callable (51/237), which is the lower edge of the observed per-species median callable counts (42–144/237, i.e. 18–61%, median 26%; across all 799 species with passing sites the median species is callable in 2/237 subjects).",
    "Per-site coverage ≈ Poisson(λ), λ = D_eff·p/L (D_eff effective, host-filtered per-sample bases; p species relative abundance; L genome length). Callable probability P(X ≥ 3) = 1 − e^{−λ}(1 + λ + λ²/2). Setting P = 0.8 gives λ ≈ 4.28, hence D_eff ≈ 4.3·L/p. Self-consistency: Qin (D_eff = 4.78 Gb, L ≈ 3 Mb, p = 0.1%) predicts 22% callable (51/237), the lower edge of the observed per-species median callable counts (42–144/237, i.e. 18–61%, median 26%; across all 799 species with passing sites the median species is callable in 2/237 subjects).")

# Table S2 / S8 / S9 / S10 / S14 / S15 legends
rep("Qin callable median/IQR", "callability columns: Qin only")
rep("strongest LMM sites, region, protein change", "strongest matched-pair t-test sites, region, protein change")
rep("ten strongest LMM sites, p, LMM beta, allele frequency", "ten strongest matched-pair t-test sites, p, dosage difference (case − control), allele frequency")
rep("smallest p and species, rank correlation with baseline)", "smallest p and species, rank correlation with baseline). The baseline row for EPoS uses the canonical 203-species table (min p 0.0008); the other rows use the relaxed 215-species table (min p 0.00075 for 102993)")
rep("and B/C − A difference.", "B/C − A difference and BH q values across the 31 species.")
rep("Taxonomy of the 73 species testable in ≥2 cohorts and of the eight Qin nominal species: role, cohorts, k, phylum, class, order, family, genus and taxon.",
    "Taxonomy of the 73 species testable in ≥2 cohorts and of the eight Qin nominal species, each species listed once with flags for shared and Qin-nominal status: cohorts, k, phylum, class, order, family, genus and taxon.")

# internal paths / draft traces
rep(" (`m3_snv/scripts/match_v16.py`; summary in Table S12)", " (summary in Table S12)")
rep(" (`m3_snv/evidence/annotation_v16/annotate_102057_v3.py`; Table S9)", " (Table S9)", 2)
rep(" (v1 outputs, `results/qin_v1/lmm/`) in Fig. S5", " in Fig. S5")
rep("Our first site-level run (v1) selected samples", "Our first site-level run selected samples")
rep("(`m3_snv/scripts/sens_v16.py`; results in `m3_snv/results/v16/`)", "(scripts and outputs archived as described under Data availability)")
rep(" (`m3_snv/scripts/extra_shrinkage_v16.py`; Table S13)", " (Table S13)")
rep(" (`m3_snv/scripts/plan_v16_dense.py`; `m3_snv/scripts/extra_planning_dense_v16.py`)", "")
rep(" (`m3_snv/scripts/v3/extra_severity_v3.py`)", "")
rep(" (`m3_snv/scripts/extra_ld_equiv_tax_v16.py`)", "")

# software paragraph (l.265) full rewrite
old_soft = lines[264]
assert old_soft.startswith("GT-Pro (genotyping; 17)"), old_soft[:40]
setline(265, (
    "GT-Pro (genotyping; 17); fastp (trimming; 27); bowtie2 (host-read depletion); GEMMA 0.98.5 (site-level LMM; 18); GTDB-Tk (taxonomy; 28); "
    "Python 3 with numpy/pandas/scipy (permutation, matching, titration and split-half pipelines). Functional annotation used pyrodigal, diamond and the UHGP-90 eggNOG 5.0 table. "
    "Analysis workflow in Fig. S6; reproducibility manifest in Table S17; definitions in Supplementary Note S1. Code and processed-data availability are described under Data availability."
))

# Data availability: drop internal working paths
rep("Processed dosage matrices, per-species callability tables, permutation outputs, the sensitivity layers, equivalence bounds, dense planning subsamples, matching-sensitivity and shrinkage outputs (`m3_snv/results/v3_20261223/`, `m3_snv/results/v16/`) and all analysis scripts are available at",
    "Processed dosage matrices, per-species callability tables, permutation outputs, the sensitivity layers, equivalence bounds, dense planning subsamples, matching-sensitivity and shrinkage outputs, and all analysis scripts are available at")

# version labels in legends
rep("Qin v3 (44,298 sites", "Qin (44,298 sites")
rep("Qin v3 (32 blocks", "Qin (32 blocks")
rep("The v1 selection-bias incident", "The first-run selection-bias incident")
rep("for the 49 v1 species blocks", "for the 49 first-run species blocks")
rep("cases: v1 blocks (n = 49)", "cases: first-run blocks (n = 49)")
rep("27-block legacy probe", "27-block run-level probe")
rep("(49 cases; 15 Bonferroni hits", "(49 blocks; 15 Bonferroni hits") if False else None

# Fig S6 legend formula
rep("design rule D ≈ 2.3·L/p", "design rule D_eff ≈ 4.3·L/p")

# Figure 5 legend done above via setline; Fig S5/F Fig S6 remain.

# References: remove ref 24 (under review), renumber 25-28 -> 24-27
m = re.search(r'\n24\. Zhang J, Liang M.*?\(under review\)\.\n', text)
assert m, 'ref24 not found'
text = text.replace(m.group(0), '\n')
for old, new in [('\n25. Nychas E', '\n24. Nychas E'), ('\n26. Olenik M', '\n25. Olenik M'),
                 ('\n27. Chen S, Zhou Y', '\n26. Chen S, Zhou Y'), ('\n28. Chaumeil PA', '\n27. Chaumeil PA')]:
    assert text.count(old) == 1, old
    text = text.replace(old, new)

# in-text citations of the shifted references
rep("(25, 26)", "(24, 25)")
rep("fastp; 27", "fastp; 26")
rep("fastp (trimming; 27)", "fastp (trimming; 26)")
rep("GTDB-Tk; 28", "GTDB-Tk; 27")
rep("GTDB-Tk (taxonomy; 28)", "GTDB-Tk (taxonomy; 27)")

open(DST, 'w', encoding='utf-8').write(text)
print('written', DST, len(text), 'chars,', len(text.split('\n')), 'lines')
