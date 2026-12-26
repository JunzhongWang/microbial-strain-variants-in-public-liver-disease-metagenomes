#!/usr/bin/env python3
"""apply_r2_p0_part1.py — textual P0 edits for the R2 review (non-AWS-dependent parts)."""
import io
import sys

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/docs/revision_v4'
MS = f'{ROOT}/M3A_manuscript_v4_mSystems_20261224.md'
NOTE = f'{ROOT}/Supplementary_Note_S1_v4.md'
T = f'{ROOT}/tables'

ABS = ("Strain-level variants are increasingly tested for association with liver disease in public gut metagenomes, yet shallow sequencing may not permit reliable genotype calling. We assessed three public chronic liver disease cohorts—237 subjects in Qin, 86 in Loomba and 170 in EPoS—with per-site mixed models, an abundance-matched species statistic and a signed, coverage-weighted allele-frequency difference δ. Callability was dominated by abundance: a tenfold read-share difference raised calling odds about 45-fold, whereas case–control status at the same abundance shifted them only slightly (Qin, 553 species: median odds ratio 0.96; species-level meta-analysis 0.97, 95% CI 0.94–0.99), a residual inseparable from run-level structure. In Qin, most sites were callable in few subjects and only a minority of species entered site-level testing. No site passed Bonferroni correction across the three cohorts, and the nominal species-level excess seen in Qin (8 of 31) did not replicate. One Qin species, Oscillibacter sp. GCA_001916835.1 (ID 102057), passed false-discovery control but did not replicate in EPoS (p = 0.313) and was not supported by meta-analysis (p = 0.93). Across 303 species the 80%-power boundary δ80 for a coherent, reference-aligned shift ranged from 0.032 to 0.416 (median 0.10); 95% bounds lay inside each species' own boundary in 301 of 303, and no credible interval excluded zero after shrinkage. In the calibration species Parabacteroides distasonis (ID 102438), excluding a coherent shift of δ = 0.05 would require 160–241 matched pairs, of which 26–95 exist. At these depths (4.8–7.4 Gb), detectability limits strain-level inference.")
IMP = ("Public stool metagenomes from patients with liver disease are usually sequenced at 4 to 8 Gb, well below the depth that strain-level association studies assume. We show that callability is governed mainly by species abundance: a tenfold read-share difference changes calling odds about 45-fold, whereas case–control status at the same abundance shifts them only slightly (Qin, median odds ratio 0.96) and cannot be separated from run-level structure. Most variant sites are callable in only a few samples, and many species cannot be tested even in a large cohort. Per-site mixed models and abundance-matched species tests find no reproducibly shared signal. A Poisson lower bound, D_eff ≈ 4.3·L/p, gives the depth for 80% callable samples and a short reporting checklist.")


def patch(fn, reps, strict=True):
    s = open(fn, encoding='utf-8').read()
    for old, new, *cnt in reps:
        n = s.count(old)
        want = cnt[0] if cnt else 1
        if n != want:
            raise SystemExit(f'{fn}: count {n} != {want} for: {old[:120]!r}')
        s = s.replace(old, new)
    open(fn, 'w', encoding='utf-8').write(s)
    print('patched', fn)


ms_lines = open(MS, encoding='utf-8').read().split('\n')
assert ms_lines[20].startswith('Strain-level variants') and ms_lines[23].startswith('Public stool')
ms_lines[20] = ABS
ms_lines[23] = IMP
open(MS, 'w', encoding='utf-8').write('\n'.join(ms_lines))

reps_ms = [
    # 1. S28 depth-calibration sentence (Results)
    ("This tail overdispersion partly reflects conditioning on a species contributing at least one QC-passing site, and we read it as a limit of the fixed-λ Poisson model rather than as biological variance. The read-share proxy also separated",
     "This tail overdispersion partly reflects conditioning on a species contributing at least one QC-passing site, and we read it as a limit of the fixed-λ Poisson model rather than as biological variance. In the upper five read-share deciles, however, the observed callable fraction was only 0.33–0.50 of the prediction, and inverting the same curve indicates that the realised per-site coverage is equivalent to 1.38–1.59× less effective depth than host-filtered bases imply (pooled median 1.45; the 32 testable blocks were calibrated at 1.02). The relation D_eff ≈ 4.3·L/p is therefore a lower bound on the effective depth needed, and designs targeting species above the median abundance should allow roughly 1.4–1.6× more, whatever mixture of k-mer uniqueness, residual host reads and coverage unevenness produces the shortfall. The read-share proxy also separated"),
    # 2. S30 dispersion & sensitivity (Results)
    ("it is about 6% of the log-odds shift produced by a tenfold abundance difference and does not change the abundance floor (Table S30). On the abundance scale",
     "it is about 6% of the log-odds shift produced by a tenfold abundance difference and does not change the abundance floor (Table S30). Dispersion was large (median φ 112, IQR 19–402), and excluding the 29 species with |log OR| > 2 left the estimates essentially unchanged (median OR 0.967; meta-analysis 0.972, 95% CI 0.948–0.997; 51 of 524 species after BH). On the abundance scale"),
    # 3. S20 tail & wording (Results)
    ("The analytic δ80 is therefore mildly optimistic, and the exclusions below are conservative. In species 102438",
     "Across the 303 species the Monte Carlo boundary was 1.016–1.067× the analytic value (median 1.032), reaching 1.26× (species 101294), and at the analytic δ80 the rejection rate fell below 0.55 in 50 species (16.5%; minimum 0.47). The analytic δ80 is therefore optimistic by a median 3%, and the exclusions below are conservative. In species 102438"),
    # 4. 102057 intermediate dosage
    ("After shrinkage its credible interval included zero. Table S16 collects these quantities into a minimum reporting checklist for strain-level case–control claims.",
     "After shrinkage its credible interval included zero. Its fraction of intermediate-dosage calls (0.2 < dosage < 0.8) did not fall with depth (16.6% at <5×, 16.3% at 5–10× and 17.8% at ≥10×, the last in only five samples), whereas that of 102438 fell from 10.8% to 1.3% (Table S27); intermediate dosages that persist at high coverage point to mixed strains, paralogous or cross-mapping reads, or an imperfect reference genome rather than low-depth error alone. We therefore retain 102057 only as a hypothesis for independent cohorts. Table S16 collects these quantities into a minimum reporting checklist for strain-level case–control claims."),
    # 5. planning lower bound (Discussion checklist)
    ("They also cover whether the species' median abundance clears the callability floor at the cohort's depth, using D_eff ≈ 4.3·L/p. Without them",
     "They also cover whether the species' median abundance clears the callability floor at the cohort's depth, using D_eff ≈ 4.3·L/p as a lower bound (about 1.4–1.6× more effective depth for species above the median abundance). Without them"),
    # 6. planning heuristic (Limitations)
    ("so D_eff ≈ 4.3·L/p is a planning heuristic.",
     "so D_eff ≈ 4.3·L/p is a lower-bound planning heuristic, about 1.4–1.6× below the effective depth realised for abundant species."),
    # 7. S20 wording in Limitations
    ("the analytic δ80 ignores the cross-term 2δM and the Monte Carlo check shows it is mildly optimistic (rejection at δ80 = 0.67 rather than 0.80), which makes the exclusions conservative",
     "the analytic δ80 ignores the cross-term 2δM and the Monte Carlo check shows it is mildly optimistic (median rejection at the analytic δ80 0.67 rather than 0.80; Monte Carlo boundary up to 1.26× analytic and below 55% power in 16.5% of species), which makes the exclusions conservative"),
    # 8. severity count 31 -> 32 tested species
    ("after Benjamini–Hochberg correction across the 31 species no severity association survived",
     "after Benjamini–Hochberg correction across the 32 tested species (the 31 canonical species plus 102478) no severity association survived"),
    # 9. Qin v1 in Methods
    ("case:control ratios 1.0–2.5 across blocks, unlike Qin v1).",
     "case:control ratios 1.0–2.5 across blocks, unlike the superseded Qin carrier-gate run)."),
    # 10. case_bias_sim path in Methods
    ("(1,000 replicates per species; 32,000 replicates pooled; results in results/v18_20261224/case_test/case_bias_sim.json).",
     "(1,000 replicates per species; 32,000 replicates pooled; code and outputs archived as described under Data availability)."),
    # 11. Fig S5 legend version tags
    ("(B) Genotyped n versus number of cases: first-run blocks (n = 49) versus the breadth-stratified v3 blocks (n = 32). (C) Per-block minimum p in v1: 15 sites in five blocks pass Bonferroni",
     "(B) Genotyped n versus number of cases: first-run blocks (n = 49) versus the breadth-stratified blocks (n = 32). (C) Per-block minimum p in the first-run carrier-gate analysis: 15 sites in five blocks pass Bonferroni"),
    # 12. Table S13 path
    ("per-species posterior mean, SD, 95% credible interval, P(|δ| > 0.05), δ80 and permutation p for all 303 canonical species are in `docs/revision_v4/tables/Table_S13_shrinkage_v4.tsv`.",
     "per-species posterior mean, SD, 95% credible interval, P(|δ| > 0.05), δ80 and permutation p for all 303 canonical species are in the archived Table S13 TSV."),
    # 13. Table S14 legend count
    ("B/C − A difference and BH q values across the 31 species.",
     "B/C − A difference and BH q values across the 32 tested species (the 31 canonical species plus 102478)."),
    # 14. Fig 2C legend P -> p
    ("(Spearman ρ = 0.08, P = 0.65)",
     "(Spearman ρ = 0.08, p = 0.65)"),
]
patch(MS, reps_ms)
# global spelling/p-value conventions in manuscript
s = open(MS, encoding='utf-8').read()
for old, new, n in [('behaviour', 'behavior', 2), ('summarised', 'summarized', 2),
                    ('analysed', 'analyzed', 1), ('homologue', 'homolog', 2),
                    ('empirical P', 'empirical p', 3), ('permutation P values', 'permutation p values', 1)]:
    c = s.count(old)
    if c != n:
        print('WARN global', old, c, '!=', n)
    s = s.replace(old, new)
open(MS, 'w', encoding='utf-8').write(s)
print('main global done')

# ---------------- Note S1
patch(NOTE, [
    ("maximum 0.38, 0.59 and 0.46", "maximum 0.38, 0.59 and 0.47"),
    ("### S1.6 Coverage gates, read-share calibration and the case–callability test",
     "### S1.5 Coverage gates, read-share calibration and the case–callability test"),
    ("### S1.5 Reproducibility", "### S1.6 Reproducibility"),
    ("These three checks were added in response to review and are summarised in Tables S26–S30.",
     "These three checks are summarized in Tables S26–S30."),
    ("empirical type I error 0.049 at α = 0.05 and 0.011 at α = 0.01; `results/v18_20261224/case_test/case_bias_sim.json`).",
     "empirical type I error 0.049 at α = 0.05 and 0.011 at α = 0.01; code and outputs archived as described under Data availability)."),
    ("Scripts are in `m3_snv/scripts/` and `m3_snv/scripts/v3/`; the v3 analyses are in `m3_snv/results/v3_20261223/`, with the shared sensitivity, planning and shrinkage outputs in `m3_snv/results/v16/`, the meta-analysis in `m3_snv/results/v15_20261222/` and the abundance positive control in `m3_snv/results/v17_primary/`.",
     "All scripts and result tables are archived in the analysis repository under the release tag given in Data availability; Table S17 lists the commands, parameters and checksums."),
])

# ---------------- Table TSVs
s1f = f'{T}/Table_S1_site_level_summary_v4.tsv'
s = open(s1f, encoding='utf-8').read()
reps = [('breadth-stratified LMM (237 unique subjects, v3.0)', 'breadth-stratified LMM (237 unique subjects)'),
        ('breadth-stratified LMM, mean coverage only (covariate sensitivity, v4)', 'breadth-stratified LMM, mean coverage only (covariate sensitivity)'),
        ('same blocks/sites/samples as main Qin v4;', 'same blocks/sites/samples as the Qin main analysis;'),
        ('breadth-stratified LMM (same design as Qin v4)', 'breadth-stratified LMM (same design as Qin)'),
        ('mean_cov>=10x gate (incident, v1; superseded)', 'mean_cov>=10x carrier gate (first-run incident; superseded)')]
for a, b in reps:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(s1f, 'w', encoding='utf-8').write(s)

s2f = f'{T}/Table_S2_per_species_three_cohorts_v4.tsv'
s = open(s2f, encoding='utf-8').read()
print('S2 unclassified occurrences', s.count('unclassified (no GTDB species name)'))
s = s.replace('unclassified (no GTDB species name)', 'unclassified')
open(s2f, 'w', encoding='utf-8').write(s)

s16f = f'{T}/Table_S15_minimum_reporting.tsv'
s = open(s16f, encoding='utf-8').read()
reps16 = [
    ('Per-sample depth (Gb); per-site callable fraction (≥3×), species median and IQR\tTable 1; Fig. 1A–B, D; Results',
     'Per-sample depth (Gb); per-site callable fraction (≥3×), species median and IQR\tTable 1; Fig. 1; Table S28; Table S30'),
    ('Eligible sites (≥5 carriers per group), sites used, MAF range\tTable 1; Table S1',
     'Eligible sites (≥5 carriers per group), sites used, MAF range\tTable 1; Table S1; Table S26'),
    ('δ80, δ50 and δ95 from the same null, overall and by MAF stratum\tResults; Fig. 6A–B',
     'δ80, δ50 and δ95 from the same null, overall and by MAF stratum\tResults; Fig. 6A–B; Table S20'),
    ('Dosage LD among the top sites on shared carriers; 1-kb clustering\tResults; Table S8',
     'Dosage LD among the top sites on shared carriers; 1-kb clustering\tResults; Table S21; Table S18'),
    ('Nominal counts and rank ρ under thinning (1–5 kb), within-pair permutation and coverage residualization\tResults; Table S11; Fig. S4A–B',
     'Nominal counts and rank ρ under thinning (1–5 kb), within-pair permutation and coverage residualization\tResults; Table S11; Table S27; Fig. S4A–B'),
]
for a, b in reps16:
    assert s.count(a) == 1, a
    s = s.replace(a, b)
open(s16f, 'w', encoding='utf-8').write(s)
print('tables done')
