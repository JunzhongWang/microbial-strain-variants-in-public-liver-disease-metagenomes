#!/usr/bin/env python3
"""apply_loomba_breadth_text.py — integrate the breadth-stratified Loomba site-level
LMM (3 blocks / 8,482 sites; results/v18_20261224/loomba_breadth) into the v4
manuscript and Table S1, and re-label the initial 15-block carrier-gate run as a
diagnostic-only analysis.

Run: python3 scripts/v4/apply_loomba_breadth_text.py
"""
import os

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
MS = os.path.join(ROOT, 'docs/revision_v4/M3A_manuscript_v4_mSystems_20261224.md')
T1 = os.path.join(ROOT, 'docs/revision_v4/tables/Table_S1_site_level_summary_v4.tsv')

s = open(MS, encoding='utf-8').read()
n_rep = 0


def rep(old, new, count=1):
    global s, n_rep
    k = s.count(old)
    assert k == count, f'expected {count} occurrence(s), found {k}:\n{old[:140]}'
    s = s.replace(old, new)
    n_rep += 1


# ---------------- Table 1 -----------------
rep('| Species carried in ≥40 subjects (breadth-balanced) | 682 (305) | — | 768 (519) |',
    '| Species carried in ≥40 subjects (breadth-balanced) | 682 (305) | 522 (33) | 768 (519) |')
rep('| Species testable, site-level LMM (blocks / sites) | 32 / 44,298 | 15 / 133,740 | 50 / 167,501 |',
    '| Species testable, site-level LMM (blocks / sites) | 32 / 44,298 | 3 / 8,482 | 50 / 167,501 |')
rep('| Site-level Bonferroni hits | 0 (min p 1.62e-4; λ 1.15) | 0 (min p 2.08e-6; tail depleted) | 0 (min p 2.27e-6; λ 0.99) |',
    '| Site-level Bonferroni hits | 0 (min p 1.62e-4; λ 1.15) | 0 (min p 1.26e-3; λ 0.82) | 0 (min p 2.27e-6; λ 0.99) |')

# ---------------- Results: Loomba paragraph -----------------
rep('Loomba yielded 15 blocks and 133,740 sites, again with no hit (minimum p = 2.08 × 10⁻⁶ against a threshold of 3.74 × 10⁻⁷), but its site-level p-value distribution was unusual: 4,002 sites at p < 0.05 against 6,687 expected, yet median-based λ = 1.25. Mean-imputation attenuation cannot by itself produce a high median together with a depleted tail, and block-level diagnostics showed that it does not explain the shape (Figs. S1 and S7; Tables S22–S24).',
    'Loomba yielded 3 blocks and 8,482 sites under the same breadth-stratified design (of 522 species carried in ≥40 subjects, 33 retained ≥20 carriers per group after the median-breadth split and 3 passed the within-set site filter), again with no hit (minimum p = 1.26 × 10⁻³ at 100033|3044874|T>C against a threshold of 5.90 × 10⁻⁶), λ = 0.82 and 231 sites at p < 0.05 against 424.1 expected (Table S1; Fig. S1). The initial 15-block Loomba run (133,740 sites), which used the mean-coverage carrier gate because the breadth-stratified rule retains too few blocks in this 86-subject cohort (Materials and Methods), also had no hit (minimum p = 2.08 × 10⁻⁶ against 3.74 × 10⁻⁷), but its site-level p-value distribution was unusual: 4,002 sites at p < 0.05 against 6,687 expected, yet median-based λ = 1.25. Mean-imputation attenuation cannot by itself produce a high median together with a depleted tail, and block-level diagnostics showed that it does not explain the shape (Fig. S7; Tables S22–S24).')
rep('Across the three cohorts, 345,539 sites entered site-level testing and none was significant (Fig. S1).',
    'Across the three cohorts, 220,281 sites entered site-level testing and none was significant (Fig. S1).')

# ---------------- Methods: site-level paragraph -----------------
rep('Sample inclusion used breadth-stratified selection (per-species callable-breadth strata, both groups ≥12 per stratum, call rate ≥75%), replacing the original mean_cov ≥10× carrier gate (see "A design lesson"); blocks required ≥50 sites passing within-set filters (≥12 called per group, call rate ≥75%) with mean imputation of remaining missing genotypes. Qin (237 subjects): 32 blocks / 44,298 sites; Loomba: 15 blocks / 133,740 sites; EPoS: 50 blocks / 167,501 sites. In Qin a covariate sensitivity model repeated the same 32 blocks and 44,298 sites with mean species coverage as the only covariate (age, sex and BMI omitted). Multiple testing: Bonferroni at 0.05/(total sites); BH-FDR; genomic inflation λ = median χ²₁ / 0.4549.',
    'Sample inclusion used breadth-stratified selection: a subject\'s breadth for a species is the number of that species\' sites genotyped in it; the analysis set comprises carriers (mean coverage ≥3×) with breadth at or above the species\' median, requiring ≥20 carriers per group. This replaced the initial mean_cov ≥10× carrier gate (see "A design lesson"); blocks required ≥50 sites passing within-set filters (≥12 called per group, call rate ≥75%) with mean imputation of remaining missing genotypes. Qin (237 subjects): 32 blocks / 44,298 sites; EPoS: 50 blocks / 167,501 sites. In Loomba the breadth-stratified rule retained 3 blocks / 8,482 sites (522 species carried in ≥40 subjects; 33 retained ≥20 carriers per group after the median-breadth split; 3 passed the within-set site filter), and this 3-block analysis is the primary Loomba site-level result. The initial Loomba site-level run used the mean_cov ≥10× carrier gate (15 blocks / 133,740 sites; per-site call rate ≥50%; ≥20 sites and ≥20 carriers per block) and is retained only for the block-level distribution diagnostics ("Diagnostics for the Loomba site-level distribution"; Fig. S7; Tables S22–S24), because the 3-block breadth-stratified set is too small for a between-block analysis and because this gate yielded group-balanced carrier sets in Loomba (case:control ratios 1.0–2.5 across blocks, unlike Qin v1). In Qin a covariate sensitivity model repeated the same 32 blocks and 44,298 sites with mean species coverage as the only covariate (age, sex and BMI omitted). Multiple testing: Bonferroni at 0.05/(sites tested in that cohort); BH-FDR; genomic inflation λ = median χ²₁ / 0.4549.')

# ---------------- Methods: diagnostics paragraph -----------------
rep('Per-block summaries of the Loomba site-level LMM used the median-based λ',
    'These diagnostics apply to the initial Loomba carrier-gate run (15 blocks / 133,740 sites), not to the primary breadth-stratified 3-block run. Per-block summaries of that run used the median-based λ')

# ---------------- Design lesson -----------------
rep('in shallow metagenomes, any sample gate defined on total coverage imports the abundance–disease correlation into the genotype matrix.',
    'in shallow metagenomes, any sample gate defined on total coverage imports the abundance–disease correlation into the genotype matrix. In Loomba the initial carrier-gate run was retained only as the object of the block-level diagnostics (Fig. S7; Tables S22–S24), not as a primary result; the primary Loomba analysis uses the same breadth-stratified design as Qin and EPoS (3 blocks / 8,482 sites).')

# ---------------- Limitations -----------------
rep('The read-share abundance proxy is computed from GT-Pro read counts and is independent of the dosage matrix but not of GT-Pro itself; no second profiler (e.g. MetaPhlAn 4 or Kraken 2) was run.',
    'The read-share abundance proxy is computed from GT-Pro read counts and is independent of the dosage matrix but not of GT-Pro itself; no second profiler (e.g. MetaPhlAn 4 or Kraken 2) was run. In Loomba, breadth-stratified sample selection left only 3 blocks / 8,482 sites for site-level testing, so the primary Loomba site-level analysis has little power and is reported for completeness.')

# ---------------- Legends -----------------
rep('Loomba (133,740 sites; λ = 1.25 but a depleted tail, 4,002 sites at p < 0.05 against 6,687 expected; per-block QQ in Fig. S7)',
    'Loomba (8,482 sites in 3 blocks; λ = 0.82; 231 sites at p < 0.05 against 424 expected)')
rep('(Bottom) Site-level LMM p values in 20 bins for Qin v3, Loomba and EPoS;',
    '(Bottom) Site-level LMM p values in 20 bins for Qin v3 (32 blocks), Loomba (3 blocks) and EPoS;')
rep('32/50/15 LMM blocks', '32/50/3 LMM blocks')
rep('345,539 sites', '220,281 sites')
rep('Per-block quantile–quantile plots of the Loomba site-level LMM (15 species blocks; observed −log₁₀ p against expected under the null; dashed line, identity).',
    'Per-block quantile–quantile plots of the initial Loomba site-level LMM (15 species blocks; mean coverage ≥10× carrier gate; observed −log₁₀ p against expected under the null; dashed line, identity); the primary breadth-stratified Loomba run retained 3 blocks (8,482 sites; Fig. S1).')
rep('Loomba (15 blocks, 133,740 sites; min p 2.08 × 10⁻⁶; tail depleted), EPoS (50 blocks, 167,501 sites; min p 2.27 × 10⁻⁶; λ = 0.99; no BH hit)',
    'Loomba under the breadth-stratified design (3 blocks, 8,482 sites; min p 1.26 × 10⁻³; λ = 0.82), the initial Loomba carrier-gate run (15 blocks, 133,740 sites; min p 2.08 × 10⁻⁶; λ = 1.25; tail depleted; retained for the block-level diagnostics of Fig. S7), EPoS (50 blocks, 167,501 sites; min p 2.27 × 10⁻⁶; λ = 0.99; no BH hit)')
rep('- **Table S22.** Loomba site-level LMM block diagnostics (15 blocks):',
    '- **Table S22.** Initial Loomba site-level LMM block diagnostics (15 blocks; mean coverage ≥10× carrier gate):')
rep('- **Table S23.** Loomba sensitivity analyses in blocks 103681, 102506 and 102321:',
    '- **Table S23.** Loomba sensitivity analyses (initial carrier-gate run) in blocks 103681, 102506 and 102321:')
rep('- **Table S24.** Label-permutation calibration of the Loomba block-level LMM (1,000 permutations for 103681; 200 each for 102506 and 102321):',
    '- **Table S24.** Label-permutation calibration of the initial Loomba block-level LMM (carrier-gate run; 1,000 permutations for 103681; 200 each for 102506 and 102321):')
rep('the full TSV also records mean null p-value bin fractions in nine bins from p < 10⁻⁴ to p > 0.8.',
    'the full TSV also records mean null p-value bin fractions in nine bins from p < 10⁻⁴ to p > 0.8.\n- **Table S25.** Breadth-stratified Loomba site-level LMM block summary (3 blocks): species, carriers, cases and controls, sites tested, minimum p, sites at p < 0.05 versus expected, median-based λ and trimmed λ.')

open(MS, 'w', encoding='utf-8').write(s)
print('manuscript: replacements', n_rep)

# ---------------- Table S1 -----------------
rows = open(T1, encoding='utf-8').read().rstrip('\n').split('\n')
hdr = rows[0]
new_rows = [hdr]
for r in rows[1:]:
    c = r.split('\t')
    if c[0] == 'Loomba':
        new_rows.append('\t'.join([
            'Loomba',
            'breadth-stratified LMM (same design as Qin/EPoS; 86 subjects, 50 case / 36 control)',
            '3', '8482', '5.895e-06', '0.0012577', '0', '0', '8.5', '231', '424.1', '0.82',
            'GEMMA 0.98.5; kinship per block; covariate mean_cov only (deposited metadata have no age/sex/BMI); '
            'blocks 100033, 102492, 101346; 33 of 522 species carried in >=40 subjects retained >=20 carriers per '
            'group after the median-breadth split; 3 passed within-set site filter (>=12 called per group, call rate '
            '>=75%, >=50 sites).']))
        new_rows.append('\t'.join([
            'Loomba',
            'initial mean_cov>=10x carrier gate (diagnostic; initial design)',
            '15', '133740', '3.739e-07', '2.082e-06', '0', '36', '133.7', '4002', '6687.0', '1.25',
            'Initial Loomba design kept only as the object of the block-level diagnostics (Fig. S7; Tables S22-S24); '
            'carrier-gate site call rate >=50%, >=20 sites and >=20 carriers per block; case:control carrier ratios '
            '1.0-2.5 across blocks; not the primary Loomba result.']))
    else:
        new_rows.append(r)
open(T1, 'w', encoding='utf-8').write('\n'.join(new_rows) + '\n')
print('Table S1 rewritten:', len(new_rows) - 1, 'rows')
