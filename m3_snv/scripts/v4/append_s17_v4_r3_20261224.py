#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""append_s17_v4_r3_20261224.py — append the v4 analysis-layer scripts and seeds
(C19+) to Table S17 (reproducibility manifest). Only appends rows; existing rows
(including earlier release tags/DOIs) are left byte-identical."""
import os

ROOT = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv'
S17 = f'{ROOT}/docs/revision_v4/tables/Table_S17_reproducibility_v4.tsv'

rows = [
    # ---- seeds of the v4 analysis layer
    ("Seeds - v4 canonical reproduction", "Species-level permutation and pair bootstrap (BSE 2,000)",
     "label permutations default_rng(9090); pair bootstrap default_rng(4242 + species index); titration default_rng(20261222) and default_rng(round(f*100000)*31 + d + 7)",
     "scripts/v4/probe_canon_bse2000.py <cohort> <MAT> <META> <COV> <prefix> 20000 (Qin, Loomba, EPoS); 20,000 label permutations; 2,000 multinomial pair-bootstrap resamples; 11 titration levels x 20 draws (species 102438)."),
    ("Seeds - v4 d80 Monte Carlo", "Semi-synthetic null pairs (T, M)",
     "default_rng(9090); 2,000 label permutations per species",
     "scripts/v4/d80_mc.py <cohort> <MAT> <META> <COV> <species.tsv> <out.tsv> 2000; outputs results/v18_20261224/mc/."),
    ("Seeds - v4 coverage-gate sensitivity", "Gate-restricted matched-pair permutation (>=5x, >=10x)",
     "baseline default_rng(9090); gated default_rng(771000 + species_id*10 + gate); filtered-pair variant default_rng(991000 + species_id*10 + gate)",
     "20,000 permutations; gate index 5 = >=5x, 10 = >=10x; scripts/v4/cov_gate_sensitivity.py and cov_gate_pairs_filtered.py."),
    ("Seeds - v4 case-status simulations", "Count-level callability-bias simulation",
     "default_rng(20261224); per-species site subset default_rng(int(species_id))",
     "1,000 replicates per block species, 4,000 sites per species (scripts/v4/case_bias_sim.py). The case-callability quasi-binomial GLMs (Qin, scripts/v4/case_callability_test.py; EPoS, scripts/v4/epos_readshare_case.py) are deterministic (no RNG)."),
    ("Seeds - v4 Loomba permutation and LD thinning", "Block-label permutation and LD-thinned delta_s",
     "loomba_step3_perm.py --seed 20261224 --nperm 1000; ds_ld_thin.py default_rng(20261225 + window_size)",
     "scipy.stats.permutation_test-style label permutation of the 103681 block; window bootstrap B = 2,000; one site per non-overlapping 5-kb or 10-kb window. Figure jitter only: default_rng(1) in scripts/v4/make_figures_v4.py."),
    # ---- command manifest of the v4 analysis layer
    ("Command manifest", "C19 v4 canonical reproduction (BSE 2,000; permutation, pair bootstrap, boundaries, titration)",
     "scripts/v4/probe_canon_bse2000.py <cohort> <MAT> <META> <COV> <prefix> 20000",
     "Run from m3_snv/; outputs results/v18_20261224/canon/<cohort>_species.tsv (3 cohorts); driver scripts/v4/run_probe_v4.sh."),
    ("Command manifest", "C20 Semi-synthetic d80 Monte Carlo (Table S20)",
     "scripts/v4/d80_mc.py <cohort> <MAT> <META> <COV> <species.tsv> <out.tsv> 2000",
     "Outputs results/v18_20261224/mc/d80_mc_<cohort>.tsv; assembled as Table_S20_d80_mc_v4.tsv."),
    ("Command manifest", "C21 v4 re-analysis (meta-analysis, shrinkage, equivalence, Tables S2, S7, S13)",
     "scripts/v4/reanalysis_v4.py",
     "Reads results/v18_20261224/canon/; writes per_species.tsv, meta_dl_species.tsv, shrinkage_per_species.tsv, equivalence_bounds.tsv and Tables S2, S7, S13."),
    ("Command manifest", "C22 Shared-site signed difference delta_s per cohort (Table S18 input)",
     "scripts/v4/shared_site_ds.py <cohort> <MAT> <META> <COV> <shared_species.txt> <out.tsv.gz>",
     "Matched-pair analysis set (MIN_OKCOV=60, caliper 0.25 SD, 1:1); outputs results/v18_20261224/ds/<cohort>_site_ds.tsv.gz."),
    ("Command manifest", "C23 Cross-cohort delta_s concordance (Table S18)",
     "scripts/v4/ds_cross_cohort.py",
     "Reads results/v18_20261224/ds/*_site_ds.tsv.gz; writes ds_cross_cohort.tsv/.json and Table_S18_shared_site_ds.tsv."),
    ("Command manifest", "C24 LD-thinned delta_s concordance (Table S32)",
     "scripts/v4/ds_ld_thin.py <DS_DIR> <DICT> <OUT_DIR> 2000",
     "One site per non-overlapping 5-kb or 10-kb window; window bootstrap B = 2,000; outputs results/v18_20261224/ds_ld_thin/."),
    ("Command manifest", "C25 LD among 102057 candidate sites (Table S21)",
     "scripts/v4/ld_102057_v4.py",
     "Pairwise dosage Pearson r among the ten strongest candidate sites (Qin, 237 primary runs); output results/v18_20261224/ld_102057_v4.tsv."),
    ("Command manifest", "C26 Read-share abundance proxy and Poisson calibration (Tables S19, S28)",
     "scripts/v4/readshare_abundance.py ; scripts/v4/readshare_fit_stats.py",
     "Sums GT-Pro assigned reads per species from raw sites.tsv.gz for the 237 Qin primary runs; decile calibration and dispersion index; outputs results/v18_20261224/readshare/."),
    ("Command manifest", "C27 Coverage-gate sensitivity of the Qin permutation test (Table S26)",
     "scripts/v4/cov_gate_sensitivity.py ; scripts/v4/cov_gate_pairs_filtered.py",
     "Gates >=5x and >=10x species mean coverage; baseline rng stream 9090; outputs results/v18_20261224/cov_gate/."),
    ("Command manifest", "C28 Qin case-callability GLM and count-level bias simulation (Tables S29, S30)",
     "scripts/v4/case_callability_test.py ; scripts/v4/case_bias_sim.py ; scripts/v4/build_tables_s29_s30.py",
     "Quasi-binomial GLM (case + log10 read share + log10 total assigned reads; sample-level dispersion) for 553 species; spline variant; 1,000-replicate simulation (rng 20261224)."),
    ("Command manifest", "C29 EPoS case-callability replication (Table S31)",
     "scripts/v4/epos_readshare_case.py <OUT> ; scripts/v4/build_table_s31_v4.py ; scripts/v4/diag_epos_103990_v4.py <OUT>",
     "Same GLM on 170 EPoS genotyped samples (84 cases / 86 controls) and on the 155 HiSeq 2500 samples; build_table_s31_v4.py writes the 21-column Table_S31_epos_case_callability_v4.tsv and epos_case_s31_summary_v4.json. diag_epos_103990_v4.py reproduces the 103990 fit and writes sample-level leave-one-out and tail-sensitivity diagnostics (diag_103990_epos_v4.json)."),
    ("Command manifest", "C30 Loomba site-level LMM diagnostics (Tables S22-S24, Fig. S7)",
     "scripts/v4/loomba_block_diag.py ; scripts/v4/loomba_step2_missing.py --data <DATA> --out <OUT> ; scripts/v4/loomba_step3_build.py ; scripts/v4/loomba_step3_sens.py ; scripts/v4/loomba_step3_cc.py ; scripts/v4/loomba_step3_perm.py --block 103681 --nperm 1000 ; scripts/v4/loomba_diag_tables.py",
     "GEMMA 0.98.5 (-gk 1 -lmm 1), covariates intercept + species mean coverage; blocks 103681, 102506, 102321; outputs results/v18_20261224/loomba_diag/."),
    ("Command manifest", "C31 Loomba breadth-stratified site-level LMM (Table S25)",
     "scripts/v4/loomba_breadth_probe.py ; scripts/v4/loomba_stage2d_v4.py",
     "Breadth-stratified carrier design (>=20 carriers per group, >=12 called per group, call rate >=0.75, >=50 sites per block); outputs results/v18_20261224/loomba_breadth/."),
    ("Command manifest", "C32 v4 figures",
     "scripts/v4/make_figures_v4.py ; scripts/v4/make_figS3_v4.py ; scripts/v4/make_figS4_v4.py ; scripts/v4/make_figS6_workflow_v4.py ; scripts/v4/extra_make_fig5_v4.py ; scripts/v4/fix_figS5_incident_v4.py ; scripts/v4/make_fig6_v4.py",
     "Run from m3_snv/; outputs docs/revision_v4/figures/fig1-fig6 and figS1-figS7 (PDF + PNG)."),
    ("Command manifest", "C33 v4 document build",
     "scripts/build_manuscript_docx.py <md> ; scripts/build_submission_pdf.py <md> <pdf> ; scripts/add_line_numbers_footer.py ; scripts/build_cover_letter_pdf.py ; scripts/v4/build_supplementary_pdf_v4.py <out.pdf>",
     "Run from m3_snv/; rebuilds the main-text DOCX/PDF, line-numbered DOCX, Cover Letter PDF and Supplementary Materials PDF."),
]

with open(S17, encoding='utf-8') as f:
    txt = f.read()
if 'C19 v4 canonical reproduction' in txt:
    raise SystemExit('already appended')
lines = txt.splitlines()
ncol = len(lines[0].split('\t'))
for r in rows:
    assert len(r) == ncol, (len(r), ncol, r[1])
    for c in r:
        assert '\t' not in c and '\n' not in c
new = '\n'.join(lines + ['\t'.join(r) for r in rows]) + '\n'
with open(S17, 'w', encoding='utf-8') as f:
    f.write(new)
print('appended', len(rows), 'rows; total data rows =', len(lines + rows) - 1)
