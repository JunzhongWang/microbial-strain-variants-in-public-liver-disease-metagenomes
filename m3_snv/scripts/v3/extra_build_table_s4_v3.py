#!/usr/bin/env python3
# extra_build_table_s4_v3.py — Table S4 (v3, 237 unique subjects / 31 species / 32 blocks)
import os, sys, json
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
import pandas as pd
from extra_common import BASE

EXTRA = os.path.join(BASE, 'results/v3_20261223/diag')
OLD = os.path.join(BASE, 'results/qin_extra_20261222')
OUT = os.path.join(BASE, 'docs/submission/tables/Table_S4_extra_analyses.tsv')

rows = []
# 1 positive titration (237)
t = pd.read_csv(os.path.join(EXTRA, 'qin_positive_titration.tsv'), sep='\t')
info = json.load(open(os.path.join(EXTRA, 'qin_positive_titration.json')))
t2 = t[t.n_sites_injected == 2].iloc[0]
t4 = t[t.n_sites_injected == 4].iloc[0]
t100 = t[t.detection_frac_p05 >= 1.0].sort_values('n_sites_injected').iloc[0]
rows.append(dict(analysis='Positive-control titration', question='Detection boundary of species-level T',
                 subset='Qin species 102438, 4,000 sites, 237 unique subjects (123/114); all-sample design',
                 n='1-1,600 sites injected, 20 draws', metric='min injected sites detected (p<0.05 in 100% of 20 draws)',
                 value=f"{int(t100.n_sites_injected)} sites ({100*t100.frac_injected:.2f}%); delta_f={t100.delta_f_median:.3f}",
                 details=f"first 100% level; 2 sites {int(round(t2.detection_frac_p05*20))}/20; 4 sites {int(round(t4.detection_frac_p05*20))}/20; null 95% delta_f={info['null_p95_delta_f']:.3f}; baseline delta_f={np.sqrt(info['T_before']):.3f}",
                 source='v3_20261223/diag/qin_positive_titration.tsv'))
rows.append(dict(analysis='Positive-control titration', question='Detection boundary of species-level T',
                 subset='Qin species 102438', n='400 sites (10%)', metric='T / delta_f',
                 value=f"T={t[t.n_sites_injected==400].T_median.iloc[0]:.4f}, delta_f={t[t.n_sites_injected==400].delta_f_median.iloc[0]:.3f}",
                 details='100% detection at 10% injection', source='v3_20261223/diag/qin_positive_titration.tsv'))
# 2 covariate adjust
c = pd.read_csv(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.tsv'), sep='\t', dtype={'species': str})
cj = json.load(open(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.json')))
alpha = 0.05 / len(c)
bp_u = c[c.p_unstrat_20k < alpha].species.tolist()
bp_s = c[c.p_stratified_cov_20k < alpha].species.tolist()
rows.append(dict(analysis='Covariate-adjusted permutation', question='Does age/sex/BMI explain species-level T?',
                 subset='Qin, 1:1 abundance-matched subsets, 20k within-stratum permutations',
                 n=f'{len(c)} species', metric='nominal p<0.05 unstratified -> stratified; Spearman rho',
                 value=f"{cj['n_p_unstrat_lt05']} -> {cj['n_p_strat_lt05']}; rho={cj['spearman_p']}",
                 details=f'Bonferroni pass: {len(bp_u)} -> {len(bp_s)} ({",".join(bp_s)})',
                 source='v3_20261223/diag/qin_covariate_adjusted_20k.tsv'))
# 3 Loomba 20k (unchanged)
l = pd.read_csv(os.path.join(OLD, 'loomba20k_summary.tsv'), sep='\t', dtype={'species': str})
rows.append(dict(analysis='Loomba 20,000 permutations', question='Uniform permutation resolution',
                 subset='Loomba 2017 (86), 69 species', n='69 species', metric='nominal p<0.05; min p; min BH q',
                 value=f"6/69; {l.perm_p.min():.4f}; q=0.217",
                 details='no Bonferroni hit (alpha 7.25e-4)', source='results/qin_extra_20261222/loomba20k_summary.tsv'))
# 4 EPoS batch
bj = json.load(open(os.path.join(OLD, 'epos_batch_summary_analysis.json')))
rows.append(dict(analysis='EPoS batch-structure test', question='Is EPoS nominal excess a technical artifact?',
                 subset='EPoS; canonical 203 vs HiSeq-only vs within-run-block pairs',
                 n=f"canonical 203; HiSeq {bj['hiseq']['n_tested']}; same-block {bj['sameblock']['n_tested']}",
                 metric='nominal p<0.05 (expected)',
                 value=f"canonical {bj['canon_nominal']} -> HiSeq-only {bj['hiseq']['nominal']} ({bj['hiseq']['n_tested']*0.05:.1f}) -> same-block {bj['sameblock']['nominal']} ({bj['sameblock']['n_tested']*0.05:.1f})",
                 details=f"canonical vs HiSeq rho T={bj.get('rho_T_canon_vs_hiseq')}; T vs block-discordant frac rho={bj.get('rho_T_vs_disc_block_frac')}",
                 source='results/qin_extra_20261222/epos_batch_summary_analysis.json'))
# 5 EPoS LMM
el = pd.read_csv(os.path.join(BASE, 'results/epos_lmm_20261222/lmm_results.tsv'), sep='\t', dtype={'species': str})
pv = el.p_wald.values
from scipy.stats import chi2
lam = float(np.median(chi2.isf(pv[~np.isnan(pv)], 1)) / chi2.ppf(0.5, 1))
rows.append(dict(analysis='EPoS site-level LMM', question='Close the site-level design asymmetry',
                 subset='EPoS breadth-stratified LMM, covariate mean_cov',
                 n=f'{el.species.nunique()} blocks / {len(el):,} sites', metric='Bonferroni hits; min p; lambda',
                 value=f"0; {np.nanmin(pv):.3e}; {lam:.3f}",
                 details=f"alpha={0.05/len(el):.3e}; nominal p<0.05 {int((pv<0.05).sum()):,} vs {0.05*len(el):,.0f} expected",
                 source='results/epos_lmm_20261222/lmm_results.tsv'))
# 6 Qin batch structure + split-half
qb = json.load(open(os.path.join(EXTRA, 'qin_batch_structure.json')))
qs = json.load(open(os.path.join(EXTRA, 'qin_splits_summary.json')))
rows.append(dict(analysis='Qin technical structure', question='Is there demonstrable batch structure confounding outcome?',
                 subset='Qin 2014 unique subjects (n=237, primary run per subject)', n='237',
                 metric='run-number AUC; block chi2 p; prefix-outcome crosstab',
                 value=f"AUC={qb['run_auc']:.3f}; p={qb['block_chi2_p']:.2e}",
                 details=f"HD/HV all controls; LD/LV all cases; median run control {qb['run_median_ctrl']} vs case {qb['run_median_case']}",
                 source='v3_20261223/diag/qin_batch_structure.json'))
t8 = qs['split_half_top8_mean_n_A_p05_B_p05_A&B_p05_dirconc']
rows.append(dict(analysis='Qin split-half reproducibility', question='Are Qin nominal signals stable within the cohort?',
                 subset='32 blocks, matched pairs randomly split in half, 20 splits, 2k permutations per half',
                 n='32 blocks x 20 splits', metric='mean Spearman rho(T_A,T_B); sign concordance',
                 value=f"rho={qs['split_half_mean_spearman_T']:.2f}; {100*qs['split_half_mean_sign_concordance']:.0f}%",
                 details=f"top8 nominal p<0.05 in A {100*t8[1]/8:.0f}%, B {100*t8[2]/8:.0f}%; direction concordant in {t8[3]:.1f}/8",
                 source='v3_20261223/diag/qin_splits_summary.json'))
# 7 Discovery/Validation
sv = pd.read_csv(os.path.join(EXTRA, 'qin_split_discovery_validation.tsv'), sep='\t', dtype={'species': str})
rows.append(dict(analysis='Qin Discovery vs Validation', question='Does the designed validation subset reproduce signals?',
                 subset='Discovery (181: 98/83) vs Validation (56: 25/31); abundance-matched; 20k',
                 n=f"32 blocks Discovery; {qs['n_species_validation_any']} species Validation testable",
                 metric='Validation testable species; same-species hits in both subsets',
                 value=f"Validation: 0/32 testable (>=20 matched pairs); 0 same-species hits in both",
                 details='Validation subset coverage imbalance (cases>controls) prevents matching for all species',
                 source='v3_20261223/diag/qin_split_discovery_validation.tsv'))
df = pd.DataFrame(rows)
df.to_csv(OUT, sep='\t', index=False)
print('written', OUT, len(df), 'rows')
