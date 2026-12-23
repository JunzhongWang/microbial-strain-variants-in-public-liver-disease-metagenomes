#!/usr/bin/env python3
# extra_build_table_s4.py — 汇总五项补充分析为 Table S4（长表：一项分析一行或多行）
import os, sys, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from extra_common import BASE, EXTRA

OUT = os.path.join(BASE, 'docs/submission/tables/Table_S4_extra_analyses.tsv')


def main():
    rows = []
    # 1 positive titration
    t = pd.read_csv(os.path.join(EXTRA, 'qin_positive_titration.tsv'), sep='\t')
    info = json.load(open(os.path.join(EXTRA, 'qin_positive_titration.json')))
    t05 = t.iloc[0]
    t2 = t.iloc[1]
    rows.append(dict(analysis='Positive-control titration', question='Detection boundary of species-level T',
                     subset='Qin species 102438, 4,000 sites, 308 samples',
                     n='1-1,600 sites injected', metric='min injected sites detected (p<0.05 in 100% of 20 draws)',
                     value=f"{int(t2.n_sites_injected)} sites ({100*t2.frac_injected:.2f}%); delta_f={t2.delta_f_median:.3f}",
                     details=f"null 95% delta_f={info['null_p95_delta_f']:.3f}; baseline delta_f={np.sqrt(info['T_before']):.3f}; 1 site 65% detected",
                     source='qin_positive_titration.tsv'))
    rows.append(dict(analysis='Positive-control titration', question='Detection boundary of species-level T',
                     subset='Qin species 102438', n='400 sites (10%)', metric='T / delta_f (old control)',
                     value=f"T={t[t.n_sites_injected==400].T_median.iloc[0]:.4f}, delta_f={t[t.n_sites_injected==400].delta_f_median.iloc[0]:.3f}",
                     details='old control 0.0763 reproduced', source='qin_positive_titration.tsv'))
    # 2 covariate adjust
    c = pd.read_csv(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.tsv'), sep='\t', dtype={'species': str})
    cj = json.load(open(os.path.join(EXTRA, 'qin_covariate_adjusted_20k.json')))
    rows.append(dict(analysis='Covariate-adjusted permutation', question='Does age/sex/BMI explain species-level T?',
                     subset='Qin, 1:1 abundance-matched subsets, 20k within-stratum permutations',
                     n=f'{len(c)} species', metric='nominal p<0.05 unstratified -> stratified; Spearman rho',
                     value=f"{int((c.p_unstrat_20k<0.05).sum())} -> {int((c.p_stratified_cov_20k<0.05).sum())}; rho={cj['spearman_p']}",
                     details='Bonferroni pass: 2 -> 1 (101378 only); age SMD 0.57-0.86, BMI 0.29-0.69; sex balanced',
                     source='qin_covariate_adjusted_20k.tsv'))
    # 3 Loomba 20k
    l = pd.read_csv(os.path.join(EXTRA, 'loomba20k_summary.tsv'), sep='\t', dtype={'species': str})
    rows.append(dict(analysis='Loomba 20,000 permutations', question='Uniform permutation resolution',
                     subset='Loomba 2017 (86), 69 species', n='69 species', metric='nominal p<0.05; min p; min BH q',
                     value=f"6/69; {l.perm_p.min():.4f}; q={0.217}",
                     details='no Bonferroni hit (alpha 7.25e-4); Qin-Loomba rho -0.27', source='loomba20k_summary.tsv'))
    # 4 EPoS batch
    bj = json.load(open(os.path.join(EXTRA, 'epos_batch_summary_analysis.json')))
    rows.append(dict(analysis='EPoS batch-structure test', question='Is EPoS nominal excess a technical artifact?',
                     subset='EPoS; canonical 170 vs HiSeq-only vs within-run-block pairs',
                     n=f"canonical 203; HiSeq {bj['hiseq']['n_tested']}; same-block {bj['sameblock']['n_tested']}",
                     metric='nominal p<0.05 (expected)',
                     value=f"canonical {bj['canon_nominal']} (10.2) -> HiSeq-only {bj['hiseq']['nominal']} ({bj['hiseq']['n_tested']*0.05:.1f}) -> same-block {bj['sameblock']['nominal']} ({bj['sameblock']['n_tested']*0.05:.1f})",
                     details=f"canonical vs HiSeq rho T={bj.get('rho_T_canon_vs_hiseq')}; T vs block-discordant frac rho={bj.get('rho_T_vs_disc_block_frac')}",
                     source='epos_batch_summary_analysis.json'))
    # 5 EPoS LMM
    el = pd.read_csv(os.path.join(BASE, 'results/epos_lmm_20261222/lmm_results.tsv'), sep='\t', dtype={'species': str})
    pv = el.p_wald.values
    rows.append(dict(analysis='EPoS site-level LMM', question='Close the site-level design asymmetry',
                     subset='EPoS breadth-stratified LMM (same as Qin v4), covariate mean_cov',
                     n=f'{el.species.nunique()} blocks / {len(el):,} sites', metric='Bonferroni hits; min p; lambda',
                     value=f"0; {np.nanmin(pv):.3e}; 0.994",
                     details=f"alpha={0.05/len(pv):.3e}; nominal p<0.05 {int((pv<0.05).sum()):,} vs {0.05*len(pv):,.0f} expected",
                     source='results/epos_lmm_20261222/lmm_results.tsv'))
    # 6 Qin batch structure + split-half
    qb = json.load(open(os.path.join(EXTRA, 'qin_batch_structure.json')))
    qs = json.load(open(os.path.join(EXTRA, 'qin_splits_summary.json')))
    rows.append(dict(analysis='Qin technical structure', question='Is there demonstrable batch structure confounding outcome?',
                     subset='Qin 2014 metadata (n=314)', n='314',
                     metric='run-number AUC; block chi2 p; prefix-outcome crosstab',
                     value=f"AUC={qb['run_auc']:.3f}; p={qb['block_chi2_p']:.2e}",
                     details='HD/HV all controls; LD/LV all cases; median run control 527077 vs case 528296',
                     source='qin_batch_structure.json'))
    rows.append(dict(analysis='Qin split-half reproducibility', question='Are Qin nominal signals stable within the cohort?',
                     subset='27 species, matched pairs randomly split in half, 20 splits, 2k permutations per half',
                     n='27 species x 20 splits', metric='mean Spearman rho(T_A,T_B); sign concordance',
                     value=f"rho={qs['split_half_mean_spearman_T']:.2f}; {100*qs['split_half_mean_sign_concordance']:.0f}%",
                     details='top8 nominal p<0.05 in A 42.5%, B 38.8%, both 11.9%',
                     source='qin_splits_summary.json'))
    # 7 Discovery/Validation
    rows.append(dict(analysis='Qin Discovery vs Validation', question='Does the designed validation subset reproduce signals?',
                     subset='Discovery (232 genotyped) vs Validation (76 genotyped); abundance-matched; 20k',
                     n='27 species Discovery; 5 species Validation testable',
                     metric='Validation testable species; p<0.05 in both subsets',
                     value='Validation: 5/27 testable (>=20 pairs); 0 same-species hits in both',
                     details='Validation subset coverage imbalance (cases>controls) prevents matching for 22/27 species',
                     source='qin_split_discovery_validation.tsv'))
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep='\t', index=False)
    print('written', OUT, len(df), 'rows')


if __name__ == '__main__':
    main()
