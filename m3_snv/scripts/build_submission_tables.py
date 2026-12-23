"""Build Table S1-S3 for the M3-A submission package."""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy.stats import spearmanr, chi2, binomtest
from statsmodels.stats.multitest import multipletests

R = Path(__file__).resolve().parents[1]
OUT = R / 'docs' / 'submission' / 'tables'
OUT.mkdir(parents=True, exist_ok=True)

# taxonomy short names
tx = pd.read_csv(R / 'results/qin_v1/lmm/species_taxonomy_ext.tsv', sep='\t',
                 header=None, names=['genome', 'species', 'tax'], dtype=str)
tx['short'] = tx['tax'].str.split(';').str[-1].str.replace('s__', '', regex=False)
name_map = (tx[tx['species'].notna()]
            .drop_duplicates('species')
            .set_index('species')['short'].to_dict())


def short(sid):
    n = name_map.get(str(sid), '')
    return n if n else 'unclassified (no GTDB species name)'


q = pd.read_csv(R / 'results/qin_v1/lmm/fst_probe/qin20k_summary.tsv', sep='\t', dtype={'species': str})
e = pd.read_csv(R / 'results/qin_v1/lmm/fst_probe/epos20k_summary.tsv', sep='\t', dtype={'species': str})
l = pd.read_csv(R / 'results/qin_extra_20261222/loomba20k_summary.tsv', sep='\t', dtype={'species': str})
call = pd.read_csv(R / 'results/qin_v4/site_callable_per_species.tsv', sep='\t', dtype={'species': str})
blk = pd.read_csv(R / 'results/qin_v4/blocks_summary.tsv', sep='\t', dtype={'species': str})

for d in (q, e, l):
    d['q_BH'] = multipletests(d['perm_p'], method='fdr_bh')[1]

# ---------------- Table S1 ----------------
rows = []
for cohort, d in [('Qin', q), ('EPoS', e), ('Loomba', l)]:
    dd = d.merge(call[['species', 'median', 'p25', 'p75']], on='species', how='left')
    if cohort == 'Qin':
        dd = dd.merge(blk[['species', 'sites_tested']], on='species', how='left')
    for _, r in dd.sort_values('perm_p').iterrows():
        rows.append({
            'cohort': cohort,
            'species_id': r['species'],
            'species_name': short(r['species']),
            'sites_used': int(r['sites_used']) if pd.notna(r['sites_used']) else (
                int(r['sites_tested']) if 'sites_tested' in r and pd.notna(r['sites_tested']) else ''),
            'matched_pairs': int(r['matched_pairs']) if pd.notna(r['matched_pairs']) else '',
            'T_obs': round(float(r['T_obs']), 6) if pd.notna(r['T_obs']) else '',
            'perm_p': round(float(r['perm_p']), 5),
            'q_BH': round(float(r['q_BH']), 4),
            'qin_callable_median_n': r['median'] if pd.notna(r.get('median', np.nan)) else '',
            'qin_callable_p25': r['p25'] if pd.notna(r.get('p25', np.nan)) else '',
            'qin_callable_p75': r['p75'] if pd.notna(r.get('p75', np.nan)) else '',
        })
s1 = pd.DataFrame(rows)
s1.to_csv(OUT / 'Table_S1_per_species_three_cohorts.tsv', sep='\t', index=False)

# ---------------- Table S2 ----------------
def lambda_gc(p):
    p = np.asarray(p, float)
    p = p[(p > 0) & (p < 1)]
    return float(np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1))


q4 = pd.read_csv(R / 'results/qin_v4/lmm_results.tsv', sep='\t')
lp = pd.read_csv(R / 'results/loomba_v1/lmm/lmm_results.tsv', sep='\t')
q1 = pd.read_csv(R / 'results/qin_v1/lmm/lmm_results.tsv', sep='\t')
ep = pd.read_csv(R / 'results/epos_lmm_20261222/lmm_results.tsv', sep='\t')
q1p = q1['p_wald'].dropna()


def site_row(cohort, design, blocks, sites, pv, note):
    pv = np.asarray(pv, float)
    thr = 0.05 / len(pv)
    return {
        'cohort': cohort, 'design': design, 'blocks': blocks, 'sites_tested': len(pv),
        'bonferroni_threshold': float(f'{thr:.3e}'),
        'min_p': float(f'{pv.min():.3e}'),
        'n_bonferroni_hits': int((pv <= thr).sum()),
        'n_p_lt_1e-3': int((pv < 1e-3).sum()),
        'expected_p_lt_1e-3': round(0.001 * len(pv), 1),
        'n_p_lt_0.05': int((pv < 0.05).sum()),
        'expected_p_lt_0.05': round(0.05 * len(pv), 1),
        'lambda_median_chi2': round(lambda_gc(pv), 2),
        'note': note,
    }


s2 = pd.DataFrame([
    site_row('Qin', 'breadth-stratified LMM (final, v4)', 27, 31196, q4['p_wald'],
             'VIF/kinship per block; 3 species pass species-level Bonferroni (see Table S1).'),
    site_row('EPoS', 'breadth-stratified LMM (same design as Qin v4)', 50, 167501, ep['p_wald'],
             'GEMMA covariate = mean_cov only (deposited metadata has no age/sex/BMI); lambda 0.99.'),
    site_row('Loomba', 'breadth-stratified LMM', 15, 133740, lp['p_wald'],
             'tail depleted vs null (mean-imputation attenuation); bulk lambda 1.25.'),
    site_row('Qin', 'mean_cov>=10x gate (incident, v1; superseded)', 49, len(q1p), q1p,
             'spurious: carrier-composition bias (Fig. S2). Excluded from all conclusions.'),
])
s2.to_csv(OUT / 'Table_S2_site_level_summary.tsv', sep='\t', index=False)

# ---------------- Table S3 ----------------
top8 = q.nsmallest(8, 'perm_p').copy()
rows = []
for _, r in top8.iterrows():
    ee = e.loc[e.species == r['species'], 'perm_p']
    ll = l.loc[l.species == r['species'], 'perm_p']
    rows.append({
        'species_id': r['species'], 'species_name': short(r['species']),
        'qin_p': round(float(r['perm_p']), 5), 'qin_q_BH': round(float(r['q_BH']), 4),
        'epos_p': round(float(ee.iloc[0]), 5) if len(ee) else 'not testable',
        'loomba_p': round(float(ll.iloc[0]), 5) if len(ll) else 'not testable',
    })
A = pd.DataFrame(rows)

rows = []
for (na, a), (nb, b) in [(('Qin', q), ('EPoS', e)), (('Qin', q), ('Loomba', l)), (('Loomba', l), ('EPoS', e))]:
    m = a.merge(b, on='species', suffixes=('_1', '_2'))
    rho = spearmanr(m['perm_p_1'], m['perm_p_2'])
    t1 = set(a.nsmallest(10, 'perm_p')['species'])
    t2 = set(b.nsmallest(10, 'perm_p')['species'])
    rows.append({'pair': f'{na}-{nb}', 'n_shared_species': len(m),
                 'spearman_rho': round(float(rho.statistic), 2),
                 'spearman_p': round(float(rho.pvalue), 3),
                 'top10_overlap': len(t1 & t2),
                 'n_both_p_lt_0.05': int(((m['perm_p_1'] < 0.05) & (m['perm_p_2'] < 0.05)).sum())})
B = pd.DataFrame(rows)

rows = []
for cohort, d in [('Qin', q), ('EPoS', e), ('Loomba', l)]:
    rows.append({
        'cohort': cohort, 'species_tested': len(d),
        'n_p_lt_0.05': int((d['perm_p'] < 0.05).sum()),
        'expected_p_lt_0.05': round(0.05 * len(d), 1),
        'fold_nominal_excess': round((d['perm_p'] < 0.05).sum() / (0.05 * len(d)), 1),
        'binomial_p_gt_expected': float(binomtest(int((d['perm_p'] < 0.05).sum()), len(d), 0.05, alternative='greater').pvalue),
        'bonferroni_threshold': float(f'{0.05 / len(d):.2e}'),
        'n_bonferroni_hits': int((d['perm_p'] <= 0.05 / len(d)).sum()),
        'min_p': float(f"{d['perm_p'].min():.4f}"),
        'min_q_BH': float(f"{d['q_BH'].min():.3f}"),
        'n_fdr_le_0.05': int((d['q_BH'] <= 0.05).sum()),
    })
C = pd.DataFrame(rows)
C['binomial_p_gt_expected'] = C['binomial_p_gt_expected'].map(lambda x: f'{x:.2e}')

with pd.ExcelWriter(OUT / 'Table_S3_cross_cohort_replication.xlsx') as xw:
    A.to_excel(xw, sheet_name='A_Qin_top8_vs_replication', index=False)
    B.to_excel(xw, sheet_name='B_pairwise_concordance', index=False)
    C.to_excel(xw, sheet_name='C_cohort_summary', index=False)

print('S1 rows', len(s1), '| S2 rows', len(s2))
print(A.to_string(index=False))
print(B.to_string(index=False))
print(C.to_string(index=False))
print('written to', OUT)
