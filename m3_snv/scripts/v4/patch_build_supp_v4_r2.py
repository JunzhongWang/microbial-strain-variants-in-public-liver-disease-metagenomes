#!/usr/bin/env python3
"""patch_build_supp_v4_r2.py — supplement builder fixes for R2 P0 items."""
p = '/Users/junzhongwang/WorkBuddy/2026-11-09-13-06-57/liver-mb-project/m3_snv/scripts/v4/build_supplementary_pdf_v4.py'
s = open(p).read()


def rep(a, b, n=1):
    global s
    assert s.count(a) == n, (s.count(a), a[:100])
    s = s.replace(a, b)


# TOC strings: remove version labels
rep('"Figure S1. Site-level QQ plots (Qin v3, Loomba, EPoS)"', '"Figure S1. Site-level QQ plots (Qin, Loomba, EPoS)"')
rep('"Figure S5. The v1 selection-bias incident"', '"Figure S5. The first-run selection-bias incident"')
rep('"Table S1. Site-level association results: Qin v3, EPoS, Loomba, and the superseded Qin v1 run"',
    '"Table S1. Site-level association results: Qin, EPoS, Loomba, and the superseded first-run Qin analysis"')

# helper: compact display of numeric cells (for S3 xlsx sheets)
helper = '''

def pretty_cell(c):
    if c is None:
        return ""
    if isinstance(c, bool):
        return str(c)
    if isinstance(c, (int,)):
        return str(c)
    if isinstance(c, float):
        if c != c:
            return ""
        if abs(c - round(c)) < 1e-9:
            return str(int(round(c)))
        if c != 0 and abs(c) < 1e-3:
            return "%.2e" % c
        return "%.4g" % c
    return str(c)


def fmt_sheet(vals):
    return [[pretty_cell(c) for c in r] for r in vals]


def blank_nan(rows, toks=("nan", "NaN", "None", "")):
    out = []
    for r in rows:
        out.append(["" if str(c).strip() in toks else c for c in r])
    return out
'''
rep('\ndef tsv(path):', helper + '\ndef tsv(path):')

# Table S3 sheets: apply pretty formatting
rep('''        vals = [r for r in vals if any(str(c).strip() for c in r)]
        if not vals:
            continue''',
    '''        vals = [r for r in vals if any(str(c).strip() for c in r)]
        if not vals:
            continue
        vals = fmt_sheet(vals)''')

# Table S8: fmt floats/p
rep('''    story.append(make_grid(h8, rows8, LW, para=True, font_size=6.4))''',
    '''    rows8 = fmt_rows(rows8, {2: ("f", "%.3f"), 3: ("p", None), 9: ("f", "%.1f")})
    story.append(make_grid(h8, rows8, LW, para=True, font_size=6.4))''')

# Table S12: integer species count, blank NaN
rep('''        rows12 = fmt_rows(rows12, {4: ("f", "%.1f"), 5: ("f", "%.0f"), 6: ("f", "%.0f"), 7: ("f", "%.0f"),''',
    '''        rows12 = fmt_rows(rows12, {4: ("f", "%.0f"), 5: ("f", "%.0f"), 6: ("f", "%.0f"), 7: ("f", "%.0f"),''')
rep('''                                   17: ("p", None), 18: ("p", None), 19: ("p", None), 20: ("p", None),
                                   21: ("p", None)})
        story.append(make_grid(h12, rows12, LW, para=True, font_size=5.6))''',
    '''                                   17: ("p", None), 18: ("p", None), 19: ("p", None), 20: ("p", None),
                                   21: ("p", None)})
        rows12 = blank_nan(rows12)
        story.append(make_grid(h12, rows12, LW, para=True, font_size=5.6))''')

# Table S14: add BH q columns and formatting
rep('''    h14, rows14 = tsv_subset(TP("Table_S14_severity_gradient_v4.tsv"),
                             ["species", "n_sites_tested", "n_site_p05", "expected_p05", "min_site_p",
                              "agg_rho_meld", "agg_p_meld", "agg_rho_cp", "agg_p_cp", "cp_bc_minus_a", "cp_p"])
    story.append(make_grid(h14, rows14, LW, para=False, font_size=6.2))''',
    '''    h14, rows14 = tsv_subset(TP("Table_S14_severity_gradient_v4.tsv"),
                             ["species", "n_sites_tested", "n_site_p05", "expected_p05", "min_site_p",
                              "agg_rho_meld", "agg_p_meld", "agg_rho_cp", "agg_p_cp", "cp_bc_minus_a", "cp_p",
                              "q_BH_p_meld", "q_BH_p_cp", "q_BH_cp_p"])
    h14 = h14 + ["q BH MELD", "q BH CP", "q BH CP p"]
    rows14 = fmt_rows(rows14, {4: ("p", None), 5: ("f", "%.3f"), 6: ("p", None), 7: ("f", "%.3f"),
                               8: ("p", None), 9: ("f", "%.3f"), 10: ("p", None),
                               11: ("f", "%.3g"), 12: ("f", "%.3g"), 13: ("f", "%.3g")})
    story.append(make_grid(h14, rows14, LW, para=False, font_size=5.6))''')

# Table S15: k integer
rep('''    h15, rows15 = tsv(TP("Table_S15_taxonomy_v4.tsv"))
    story.append(make_grid(h15, rows15, LW, para=False, font_size=5.8))''',
    '''    h15, rows15 = tsv(TP("Table_S15_taxonomy_v4.tsv"))
    rows15 = fmt_rows(rows15, {5: ("f", "%.0f")})
    story.append(make_grid(h15, rows15, LW, para=False, font_size=5.8))''')

# Table S30: add phi column
rep('''    hdr30 = ["species", "eligible sites", "samples with reads", "OR case", "p", "q (BH)",
             "OR per 10x share", "OR case (spline)", "p (spline)"]''',
    '''    hdr30 = ["species", "eligible sites", "samples with reads", "OR case", "p", "q (BH)", "phi",
             "OR per 10x share", "OR case (spline)", "p (spline)"]''')

open(p, 'w').write(s)
print('patched', p)
