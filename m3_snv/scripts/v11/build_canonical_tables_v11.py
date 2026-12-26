#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Build a supplement-numbered, 1:1 canonical table set for the v5 deliverable.

Source files are NOT modified and the supplementary PDF is NOT rebuilt.
Outputs: docs/revision_v11/tables_canonical/ + Table_number_map.tsv
2026-12-25 (v5 deliverable table-naming normalisation)

2026-12-25 19:4x: Table S3 is delivered as three TSVs (S03A/S03B/S03C) read
from the three sheets of the legacy xlsx, matching the A/B/C panels printed
in the supplement (same treatment as S11A/S11B).
"""
import os, csv, hashlib, shutil, sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
TAB_V8 = os.path.join(ROOT, "docs", "revision_v11", "tables")
TAB_SUB = os.path.join(ROOT, "docs", "submission", "tables")
OUT = os.path.join(ROOT, "docs", "revision_v11", "tables_canonical")
OUT_ARCH = os.path.join(ROOT, "docs", "revision_v11", "tables_canonical_archived")

# (supplement label, canonical file, source file, source dir, status, sheet)
MAP = [
    ("S5",  "Table_S05_site_level_association.tsv",            "Table_S1_site_level_summary_v4.tsv",          "v5",  "printed", ""),
    ("S10",  "Table_S10_per_species_callability.tsv",           "Table_S2_per_species_three_cohorts_v4.tsv",   "v5",  "printed", ""),
    ("S11",  "Table_S11_cross_cohort_replication.xlsx",         "Table_S3_cross_cohort_replication.xlsx",      "sub", "printed (3 sheets)", ""),
    ("S13",  "Table_S13_supplementary_analyses_summary.tsv",    "Table_S4_extra_analyses.tsv",                 "sub", "printed (first-submission no. S4)", ""),
    ("S12",  "Table_S12_abundance_positive_control_qin.tsv",    "Table_S17_abundance_positive_control_qin.tsv","sub", "printed (first-submission no. S17)", ""),
    ("S14",  "Table_S14_qin_run_vs_unique_subject.tsv",         "Table_S16_qin_unique_sample_sensitivity.tsv", "sub", "printed (first-submission no. S16)", ""),
    ("S17",  "Table_S17_meta_three_cohort.tsv",                 "Table_S7_meta_three_cohort_v4.tsv",           "v5",  "printed", ""),
    ("S29",  "Table_S29_candidate_102057_annotation.tsv",       "Table_S7_candidate_annotation.tsv",           "sub", "printed (first-submission no. S7)", ""),
    ("S28",  "Table_S28_species_102057_annotation.tsv",         "Table_S10_102057_candidate.tsv",              "sub", "printed (first-submission no. S10)", ""),
    ("S20", "Table_S20_species_inclusion_threshold.tsv",       "Table_S10_threshold_sensitivity_v4.tsv",      "v5",  "printed", ""),
    ("S23A", "Table_S23A_sensitivity_layers_summary.tsv",      "Table_S9a_robustness_summary.tsv",            "v5",  "printed (part A; first-submission no. S9a)", ""),
    ("S23B", "Table_S23B_sensitivity_layers_candidates.tsv",   "Table_S9b_robustness_candidates.tsv",         "sub", "printed (part B; first-submission no. S9b)", ""),
    ("S24", "Table_S24_matching_scheme_sensitivity.tsv",       "Table_S14_matching_sensitivity.tsv",          "sub", "printed (first-submission no. S14)", ""),
    ("S25", "Table_S25_shrinkage_summary.tsv",                 "Table_S13_shrinkage_summary_v4.tsv",          "v5",  "printed (3-row summary; full per-species TSV archived as Table S25)", ""),
    ("S25", "Table_S25_shrinkage_per_species_archived.tsv",    "Table_S13_shrinkage_v4.tsv",                  "v5",  "archived TSV only (full per-species; cited in main text as archived Table S25 TSV)", ""),
    ("S26", "Table_S26_severity_gradient_qin.tsv",             "Table_S14_severity_gradient_v4.tsv",          "v5",  "printed", ""),
    ("S27", "Table_S27_taxonomy.tsv",                          "Table_S15_taxonomy_v4.tsv",                   "v5",  "printed", ""),
    ("S31", "Table_S31_minimum_reporting_items.tsv",           "Table_S15_minimum_reporting.tsv",             "v5",  "printed (first-submission no. S15)", ""),
    ("S32", "Table_S32_reproducibility_manifest.tsv",          "Table_S17_reproducibility_v4.tsv",            "v5",  "printed (C01-C33 analysis commands; draft change log archived)", ""),
    ("S18", "Table_S18_shared_site_ds.tsv",                    "Table_S18_shared_site_ds.tsv",                "v5",  "printed", ""),
    ("S2", "Table_S02_readshare_callability.tsv",             "Table_S19_readshare_callability.tsv",         "v5",  "printed", ""),
    ("S15", "Table_S15_delta80_monte_carlo.tsv",               "Table_S20_d80_mc_v4.tsv",                     "v5",  "printed", ""),
    ("S30", "Table_S30_ld_top_sites.tsv",                      "Table_S21_ld_top_sites_v4.tsv",               "v5",  "printed", ""),
    ("S7", "Table_S07_loomba_block_diagnostics.tsv",          "Table_S22_loomba_block_diag_v4.tsv",          "v5",  "printed", ""),
    ("S8", "Table_S08_loomba_sensitivity.tsv",                "Table_S23_loomba_sensitivity_v4.tsv",         "v5",  "printed", ""),
    ("S9", "Table_S09_loomba_permutation.tsv",                "Table_S24_loomba_permutation_v4.tsv",         "v5",  "printed", ""),
    ("S6", "Table_S06_loomba_breadth_blocks.tsv",             "Table_S25_loomba_breadth_blocks_v4.tsv",      "v5",  "printed", ""),
    ("S21", "Table_S21_coverage_gate_sensitivity.tsv",         "Table_S26_coverage_gate_v4.tsv",              "v5",  "printed", ""),
    ("S22", "Table_S22_intermediate_dosage.tsv",               "Table_S27_intermediate_dosage_v4.tsv",        "v5",  "printed", ""),
    ("S1", "Table_S01_readshare_poisson_fit.tsv",             "Table_S28_readshare_fit_v4.tsv",              "v5",  "printed", ""),
    ("S16", "Table_S16_titration_counts.tsv",                  "Table_S29_titration_counts_v4.tsv",           "v5",  "printed", ""),
    ("S3", "Table_S03_case_callability_qin.tsv",              "Table_S30_case_callability_v4.tsv",           "v5",  "printed", ""),
    ("S4", "Table_S04_case_callability_epos.tsv",             "Table_S31_epos_case_callability_v4.tsv",      "v5",  "printed", ""),
    ("S19", "Table_S19_ds_ld_thinned.tsv",                     "Table_S32_ds_ld_thin_v4.tsv",                 "v5",  "printed", ""),
]

# S3 panels: the legacy three-sheet xlsx is split into A/B/C TSVs
S3_SPLIT = [
    ("S11A", "Table_S11A_qin_top8_replication.tsv",  "A_Qin_top8_vs_replication", "printed (panel A; first-submission no. S3A)"),
    ("S11B", "Table_S11B_pairwise_concordance.tsv",  "B_pairwise_concordance",    "printed (panel B; first-submission no. S3B)"),
    ("S11C", "Table_S11C_cohort_summary.tsv",        "C_cohort_summary",          "printed (panel C; first-submission no. S3C)"),
]
S3_SRC = "Table_S3_cross_cohort_replication.xlsx"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def fmt_cell(v):
    if v is None:
        return ""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return repr(v)
    return str(v)


def split_s3(src_path, out_dir):
    """Write the three sheets of the legacy S3 xlsx as TSVs; verify cell-by-cell."""
    import openpyxl
    wb = openpyxl.load_workbook(src_path, data_only=True)
    out = []
    for lab, canon, sheet, status in S3_SPLIT:
        if sheet not in wb.sheetnames:
            sys.exit("S3 sheet missing: " + sheet)
        ws = wb[sheet]
        rows = [list(r) for r in ws.iter_rows(values_only=True)]
        rows = [r for r in rows if any(c is not None and str(c).strip() != "" for c in r)]
        dst = os.path.join(out_dir, canon)
        with open(dst, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t", lineterminator="\n")
            for r in rows:
                w.writerow([fmt_cell(c) for c in r])
        # verify: read TSV back and compare with sheet values
        with open(dst, encoding="utf-8", newline="") as f:
            back = list(csv.reader(f, delimiter="\t"))
        if len(back) != len(rows):
            sys.exit(f"row count mismatch {canon}: {len(back)} vs {len(rows)}")
        for ri, (b, o) in enumerate(zip(back, rows)):
            if len(b) != len(o):
                sys.exit(f"col count mismatch {canon} row {ri}")
            for ci, (bs, ov) in enumerate(zip(b, o)):
                if isinstance(ov, (int, float)) and not isinstance(ov, bool):
                    if float(bs) != float(ov):
                        sys.exit(f"value mismatch {canon} r{ri}c{ci}: {bs!r} vs {ov!r}")
                elif bs != ("" if ov is None else str(ov)):
                    sys.exit(f"text mismatch {canon} r{ri}c{ci}: {bs!r} vs {ov!r}")
        out.append((lab, canon, dst, sheet, status, len(back) - 1))
    return out


def count_rows(path, ext):
    if ext == ".tsv":
        with open(path, encoding="utf-8", newline="") as f:
            rows = list(csv.reader(f, delimiter="\t"))
        return len(rows) - 1
    if ext == ".xlsx":
        import openpyxl
        wb = openpyxl.load_workbook(path, read_only=True)
        n = sum(1 for ws in wb.worksheets for _ in ws.iter_rows(values_only=True))
        wb.close()
        return n
    return ""


ARCHIVED = {"Table_S25_shrinkage_per_species_archived.tsv"}   # cited archived TSV, not a printed PDF panel


def main():
    for d in (OUT, OUT_ARCH):
        if os.path.isdir(d):
            shutil.rmtree(d)
    os.makedirs(OUT)
    os.makedirs(OUT_ARCH)
    rows = []
    for lab, canon, src, where, status, _sheet in MAP:
        if canon.endswith(".xlsx"):          # legacy sheet replaced below by S3A/S3B/S3C TSVs
            continue
        base = TAB_V8 if where == "v5" else TAB_SUB
        sp = os.path.join(base, src)
        if not os.path.exists(sp):
            sys.exit("MISSING SOURCE: " + sp)
        loc = "archived_tables" if canon in ARCHIVED else "tables"
        dp = os.path.join(OUT_ARCH if canon in ARCHIVED else OUT, canon)
        shutil.copyfile(sp, dp)
        assert md5(sp) == md5(dp), canon
        if canon == "Table_S31_minimum_reporting_items.tsv":
            # 2026-12-26 (v7 audit fix): the delivered TSV must stay human-readable.
            # The tagged source (tables/Table_S15_minimum_reporting.tsv) is only for
            # the supplementary-PDF builder; in the canonical copy render the two
            # typesetting tags (log10, (c/delta*)^2) back to Unicode sub/superscripts,
            # reproducing the v6 canonical file byte-for-byte.
            t = open(dp, encoding="utf-8", newline="").read()
            assert t.count("<sub>10</sub>") == 1 and t.count("<sup>2</sup>") == 1
            assert t.count("<sup>") == 1 and t.count("<sub>") == 1
            t = t.replace("<sub>10</sub>", "₁₀").replace("<sup>2</sup>", "²")
            assert "<sup>" not in t and "<sub>" not in t
            with open(dp, "w", encoding="utf-8", newline="") as fh:
                fh.write(t)
        rows.append({
            "supplement_table": lab, "canonical_file": canon, "location": loc,
            "source_file": ("docs/revision_v11/tables/" if where == "v5" else "docs/submission/tables/") + src,
            "source_sheet": "", "file_type": "tsv",
            "data_rows": count_rows(dp, ".tsv"), "md5": md5(dp), "status": status,
        })

    # S3: replace the xlsx row with three panel TSVs
    rows = [r for r in rows if r["canonical_file"] != "Table_S11_cross_cohort_replication.xlsx"]
    s3_src = os.path.join(TAB_SUB, S3_SRC)
    for lab, canon, dst, sheet, status, n in split_s3(s3_src, OUT):
        rows.append({
            "supplement_table": lab, "canonical_file": canon, "location": "tables",
            "source_file": "docs/submission/tables/" + S3_SRC,
            "source_sheet": sheet, "file_type": "tsv",
            "data_rows": n, "md5": md5(dst), "status": status,
        })
    # keep map ordered by supplement number, then letter
    def key(r):
        t = r["supplement_table"]
        num = "".join(ch for ch in t if ch.isdigit())
        suf = "".join(ch for ch in t if ch.isalpha() and ch not in ("S",))
        return (int(num), suf, r["canonical_file"])
    rows.sort(key=key)

    map_path = os.path.join(OUT, "Table_number_map.tsv")
    cols = ["supplement_table", "canonical_file", "location", "source_file", "source_sheet", "file_type", "data_rows", "md5", "status"]
    with open(map_path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    print("output dir:", OUT, "| archived dir:", OUT_ARCH)
    print("tables/ files (incl. map):", len(os.listdir(OUT)), "| archived_tables/ files:", len(os.listdir(OUT_ARCH)))
    print("map rows:", len(rows))
    print("unique md5:", len({r["md5"] for r in rows}), "of", len(rows))
    print("map md5:", md5(map_path))
    labs = sorted({r["supplement_table"].rstrip("ABC") for r in rows}, key=lambda x: int(x[1:]))
    print("supplement tables covered:", len(labs), labs[0], "...", labs[-1])
    print("non-tsv files:", [f for f in os.listdir(OUT) if not f.endswith(".tsv")])


if __name__ == "__main__":
    main()
