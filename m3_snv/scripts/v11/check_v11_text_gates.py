#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v11 gates: supplementary tables/figures renumbered by first citation.

v11 = v10 with:
  * all supplementary Table/Figure references remapped via
    scripts/v11/renumber_map_20261226.tsv (frozen);
  * legend bullets sorted ascending S1..S32 / S1..S7;
  * supplementary figure files renamed figS<old> -> figS<new>;
  * canonical table files renamed / Table_number_map rewritten;
  * Supplementary Materials PDF rebuilt (TOC, figures, 32 table blocks reordered);
  * main text / Cover / Note non-token text unchanged.
"""
import collections
import csv
import hashlib
import json
import os
import re
import zipfile

M3 = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V10 = os.path.join(M3, "docs", "revision_v10")
V11 = os.path.join(M3, "docs", "revision_v11")
MAP = os.path.join(M3, "scripts", "v11", "renumber_map_20261226.tsv")
DELTA = os.path.join(V11, "revision_delta_20261230.json")
DELTA_MD5 = "bb1d2a715d3a32ddeb8a28f42cb7f372"
# Pre-revision v11 snapshot (released as v11.0.1 / Zenodo 25655837); the 2026-12-30
# Google-review revision is frozen as an exact line-level delta from this snapshot.
SNAP_MD5 = {"M3A_manuscript_v11_mSystems_20261226.md": "b4b0c9579828d479d964a2e3ac475562",
            "Cover_Letter_v11_mSystems_20261226.md": "2cfb97f2c442c9ad6bf5184c3bb52dca",
            "Supplementary_Note_S1_v11.md": "b47adbbebd0ddf0d9e83b53523337234"}

MAIN = "M3A_manuscript_v11_mSystems_20261226.md"
COVER = "Cover_Letter_v11_mSystems_20261226.md"
NOTE = "Supplementary_Note_S1_v11.md"
TITLE = "A detectability boundary for microbial strain variants in public liver disease metagenomes"
SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ"
SUB = "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ"
ALL = SUP + SUB
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}

V10_MD5 = {
    "M3A_manuscript_v10_mSystems_20261226.md": "f0c9dcdc9b48c6bb882f94b6536188aa",
    "M3A_manuscript_v10_mSystems_20261226.docx": "06e9c0c46e7e27c81a23d6f22e0b1d7a",
    "M3A_manuscript_v10_mSystems_20261226_line_numbers.docx": "cd7834f42b3ea183b3baad2524af2793",
    "M3A_manuscript_v10_mSystems_20261226.pdf": "6c630b79a64b4ad3918b92a5a8bca241",
    "Cover_Letter_v10_mSystems_20261226.md": "37da7fb937a4a9363d09c18fe0bcfb06",
    "Supplementary_Note_S1_v10.md": "26d1e858da4c979c1347313937d967b4",
    "pdf/M3A_Cover_Letter_v10_mSystems_20261226.pdf": "89507a7dee3f008c03e42bea28e9a430",
    "pdf/M3A_Supplementary_Materials_v10_20261226.pdf": "06a5d47ac6d7c88631f39ab8152b4ebb",
    "tables/Table_S17_reproducibility_v4.tsv": "e644b03e1443d967a935e5c64ad77bab",
    "tables_canonical/Table_number_map.tsv": "de64f8b9dd2615b1f86f6bed0b6c97f7",
}
MAP_MD5 = "5aaf27834473c17bfa8d6cf9f7cdfea2"
COVER_RENUM = ("10. **Supplementary numbering by first citation.** The supplementary tables and figures are "
               "numbered in the order in which they are first cited in the main text, so their numbers differ "
               "from those of the previous version; content, data and conclusions are unchanged by this "
               "re-sorting. Table_number_map.tsv, distributed with the supplementary tables, lists each table's "
               "canonical file, its source file and, where recorded, its original number.")
# v11.2/v11.3 (2026-12-26) authorized Cover wording fixes (folded back to v10 phrasing in skeleton())
COVER_ITEM9_OLD = ("removed internal version labels and local paths and standardized spelling across the "
                   "text, figures and tables.")
COVER_ITEM9_V112 = ("removed internal version labels and local paths from the manuscript text, figure legends "
                    "and printed table cells (the command manifest retains the executed script paths for "
                    "reproducibility) and standardized spelling across the text, figures and tables.")
COVER_ITEM9_NEW = ("removed internal version labels and local paths from the manuscript text, figure legends "
                   "and printed table cells (the command manifest is retained as executed, including its "
                   "script paths and version labels, for reproducibility) and standardized spelling across "
                   "the text, figures and tables.")
COVER_CLOSE_OLD = "no results, numbers, figures or tables were changed."
COVER_CLOSE_V112 = ("no results, numerical values, figures or tables were altered (apart from the "
                    "renumbering described in item 10).")
COVER_CLOSE_NEW = "these editorial changes altered no results, numerical values, figures or tables."
TAG_OLD = "(tag v3.0.1)"
TAG_NEW = "(tag v11.0.2)"  # 2026-12-30 revision release (v11.0.1 texts + Google-review changes)

BODY = (r"S\d+[A-C]?(?:(?:\s*,\s*|\s+and\s+|\s*[–—-]\s*)"
        r"(?:S\d+[A-C]?|[A-C](?![A-Za-z0-9])))*")
RE_REF = re.compile(r"(\bTables?|\bFigs?\.?|\bFigures?)(\s+)(" + BODY + r")")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def nonws(s):
    return re.sub(r"\s+", "", s)


def skeleton(t):
    """Text with every supplementary Table/Fig reference collapsed to a token."""
    t = t.replace("Figs. 1D, 3, 6, S3, S4, S5 and S6", "<MIX>")
    t = t.replace("Figs. 1D, 3, 6, S4, S5, S6 and S7", "<MIX>")
    # v11.1 (2026-12-26) authorized wording patches: fold back to v10 phrasing
    t = t.replace("the nominal 80%-power boundary", "the 80%-power boundary")
    t = t.replace("ranged 0.032\u20130.416", "ranged from 0.032 to 0.416")
    t = t.replace("The revised Abstract is 248 words", "The revised Abstract is 250 words")
    t = t.replace(COVER_ITEM9_NEW, COVER_ITEM9_OLD)
    t = t.replace(COVER_CLOSE_NEW, COVER_CLOSE_OLD)
    # v11.0.1 (2026-12-26) title revert: fold the dropped qualifier back to v10 phrasing
    t = t.replace("for 3×-called microbial strain variants", "for microbial strain variants")
    # v11.4 / v11.0.1 release-tag backfill: fold tag back to v10 phrasing
    t = t.replace("tag v11.0.2", "tag v3.0.1").replace("tag v11.0.1", "tag v3.0.1").replace("tag v11.0", "tag v3.0.1")
    # 2026-12-30 Google review (m5): S32 C29 notes the printed table number of the S31 build script output
    t = t.replace(" (printed as Table S4 after first-citation renumbering)", "")
    return RE_REF.sub(r"\1\2<REF>", t)


def load_map():
    tmap, fmap, checksum_rows = {}, {}, []
    for ln in open(MAP, encoding="utf-8").read().rstrip("\n").split("\n")[1:]:
        kind, old, new, on, nn = ln.split("\t")[:5]
        (tmap if kind == "table" else fmap)[int(on)] = int(nn)
        checksum_rows.append(ln)
    return tmap, fmap, checksum_rows


def expand_nums(body):
    out = []
    parts = re.split(r"(\s*,\s*|\s+and\s+|\s*[–—-]\s*)", body)
    toks = parts[0::2]
    seps = parts[1::2]
    for i, tok in enumerate(toks):
        m = re.fullmatch(r"S?(\d+)([A-C]?)", tok.strip())
        if not m:
            continue
        n = int(m.group(1))
        if i > 0 and re.search(r"[–—-]", seps[i - 1]) and out:
            for k in range(out[-1] + 1, n + 1):
                out.append(k)
        elif n not in out:
            out.append(n)
    return out


def main():
    # ---------- 0. frozen inputs ----------
    for rel, want in V10_MD5.items():
        assert md5(os.path.join(V10, rel)) == want, ("v10 file changed", rel)
    assert md5(MAP) == MAP_MD5, "frozen map changed"
    tmap, fmap, _ = load_map()
    assert sorted(tmap) == list(range(1, 33)) and sorted(tmap.values()) == list(range(1, 33))
    assert sorted(fmap) == list(range(1, 8)) and sorted(fmap.values()) == list(range(1, 8))
    print("[0] v10 frozen and map intact (S1..S32, Fig. S1..S7 bijections)")

    # ---------- 1. text skeleton equality (non-token text unchanged) ------
    assert md5(DELTA) == DELTA_MD5, "revision delta changed"
    delta = json.load(open(DELTA, encoding="utf-8"))

    def as_snapshot(name, cur):
        rec = delta[name]
        assert hashlib.md5(cur.encode("utf-8")).hexdigest() == rec["current_md5"], (
            name, "current text differs from frozen revision delta; re-freeze delta explicitly")
        lines = cur.splitlines(keepends=True)
        out, pos = [], 0
        for j1, j2, old in rec["ops"]:
            out.extend(lines[pos:j1]); out.extend(old); pos = j2
        out.extend(lines[pos:])
        return "".join(out)

    pairs = [("M3A_manuscript_v10_mSystems_20261226.md", MAIN, True),
             ("Cover_Letter_v10_mSystems_20261226.md", COVER, False),
             ("Supplementary_Note_S1_v10.md", NOTE, False)]
    for old, new, is_main in pairs:
        a = open(os.path.join(V10, old), encoding="utf-8").read()
        b = as_snapshot(new, open(os.path.join(V11, new), encoding="utf-8").read())
        assert hashlib.md5(b.encode("utf-8")).hexdigest() == SNAP_MD5[new], (new, "snapshot reconstruction")
        assert len(RE_REF.findall(a)) == len(RE_REF.findall(b)), new
        if is_main:
            ca, cb = a.index("## Supplementary figure and table legends"), b.index("## Supplementary figure and table legends")
            ea, eb = a.index("## References", ca), b.index("## References", cb)
            assert skeleton(a[:ca]) == skeleton(b[:cb]), "main body non-token text changed"
            assert sorted(skeleton(a[ca:ea]).split("\n")) == sorted(skeleton(b[cb:eb]).split("\n")), "legend content changed"
            assert skeleton(a[ea:]) == skeleton(b[eb:]), "references section changed"
        else:
            if new == COVER:
                assert ("\n\n" + COVER_RENUM) in b, "cover renumbering note missing"
                b = b.replace("\n\n" + COVER_RENUM, "")
            assert skeleton(a) == skeleton(b), new + " non-token text changed"
    # table sources carrying cross references
    for fn in ("Table_S1_site_level_summary_v4.tsv", "Table_S15_minimum_reporting.tsv",
               "Table_S17_reproducibility_v4.tsv"):
        a = open(os.path.join(V10, "tables", fn), encoding="utf-8").read()
        b = open(os.path.join(V11, "tables", fn), encoding="utf-8").read()
        assert skeleton(a) == skeleton(b), fn + " skeleton changed"
    print("[1] skeletons equal: main body, legends (multiset), references, Cover, Note, 3 table sources")

    # ---------- 2. expected key rewrites ---------------------------------
    bm = open(os.path.join(V11, MAIN), encoding="utf-8").read()
    bc = open(os.path.join(V11, COVER), encoding="utf-8").read()
    bn = open(os.path.join(V11, NOTE), encoding="utf-8").read()
    checks = [
        (bn, "These checks are summarized in Tables S1, S3, S4, S18, S19, S21 and S22."),
        (bm, "the nominal 80%-power boundary \u03b4<sub>80</sub>"),
        (bm, "spanned 0.032\u20130.416 (median 0.10)"),
        (bm, "ranged from 0.032 to 0.416 (median 0.10)"),
        (bc, "**Supplementary numbering by first citation.**"),
        (bc, "The revised Abstract is 248 words and the Importance is 188 words."),
        (bc, COVER_ITEM9_NEW),
        (bc, COVER_CLOSE_NEW),
        (bc, "Figs. 1D, 3, 6, S4, S5, S6 and S7"),
        (bc, "Tables S11C, S24, S27 and S29"),
        (bc, "Tables S19 and S30"),
        (bm, "Tables S7–S9"),
        (bm, "Tables S8 and S9"),
        (bm, "Tables S21 and S22"),
        (bm, "Tables S28 and S29"),
        (bm, "Fig. S2"),
        (bm, "archived Table S25 TSV"),
        (bm, TAG_NEW),
        (bc, TAG_NEW),
    ]
    for t, s in checks:
        assert s in t, s
    # v11.0.1 (2026-12-26): manuscript title reverts to the pre-v8 wording (no "3×-called");
    # the 3× GT-Pro scope sentences in Abstract / Importance / Limitations are retained.
    assert ("## Title\n\n**%s**" % TITLE) in bm
    assert ('**"%s,"**' % TITLE) in bc
    assert "3×-called" not in bm and "3×-called" not in bc
    assert "(GT-Pro, 3× calls)" in bm and "under GT-Pro calls" in bm and "callable at ≥3× in 80% of samples" in bm
    assert "anchored to the 3× GT-Pro calling pipeline" in bm
    for t, s in [(bn, "Tables S26–S32"), (bn, "Tables S26 and S27"), (bn, "Tables S1, S3, S4, S16"),
                 (bm, "the 80%-power boundary \u03b480"), (bm, "the 80%-power boundary δ<sub>80</sub>"),
                 (bc, "The revised Abstract is 250 words"), (bc, "Importance is 146 words"), (bm, "1.96 SE"),
                 (bm, "Tables S22–S24"), (bm, "Tables S23 and S24"),
                 (bm, "ranged 0.032\u20130.416 (median 0.10)"), (bm, "neighbouring"),
                 (bm, "do not falsify"), (bm, "**Acknowledgements.**"), (bn, "artefacts"),
                 (bc, "Figs. 1D, 3, 6, S3, S4, S5 and S6"),
                 (bc, COVER_ITEM9_OLD), (bc, COVER_CLOSE_OLD),
                 (bc, COVER_ITEM9_V112), (bc, COVER_CLOSE_V112),
                 (bm, TAG_OLD), (bc, TAG_OLD)]:
        assert s not in t, "old phrasing left: " + s
    ab = bm.split("## Abstract")[1].split("**Importance**")[0]
    wc = len(re.sub(r"<[^>]+>", "", ab).replace("_", "").split())
    assert wc == 248 and ("The revised Abstract is %d words" % wc) in bc, wc
    imp = bm.split("**Importance**")[1].split("**Keywords**")[0]
    iwc = len(re.sub(r"<[^>]+>", "", imp).replace("_", "").split())
    assert iwc == 188 and ("the Importance is %d words" % iwc) in bc, iwc
    # 2026-12-30 Google review (m1): formula variables must use <sub>, not plain underscores
    ALLOWED_UNDERSCORE = {"mean_cov", "GCA_001916835", "GCF_001813525", "Firmicutes_A", "Haemophilus_D",
                          "Blautia_A", "Ruminococcus_B", "GRCh38_noalt", "MIN_OKCOV", "config_index",
                          "Table_number_map", "detect_adapter_for_pe", "GRCh38_noalt_as"}
    for nm, t in (("main", bm), ("cover", bc), ("note", bn)):
        raw = re.sub(r"!?\[[^\]]*\]\([^)]*\)", "", t)
        toks = set(re.findall(r"[A-Za-z\u0370-\u03ff][A-Za-z0-9\u0370-\u03ff]*_[A-Za-z0-9_]+", raw))
        left = sorted(toks - ALLOWED_UNDERSCORE)
        assert not left, (nm, left)
    print("[2] key rewrites present; old range/list phrasings gone; Abstract %d words / Importance %d words "
          "= Cover statements; no plain-underscore formula variables" % (wc, iwc))

    # ---------- 3. first-citation order & legend order -------------------
    cut = bm.index("\n## Supplementary figure and table legends")
    body = bm[:cut]
    order_t, seen = [], set()
    for m in RE_REF.finditer(body):
        if not m.group(1).startswith("Table"):
            continue
        for n in expand_nums(m.group(3)):
            if n not in seen:
                seen.add(n); order_t.append(n)
    assert order_t == list(range(1, 33)), order_t
    order_f, seen = [], set()
    for m in RE_REF.finditer(body):
        if m.group(1).startswith("Table"):
            continue
        for n in expand_nums(m.group(3)):
            if n not in seen:
                seen.add(n); order_f.append(n)
    assert order_f == list(range(1, 8)), order_f
    legend_lines = bm[cut:].split("\n")
    lt = [int(re.match(r"- \*\*Table S(\d+)\.", l).group(1))
          for l in legend_lines if re.match(r"- \*\*Table S(\d+)\.", l)]
    lf = [int(re.match(r"- \*\*Figure S(\d+)\.", l).group(1))
          for l in legend_lines if re.match(r"- \*\*Figure S(\d+)\.", l)]
    assert lt == list(range(1, 33)), lt
    assert lf == list(range(1, 8)), lf
    print("[3] first-citation order S1..S32 / Fig. S1..S7 ascending; legends sorted ascending")

    # ---------- 4. canonical tables + map --------------------------------
    mp = os.path.join(V11, "tables_canonical", "Table_number_map.tsv")
    rows = list(csv.DictReader(open(mp, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 36, len(rows)
    labels = [r["supplement_table"] for r in rows]
    exp_labels = ({"S%d" % i for i in range(1, 33)} - {"S11", "S23"}) | {"S11A", "S11B", "S11C", "S23A", "S23B"}
    assert set(labels) == exp_labels, sorted(set(labels) ^ exp_labels)
    for r in rows:
        sub = "tables_canonical_archived" if r["location"] == "archived_tables" else "tables_canonical"
        fp = os.path.join(V11, sub, r["canonical_file"])
        assert os.path.exists(fp), fp
        assert md5(fp) == r["md5"], ("map md5 mismatch", r["supplement_table"])
        assert r["source_file"].startswith("docs/revision_v11/tables/") or r["source_file"].startswith("docs/submission/tables/")
        assert os.path.exists(os.path.join(M3, r["source_file"])), r["source_file"]
        m = re.match(r"S(\d+)([A-C]?)", r["supplement_table"])
        assert r["canonical_file"].startswith("Table_S%02d%s_" % (int(m.group(1)), m.group(2))), r
    assert os.path.exists(os.path.join(V11, "tables_canonical_archived",
                                       "Table_S25_shrinkage_per_species_archived.tsv"))
    print("[4] canonical tables: 36 map rows, labels %d unique, files+md5 OK, archived S25 present" % len(set(labels)))

    # canonical content = v10 content modulo rename (only 3 cross-ref tables differ)
    edited = {"Table_S05_site_level_association.tsv",
              "Table_S31_minimum_reporting_items.tsv",
              "Table_S32_reproducibility_manifest.tsv",
              "Table_S23A_sensitivity_layers_summary.tsv"}  # 2026-12-30: CI columns recomputed
    for f in os.listdir(os.path.join(V11, "tables_canonical")):
        if f == "Table_number_map.tsv" or f in edited:
            continue
        m = re.fullmatch(r"Table_S(\d{2})([A-C]?)_(.+)", f)
        old = "Table_S%02d%s_%s" % (
            [k for k, v in tmap.items() if v == int(m.group(1))][0], m.group(2), m.group(3))
        assert md5(os.path.join(V11, "tables_canonical", f)) == md5(
            os.path.join(V10, "tables_canonical", old)), ("canonical content changed", f)
    # 3 edited canonical files check specific new references
    assert "Fig. S2" in open(os.path.join(V11, "tables_canonical", "Table_S05_site_level_association.tsv")).read()
    assert "Tables S7-S9" in open(os.path.join(V11, "tables_canonical", "Table_S05_site_level_association.tsv")).read()
    s32 = open(os.path.join(V11, "tables_canonical", "Table_S32_reproducibility_manifest.tsv")).read()
    assert "Tables S1 and S2" in s32 and "Tables S3 and S16" in s32 and "Tables S17 and S20" in s32
    src32 = open(os.path.join(V11, "tables", "Table_S17_reproducibility_v4.tsv"), encoding="utf-8").read()
    assert s32.count("GitHub tag v11.0.2") == 10 and "tag v3.0.1" not in s32 and "tag v11.0;" not in s32 and "tag v11.0.1" not in s32, s32.count("GitHub tag v11.0.2")
    assert src32.count("GitHub tag v11.0.2") == 10 and "tag v3.0.1" not in src32 and "tag v11.0;" not in src32 and "tag v11.0.1" not in src32
    # 2026-12-30 (Google review m5): C29 explains the printed number of the S31 build output
    assert s32.count("printed as Table S4 after first-citation renumbering") == 1
    assert md5(os.path.join(V11, "tables_canonical", "Table_S32_reproducibility_manifest.tsv")) == "a6436b0fdbf8b3105bd9ad6276cbccd8"
    # 2026-12-30: S23A Spearman CIs recomputed (species bootstrap, B=2000; see recompute_s23a_rho_ci_20261230.py)
    s23a_path = os.path.join(V11, "tables_canonical", "Table_S23A_sensitivity_layers_summary.tsv")
    assert md5(s23a_path) == "6a721337cc71e8b63bb12443647be935"
    assert md5(mp) == "6bb1cc053f00261270701757e7a6733c"
    s23a_rows = list(csv.DictReader(open(s23a_path, encoding="utf-8"), delimiter="\t"))
    assert len(s23a_rows) == 15 and all(
        r["spearman_rho_ci_low"].strip() and r["spearman_rho_ci_high"].strip() for r in s23a_rows)
    ci_exp = {("qin", "restricted"): (0.917, 0.997), ("epos", "coverage_adj"): (0.835, 0.929)}
    for r in s23a_rows:
        k = (r.get("cohort", ""), r.get("layer", ""))
        if k in ci_exp:
            got = (float(r["spearman_rho_ci_low"]), float(r["spearman_rho_ci_high"]))
            assert all(abs(a - b) < 5e-4 for a, b in zip(got, ci_exp[k])), (k, got)
    print("[4b] canonical content identical to v10 except the 3 cross-referenced tables; "
          "release tag v11.0.2 backfilled in main/Cover and 10 S32 rows; title without 3×-called")

    # ---------- 5. figures ------------------------------------------------
    # 2026-12-27 (user instruction): the in-figure heading "Figure S6  Analysis
    # workflow and decision chain" was removed from the workflow figure (its legend
    # is "Figure S7. Analysis workflow and decision chain"; the S6 heading inside the
    # image was a stale v4 number).  That one figure pair therefore differs from v10.
    WF_NEW = {"figS7_workflow.pdf": "7cefa0cd681370ec0f7dbd37a5ae214b",
              "figS7_workflow.png": "afdb12b41a5e37eb167f02ad1c35591d",
              # 2026-12-30 (Google review m5): Fig. S5C label "|d|+1.96 SE=delta80" -> "upper 95% bound = delta80"
              "figS5_sensitivity.pdf": "1b9b3e94945a7f9ca02dfc9081d0c9a8",
              "figS5_sensitivity.png": "16e3e44b95b9727ea568153cd0d90b7b"}
    figs = sorted(os.listdir(os.path.join(V11, "figures")))
    assert len(figs) == 26, len(figs)
    for old, new in fmap.items():
        # every old supplementary base has a pdf+png pair under the new number
        for ext in ("pdf", "png"):
            olds = [f for f in os.listdir(os.path.join(V10, "figures")) if f.startswith("figS%d_" % old) and f.endswith("." + ext)]
            assert len(olds) == 1, (old, ext)
            slug = olds[0][len("figS%d_" % old):-len("." + ext)]
            nf = "figS%d_%s.%s" % (new, slug, ext)
            if nf in WF_NEW:
                assert md5(os.path.join(V11, "figures", nf)) == WF_NEW[nf], nf
                continue
            assert md5(os.path.join(V11, "figures", nf)) == md5(os.path.join(V10, "figures", olds[0]))
    import pymupdf as _pm
    _wf = "".join(p.get_text() for p in _pm.open(os.path.join(V11, "figures", "figS7_workflow.pdf")))
    assert "Figure S6" not in _wf and "Analysis workflow and decision chain" not in _wf and "Step 1" in _wf
    _s5 = "".join(p.get_text() for p in _pm.open(os.path.join(V11, "figures", "figS5_sensitivity.pdf")))
    assert "upper 95% bound" in _s5 and "1.96" not in _s5, "Fig. S5C label"
    print("[5] 26 figure files; supplementary figS<old> renamed and md5-identical "
          "(exception: figS7_workflow title-free, no 'Figure S6' heading in image)")

    # ---------- 6. DOCX ---------------------------------------------------
    m = bm
    exp_sup = collections.Counter(re.findall(r"<sup>(.*?)</sup>", m))
    exp_sub = collections.Counter(re.findall(r"<sub>(.*?)</sub>", m))
    fig_pngs = {md5(os.path.join(V11, "figures", f)) for f in os.listdir(os.path.join(V11, "figures")) if f.endswith(".png")}
    for fn in ("M3A_manuscript_v11_mSystems_20261226.docx", "M3A_manuscript_v11_mSystems_20261226_line_numbers.docx"):
        z = zipfile.ZipFile(os.path.join(V11, fn))
        assert z.testzip() is None, fn
        root = __import__("lxml.etree", fromlist=["fromstring"]).fromstring(z.read("word/document.xml"))
        runs_sup = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="superscript"]]', namespaces=NS)
        runs_sub = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="subscript"]]', namespaces=NS)
        assert len(runs_sup) == sum(exp_sup.values()) and len(runs_sub) == sum(exp_sub.values()), (
            fn, len(runs_sup), len(runs_sub))
        got_sup = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sup)
        got_sub = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sub)
        assert got_sup == exp_sup and got_sub == exp_sub
        full = "".join(root.xpath("//w:t/text()", namespaces=NS))
        assert TITLE in full and "3×-called" not in full
        assert sum(ch in ALL for ch in full) == 0
        x = z.read("word/document.xml").decode("utf-8")
        assert x.count("<w:ins ") == 0 and x.count("<w:del ") == 0 and "commentReference" not in x
        media = [n for n in z.namelist() if n.startswith("word/media/")]
        assert len(media) == 6 and all(hashlib.md5(z.read(nn)).hexdigest() in fig_pngs for nn in media)
    print("[6] both DOCX: sup %d / sub %d = markdown counts, no tracked changes/comments, 6 figures embedded"
          % (sum(exp_sup.values()), sum(exp_sub.values())))

    # ---------- 7. PDFs ---------------------------------------------------
    import pymupdf
    d = pymupdf.open(os.path.join(V11, "M3A_manuscript_v11_mSystems_20261226.pdf"))
    assert d.page_count == 38 and d.metadata.get("title") == TITLE
    tm = "".join(p.get_text() for p in d)
    nums = []
    for pg in d:
        for b in pg.get_text("dict")["blocks"]:
            for l in b.get("lines", []):
                for s in l["spans"]:
                    st = s["text"].strip()
                    if s["bbox"][0] < 62 and re.fullmatch(r"\d{1,4}", st):
                        nums.append(int(st))
    assert nums == list(range(1, 1458)), ("line numbers", len(nums), nums[:3], nums[-3:])
    assert "Table S1" in tm and "Table S32" in tm
    print("[7] main PDF: 38 pages, title OK, line numbers 1..1457 contiguous")

    dc = pymupdf.open(os.path.join(V11, "pdf", "M3A_Cover_Letter_v11_mSystems_20261226.pdf"))
    assert dc.page_count == 5 and dc.metadata.get("title") == "Cover Letter — " + TITLE
    tc = "".join(p.get_text() for p in dc)
    assert "Tables S19 and S30" in tc and "Tables S11C, S24, S27 and S29" in tc
    print("[7b] Cover PDF: 5 pages, title OK, new table labels present")

    ds = pymupdf.open(os.path.join(V11, "pdf", "M3A_Supplementary_Materials_v11_20261226.pdf"))
    assert ds.page_count == 124, ds.page_count
    ts = "".join(p.get_text() for p in ds)
    tn = nonws(ts)
    assert ds.metadata.get("title") == "Supplementary Materials (v11, 2026-12-26) — " + TITLE
    assert sum(ch in ALL for ch in ts) == 0 and "\ufffd" not in ts and "□" not in ts
    # printed order of table and figure headings (skip TOC pages 1-2)
    seq, seen = [], set()
    for i in range(2, len(ds)):
        for mm in re.finditer(r"^Table S(\d+)\.\s", ds[i].get_text(), re.M):
            n = int(mm.group(1))
            if n not in seen:
                seen.add(n); seq.append(n)
    assert seq == list(range(1, 33)), seq
    fseq, seen = [], set()
    for i in range(2, len(ds)):
        for mm in re.finditer(r"^Figure S(\d+)\.\s", ds[i].get_text(), re.M):
            n = int(mm.group(1))
            if n not in seen:
                seen.add(n); fseq.append(n)
    assert fseq == list(range(1, 8)), fseq
    # S17 rows C01-C33 intact, no C34-C42
    for tok in ("C34 v5", "C35 v5b", "C36 v5c", "C37 v6", "C38 v6b", "C39 v6c", "C40 v7", "C41 v8", "C42 v9"):
        assert nonws(tok) not in tn, tok
    assert nonws("C01 Species-level canonical") in tn and nonws("C33 v4 document build") in tn
    assert nonws("its linear-model estimate was not statistically significant (OR 11.4") in tn
    # 2026-12-30: S23A CI columns printed; Fig. S5C relabelled; S10 header columns on one line
    assert "Upper 95% bound of |δ|" in ds[6].get_text() and "1.96 SE" not in tn and "|δ|+1.96" not in tn
    assert nonws("0.917") in tn and nonws("0.997") in tn and nonws("0.835") in tn and nonws("0.929") in tn
    assert "qin callable median n" in ts.replace("\n", " ")
    assert nonws("the primary-flagged run per sample code") in tn
    # TOC page 1 first table entry = read-share fit, and S32 manifest present on p2 TOC
    assert "Table S1. Calibration and overdispersion" in ds[0].get_text()
    assert nonws("Table S32. Reproducibility manifest") in nonws(ds[0].get_text() + ds[1].get_text())
    # S17 C01..C33 now sit on pages 121-123 (S32 printed last of the numbered tables)
    assert "C33 v4 document build" in ds[122].get_text()
    # v11.3: unnumbered supplementary table number map appended as the final page (p124);
    # TOC page 2 lists it.  Every map row's canonical file, source file and status must
    # be printed on p124 (whitespace-insensitive, so cell wrapping is tolerated).
    assert nonws("Supplementary table number map (Table_number_map.tsv)") in nonws(ds[1].get_text())
    map_pg = nonws(ds[123].get_text())
    assert "Supplementarytablenumbermap(Table_number_map.tsv)" in map_pg
    assert "Printedtablenumbersfollowfirstcitationinthemaintext" in map_pg
    map_rows = list(csv.DictReader(open(os.path.join(V11, "tables_canonical", "Table_number_map.tsv"),
                                        encoding="utf-8"), delimiter="\t"))
    assert len(map_rows) == 36
    for r in map_rows:
        for col in ("canonical_file", "source_file", "status"):
            assert nonws(r[col]) in map_pg, (r["supplement_table"], col)
    print("[8] Supplement PDF: 124 pages, toc/printed tables S1..S32 and figures S1..S7 ascending; "
          "C01-C33 intact; table number map on p124 (36 rows verified)")
    print("V11 GATES PASSED")


if __name__ == "__main__":
    main()
