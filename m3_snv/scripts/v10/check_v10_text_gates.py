#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v10 gates: S17 draft change log (C34-C42) removed from the submission copy.

v10 = v9 bytes + S17 without rows C34-C42 (kept in docs/archive/) + rebuilt
  S17 canonical copy, Table_number_map and Supplementary Materials PDF.
Main md, Cover md, Note, figures, all other tables: identical to v9.
"""
import collections
import csv
import hashlib
import os
import re
import sys
import zipfile

M3 = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V9 = os.path.join(M3, "docs", "revision_v9")
V10 = os.path.join(M3, "docs", "revision_v10")
ARCH = os.path.join(M3, "docs", "archive")

MAIN = "M3A_manuscript_v10_mSystems_20261226.md"
COVER = "Cover_Letter_v10_mSystems_20261226.md"
NOTE = "Supplementary_Note_S1_v10.md"
TITLE = "A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes"

SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ"
SUB = "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ"
ALL = SUP + SUB
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}

V9_MD5 = {
    "M3A_manuscript_v9_mSystems_20261226.md": "f0c9dcdc9b48c6bb882f94b6536188aa",
    "M3A_manuscript_v9_mSystems_20261226.docx": "b2ec4d1641520b02cedc2a9bd6a24ecd",
    "M3A_manuscript_v9_mSystems_20261226_line_numbers.docx": "bc2164fa95d70533fcc491ee04ee69c7",
    "M3A_manuscript_v9_mSystems_20261226.pdf": "83fcf9cd5825d7179f99c9ebd017ea7c",
    "Cover_Letter_v9_mSystems_20261226.md": "37da7fb937a4a9363d09c18fe0bcfb06",
    "Supplementary_Note_S1_v9.md": "26d1e858da4c979c1347313937d967b4",
    "pdf/M3A_Cover_Letter_v9_mSystems_20261226.pdf": "c96597ac8f9279fabd8b884a2a6b7296",
    "pdf/M3A_Supplementary_Materials_v9_20261226.pdf": "3d72aab72f1e82fa301c69ef8a4654eb",
    "tables/Table_S17_reproducibility_v4.tsv": "3ee1c8a2d49abfbc607013b0b4631469",
    "tables_canonical/Table_number_map.tsv": "5510115af4b29ebb0f5636b0214c59a3",
    "tables_canonical/Table_S16_minimum_reporting_items.tsv": "467bb30ece193f715f4aae0856cbb09c",
}
ARCH_S17 = os.path.join(ARCH, "Table_S17_reproducibility_with_changelog_20261226.tsv")


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def nonws(s):
    return re.sub(r"\s+", "", s)


def cnum(line):
    if not line.startswith("Command manifest\tC"):
        return None
    tok = line.split("\t")[1].split()[0]
    try:
        return int(tok[1:])
    except ValueError:
        return None


def main():
    # ---------- 0. v9 frozen ----------
    for rel, want in V9_MD5.items():
        assert md5(os.path.join(V9, rel)) == want, ("v9 file changed", rel)

    # ---------- 1. sources ----------
    for a, b in (("M3A_manuscript_v9_mSystems_20261226.md", MAIN),
                 ("Cover_Letter_v9_mSystems_20261226.md", COVER),
                 ("Supplementary_Note_S1_v9.md", NOTE)):
        assert md5(os.path.join(V9, a)) == md5(os.path.join(V10, b)), ("md changed", b)

    s9 = open(os.path.join(V9, "tables", "Table_S17_reproducibility_v4.tsv"), encoding="utf-8").read()
    s10 = open(os.path.join(V10, "tables", "Table_S17_reproducibility_v4.tsv"), encoding="utf-8").read()
    assert md5(ARCH_S17) == md5(os.path.join(V9, "tables", "Table_S17_reproducibility_v4.tsv")), "archive != v9 S17"
    l9 = s9.splitlines(keepends=True)
    l10 = s10.splitlines(keepends=True)
    dropped = [cnum(x) for x in l9 if cnum(x) is not None and cnum(x) >= 34]
    assert dropped == list(range(34, 43)), dropped
    assert l10 == [x for x in l9 if not (cnum(x) is not None and cnum(x) >= 34)], "v10 S17 != v9 minus C34-C42"
    assert sum(1 for x in l10 if cnum(x) is not None) == 33
    assert len(l10) == len(l9) - 9
    for tok in ("C34 v5", "C35 v5b", "C36 v5c", "C37 v6", "C38 v6b", "C39 v6c", "C40 v7", "C41 v8", "C42 v9"):
        assert tok not in s10, tok
    for tok in ("scripts/v5", "scripts/v6", "scripts/v7", "scripts/v8", "scripts/v9", "revision_v5", "revision_v6", "revision_v7", "revision_v8", "revision_v9"):
        assert tok not in s10, tok
    assert all(len(x.split("\t")) == 4 for x in s10.rstrip("\n").split("\n"))
    print("[1] S17: v10 = v9 minus C34-C42; archive present;", len(l10) - 1, "rows")

    # ---------- 2. other tables & canonical ----------
    for f in os.listdir(os.path.join(V9, "tables")):
        if f != "Table_S17_reproducibility_v4.tsv":
            assert md5(os.path.join(V9, "tables", f)) == md5(os.path.join(V10, "tables", f)), ("table changed", f)
    for f in os.listdir(os.path.join(V9, "tables_canonical")):
        a, b = os.path.join(V9, "tables_canonical", f), os.path.join(V10, "tables_canonical", f)
        if f in ("Table_S17_reproducibility_manifest.tsv", "Table_number_map.tsv"):
            assert md5(a) != md5(b), f
        else:
            assert md5(a) == md5(b), ("canonical changed", f)
    assert md5(os.path.join(V10, "tables_canonical", "Table_S17_reproducibility_manifest.tsv")) == md5(
        os.path.join(V10, "tables", "Table_S17_reproducibility_v4.tsv"))
    mp = os.path.join(V10, "tables_canonical", "Table_number_map.tsv")
    rows = list(csv.DictReader(open(mp, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 36, len(rows)
    r17 = [r for r in rows if r["supplement_table"] == "S17"][0]
    assert "draft change log archived" in r17["status"] and "C42" not in r17["status"], r17["status"]
    for r in rows:
        sub = "tables_canonical_archived" if r["location"] == "archived_tables" else "tables_canonical"
        fp = os.path.join(V10, sub, r["canonical_file"])
        assert md5(fp) == r["md5"], ("map md5 mismatch", r["supplement_table"])
        assert "revision_v8" not in r["source_file"] and "revision_v9" not in r["source_file"], r["source_file"]
        assert os.path.exists(os.path.join(M3, r["source_file"])), r["source_file"]
    print("[2] canonical tables OK; map md5", md5(mp))

    # ---------- 3. DOCX ----------
    m = open(os.path.join(V10, MAIN), encoding="utf-8").read()
    exp_sup = collections.Counter(re.findall(r"<sup>(.*?)</sup>", m))
    exp_sub = collections.Counter(re.findall(r"<sub>(.*?)</sub>", m))
    fig_pngs = {md5(os.path.join(V10, "figures", f)) for f in os.listdir(os.path.join(V10, "figures")) if f.endswith(".png")}
    for fn in ("M3A_manuscript_v10_mSystems_20261226.docx", "M3A_manuscript_v10_mSystems_20261226_line_numbers.docx"):
        z = zipfile.ZipFile(os.path.join(V10, fn))
        assert z.testzip() is None, fn
        root = __import__("lxml.etree", fromlist=["fromstring"]).fromstring(z.read("word/document.xml"))
        runs_sup = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="superscript"]]', namespaces=NS)
        runs_sub = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="subscript"]]', namespaces=NS)
        got_sup = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sup)
        got_sub = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sub)
        assert got_sup == exp_sup and got_sub == exp_sub, (fn, "vertAlign mismatch")
        assert len(runs_sup) == 116 and len(runs_sub) == 40
        full = "".join(root.xpath("//w:t/text()", namespaces=NS))
        assert sum(ch in ALL for ch in full) == 0
        assert "<sup>" not in full and "<sub>" not in full
        x = z.read("word/document.xml").decode("utf-8")
        assert x.count("<w:ins ") == 0 and x.count("<w:del ") == 0 and "commentReference" not in x
        media = [n for n in z.namelist() if n.startswith("word/media/")]
        assert len(media) == 6 and all(hashlib.md5(z.read(nn)).hexdigest() in fig_pngs for nn in media)
        print("[3]", fn, "sup", len(runs_sup), "sub", len(runs_sub), "media", len(media), "OK")

    # ---------- 4. PDFs ----------
    import pymupdf
    v9_main = pymupdf.open(os.path.join(V9, "M3A_manuscript_v9_mSystems_20261226.pdf"))
    v9_cover = pymupdf.open(os.path.join(V9, "pdf", "M3A_Cover_Letter_v9_mSystems_20261226.pdf"))
    v9_supp = pymupdf.open(os.path.join(V9, "pdf", "M3A_Supplementary_Materials_v9_20261226.pdf"))
    t9m = "".join(p.get_text() for p in v9_main)
    t9c = "".join(p.get_text() for p in v9_cover)
    t9s = "".join(p.get_text() for p in v9_supp)

    d = pymupdf.open(os.path.join(V10, "M3A_manuscript_v10_mSystems_20261226.pdf"))
    assert d.page_count == 37 and d.metadata.get("title") == TITLE
    assert "".join(p.get_text() for p in d) == t9m, "main PDF text changed vs v9"
    nums = []
    for pg in d:
        for b in pg.get_text("dict")["blocks"]:
            for l in b.get("lines", []):
                for s in l["spans"]:
                    st = s["text"].strip()
                    if s["bbox"][0] < 62 and re.fullmatch(r"\d{1,4}", st):
                        nums.append(int(st))
    assert len(nums) == 1447 and nums[0] == 1 and nums[-1] == 1447 and all(y == x + 1 for x, y in zip(nums, nums[1:]))
    print("[4] main PDF: 37 pages, text == v9, lines 1..1447")

    dc = pymupdf.open(os.path.join(V10, "pdf", "M3A_Cover_Letter_v10_mSystems_20261226.pdf"))
    assert dc.page_count == 5 and dc.metadata.get("title") == "Cover Letter — " + TITLE
    assert "".join(p.get_text() for p in dc) == t9c, "cover PDF text changed vs v9"
    print("[5] cover PDF: 5 pages, text == v9")

    ds = pymupdf.open(os.path.join(V10, "pdf", "M3A_Supplementary_Materials_v10_20261226.pdf"))
    assert ds.page_count == 123, ds.page_count
    ts = "".join(p.get_text() for p in ds)
    tn = nonws(ts)
    assert "v10, 2026-12-26" in ds.metadata.get("title", "") and "3×-called" in ds.metadata.get("title", "")
    assert sum(ch in ALL for ch in ts) == 0 and "\ufffd" not in ts and "□" not in ts
    for tok in ("C34 v5", "C35 v5b", "C36 v5c", "C37 v6", "C38 v6b", "C39 v6c", "C40 v7", "C41 v8", "C42 v9"):
        assert nonws(tok) not in tn, tok
    assert nonws("C33 v4 document build") in tn and nonws("C01 Species-level canonical") in tn
    assert nonws("its linear-model estimate was not statistically significant (OR 11.4") in tn
    assert nonws("the primary-flagged run per sample code") in tn
    assert nonws("3×-called microbial strain variants") in nonws(ds[0].get_text())
    # text equality with v9 after deleting the nine C34-C42 rows is not directly
    # diffable because table layout/pagination shifts; instead assert page count
    # dropped by exactly one and the S17 last row is C33 on its final page.
    p33 = [i + 1 for i, p in enumerate(ds) if "C33 v4 document build" in p.get_text()]
    assert p33 == [52], p33
    assert "Command manifest" in ds[51].get_text() and "table S18" not in nonws(ds[51].get_text()).lower()
    print("[6] supplement PDF: 123 pages (was 124), C33 is the last S17 row (p52), no C34-C42")
    print("V10 GATES PASSED")


if __name__ == "__main__":
    main()
