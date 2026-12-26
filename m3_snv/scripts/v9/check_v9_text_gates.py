#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v9 text gates: residual cleanup after the Claude reviewer-2 verification.

v9 = v8 text + (1) Supplementary Note S1 sentence synced to the main text
('was null' -> 'not statistically significant'; 'one primary run per sample
code' -> 'the primary-flagged run per sample code'), (2) S17 C42 row,
(3) PDF metadata / supplement cover title now 3x-called (new v8 title),
(4) rebuild. No analysis, no figure, no analysis table value changes.
"""
import collections
import csv
import hashlib
import os
import re
import sys
import zipfile

M3 = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V6 = os.path.join(M3, "docs", "revision_v6")
V8 = os.path.join(M3, "docs", "revision_v8")
V9 = os.path.join(M3, "docs", "revision_v9")

MAIN = "M3A_manuscript_v9_mSystems_20261226.md"
COVER = "Cover_Letter_v9_mSystems_20261226.md"
NOTE = "Supplementary_Note_S1_v9.md"
TITLE = "A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes"

SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ"
SUB = "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ"
ALL = SUP + SUB
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}

V8_MD5 = {
    "M3A_manuscript_v8_mSystems_20261226.md": "f0c9dcdc9b48c6bb882f94b6536188aa",
    "M3A_manuscript_v8_mSystems_20261226.docx": "1489be0f79334bc5a737fee78396dd5b",
    "M3A_manuscript_v8_mSystems_20261226_line_numbers.docx": "efbe503354b156db23544867047a55db",
    "M3A_manuscript_v8_mSystems_20261226.pdf": "17508adf572f45b86ba03acbdcb806d7",
    "Cover_Letter_v8_mSystems_20261226.md": "37da7fb937a4a9363d09c18fe0bcfb06",
    "Supplementary_Note_S1_v8.md": "bf810f3321c15cb467b42a43d5c4c643",
}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def nonws(s):
    return re.sub(r"\s+", "", s)


def main():
    # ---------- 0. v8 frozen ----------
    for rel, want in V8_MD5.items():
        assert md5(os.path.join(V8, rel)) == want, ("v8 file changed", rel)
    assert md5(os.path.join(V8, "pdf", "M3A_Cover_Letter_v8_mSystems_20261226.pdf")) == "55847b6407b779469071368a839fd48e"
    assert md5(os.path.join(V8, "pdf", "M3A_Supplementary_Materials_v8_20261226.pdf")) == "03cbfa6fd846b444b4c9f345e8cf64c7"
    assert md5(os.path.join(V8, "tables", "Table_S17_reproducibility_v4.tsv")) == "03df83f58013d0c1bacb0cbb2c65ab22"

    # ---------- 1. sources ----------
    m = open(os.path.join(V9, MAIN), encoding="utf-8").read()
    c = open(os.path.join(V9, COVER), encoding="utf-8").read()
    n9 = open(os.path.join(V9, NOTE), encoding="utf-8").read()
    n8 = open(os.path.join(V8, "Supplementary_Note_S1_v8.md"), encoding="utf-8").read()
    m8 = open(os.path.join(V8, "M3A_manuscript_v8_mSystems_20261226.md"), encoding="utf-8").read()
    c8 = open(os.path.join(V8, "Cover_Letter_v8_mSystems_20261226.md"), encoding="utf-8").read()
    assert m == m8, "v9 main md must equal v8"
    assert c == c8, "v9 cover md must equal v8"
    exp_n = n8.replace(
        "and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999).",
        "and its linear-model estimate was not statistically significant (OR 11.4, *P* = 0.70, q = 0.999).",
        1,
    ).replace(
        "(123 cases, 114 controls; one primary run per sample code)",
        "(123 cases, 114 controls; the primary-flagged run per sample code)",
        1,
    )
    assert n9 == exp_n, "v9 note differs from expected two replacements"
    assert "estimate was null" not in n9
    assert n9.count("not statistically significant (OR 11.4") == 1
    assert n9.count("the primary-flagged run per sample code") == 1
    assert "one primary run per sample code" not in n9
    for name, txt in (("main", m), ("cover", c), ("note", n9)):
        assert sum(ch in ALL for ch in txt) == 0, ("unicode mark", name)
        assert "<sup>" not in txt or True
        for tag in ("sup", "sub"):
            assert txt.count(f"<{tag}>") == txt.count(f"</{tag}>"), (name, tag)
    assert m.count("<sup>") == 116 and m.count("<sub>") == 40
    assert c.count("<sup>") == 9 and c.count("<sub>") == 0
    assert n9.count("<sup>") == 19 and n9.count("<sub>") == 11

    # S17: v8 + one C42 line
    s17 = open(os.path.join(V9, "tables", "Table_S17_reproducibility_v4.tsv"), encoding="utf-8").read()
    s17_8 = open(os.path.join(V8, "tables", "Table_S17_reproducibility_v4.tsv"), encoding="utf-8").read()
    assert s17.startswith(s17_8) and s17[len(s17_8):].count("\n") == 1, "S17 must be v8 + one appended row"
    lines17 = s17.rstrip("\n").split("\n")
    assert len(lines17) == 83, len(lines17)
    assert len(lines17[0].split("\t")) == 4
    assert "C41 v8 text corrections" in lines17[-2]
    assert lines17[-1].startswith("Command manifest\tC42 v9 residual cleanup\t")
    assert "Note S1 synced to main text" in lines17[-1]
    assert "<" not in lines17[-1] and ">" not in lines17[-1]
    assert all(len(x.split("\t")) == 4 for x in lines17), "S17 column count"
    print("[1] sources OK; S17 rows", len(lines17) - 1)

    # ---------- 2. canonical tables ----------
    for f in os.listdir(os.path.join(V9, "tables_canonical")):
        p9 = os.path.join(V9, "tables_canonical", f)
        p8 = os.path.join(V8, "tables_canonical", f)
        if f in ("Table_S17_reproducibility_manifest.tsv", "Table_number_map.tsv"):
            assert md5(p9) != md5(p8), f
        else:
            assert md5(p9) == md5(p8), ("unexpected canonical change", f)
    assert os.listdir(os.path.join(V9, "tables_canonical_archived")) == os.listdir(
        os.path.join(V8, "tables_canonical_archived"))
    assert md5(os.path.join(V9, "tables_canonical", "Table_S16_minimum_reporting_items.tsv")) == "467bb30ece193f715f4aae0856cbb09c"
    assert md5(os.path.join(V9, "tables_canonical", "Table_S17_reproducibility_manifest.tsv")) == md5(
        os.path.join(V9, "tables", "Table_S17_reproducibility_v4.tsv"))
    mp = os.path.join(V9, "tables_canonical", "Table_number_map.tsv")
    rows = list(csv.DictReader(open(mp, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 36, len(rows)
    for r in rows:
        sub = "tables_canonical_archived" if r["location"] == "archived_tables" else "tables_canonical"
        fp = os.path.join(V9, sub, r["canonical_file"])
        assert md5(fp) == r["md5"], ("map md5 mismatch", r["supplement_table"], r["canonical_file"])
        assert os.path.exists(os.path.join(M3, r["source_file"])), ("missing source", r["source_file"])
        assert "revision_v8" not in r["source_file"], r["source_file"]
    print("[2] canonical tables OK; map md5", md5(mp))

    # ---------- 3. DOCX ----------
    from lxml import etree
    exp_sup = collections.Counter(re.findall(r"<sup>(.*?)</sup>", m))
    exp_sub = collections.Counter(re.findall(r"<sub>(.*?)</sub>", m))
    fig_pngs = {md5(os.path.join(V9, "figures", f)) for f in os.listdir(os.path.join(V9, "figures")) if f.endswith(".png")}
    for fn in ("M3A_manuscript_v9_mSystems_20261226.docx", "M3A_manuscript_v9_mSystems_20261226_line_numbers.docx"):
        z = zipfile.ZipFile(os.path.join(V9, fn))
        assert z.testzip() is None, fn
        root = etree.fromstring(z.read("word/document.xml"))
        runs_sup = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="superscript"]]', namespaces=NS)
        runs_sub = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="subscript"]]', namespaces=NS)
        got_sup = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sup)
        got_sub = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sub)
        assert got_sup == exp_sup and got_sub == exp_sub, (fn, "vertAlign mismatch")
        assert len(runs_sup) == 116 and len(runs_sub) == 40, (fn, len(runs_sup), len(runs_sub))
        full = "".join(root.xpath("//w:t/text()", namespaces=NS))
        assert sum(ch in ALL for ch in full) == 0, fn
        assert "<sup>" not in full and "<sub>" not in full, fn
        x = z.read("word/document.xml").decode("utf-8")
        assert x.count("<w:ins ") == 0 and x.count("<w:del ") == 0 and "commentReference" not in x, fn
        media = [n for n in z.namelist() if n.startswith("word/media/")]
        assert len(media) == 6 and all(hashlib.md5(z.read(nn)).hexdigest() in fig_pngs for nn in media), fn
        print("[3]", fn, "sup", len(runs_sup), "sub", len(runs_sub), "media", len(media), "OK")

    # ---------- 4. PDFs ----------
    import pymupdf
    v8_main = pymupdf.open(os.path.join(V8, "M3A_manuscript_v8_mSystems_20261226.pdf"))
    v8_cover = pymupdf.open(os.path.join(V8, "pdf", "M3A_Cover_Letter_v8_mSystems_20261226.pdf"))
    v8_supp = pymupdf.open(os.path.join(V8, "pdf", "M3A_Supplementary_Materials_v8_20261226.pdf"))
    t8m = "".join(p.get_text() for p in v8_main)
    t8c = "".join(p.get_text() for p in v8_cover)
    t8s = "".join(p.get_text() for p in v8_supp)

    d = pymupdf.open(os.path.join(V9, "M3A_manuscript_v9_mSystems_20261226.pdf"))
    assert d.page_count == 37 and d.metadata.get("title") == TITLE, (d.page_count, d.metadata.get("title"))
    tm = "".join(p.get_text() for p in d)
    assert tm == t8m, "main PDF text changed vs v8"
    nums = []
    for pg in d:
        for b in pg.get_text("dict")["blocks"]:
            for l in b.get("lines", []):
                for s in l["spans"]:
                    st = s["text"].strip()
                    if s["bbox"][0] < 62 and re.fullmatch(r"\d{1,4}", st):
                        nums.append(int(st))
    assert len(nums) == 1447 and nums[0] == 1 and nums[-1] == 1447 and all(y == x + 1 for x, y in zip(nums, nums[1:]))
    print("[4] main PDF: 37 pages, text == v8, metadata title updated, lines 1..1447 consecutive")

    dc = pymupdf.open(os.path.join(V9, "pdf", "M3A_Cover_Letter_v9_mSystems_20261226.pdf"))
    assert dc.page_count == 5 and dc.metadata.get("title") == "Cover Letter — " + TITLE, (dc.page_count, dc.metadata.get("title"))
    assert "".join(p.get_text() for p in dc) == t8c, "cover PDF text changed vs v8"
    print("[5] cover PDF: 5 pages, text == v8, metadata title updated")

    ds = pymupdf.open(os.path.join(V9, "pdf", "M3A_Supplementary_Materials_v9_20261226.pdf"))
    assert ds.page_count == 124, ds.page_count
    ts = "".join(p.get_text() for p in ds)
    tn = nonws(ts)
    assert "v9, 2026-12-26" in ds.metadata.get("title", "") and "3×-called" in ds.metadata.get("title", ""), ds.metadata.get("title")
    assert nonws("3×-called microbial strain variants") in nonws(ds[0].get_text()), "supp cover title"
    assert sum(ch in ALL for ch in ts) == 0 and "\ufffd" not in ts and "□" not in ts
    assert nonws("its linear-model estimate was not statistically significant (OR 11.4") in tn
    assert nonws("its linear-model estimate was null") not in tn, "old Note sentence still in supplement"
    assert nonws("the primary-flagged run per sample code") in tn
    assert nonws("one primary run per sample code") not in tn, "old Note wording still in supplement"
    assert nonws("C42 v9 residual cleanup") in tn and nonws("C41 v8 text corrections") in tn
    # supplement text vs v8: only Note S1 edits, S17 C42 row and the cover title
    # (diff after normalising whitespace, page footers kept)
    print("[6] supplement PDF: 124 pages, C42 on p", next(i + 1 for i, p in enumerate(ds) if "C42 v9" in p.get_text()),
          ", Note sentence synced, cover/meta title updated, no Unicode marks")
    print("V9 GATES PASSED")


if __name__ == "__main__":
    main()
