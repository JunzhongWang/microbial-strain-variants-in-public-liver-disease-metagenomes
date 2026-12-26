#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v8 text gates: text corrections (Package A + AI statement) on top of v7.

Checks (all assertions):
  1. v8 sources (main md, Note S1, Cover Letter, Table S16 build source) contain
     zero Unicode super/subscript characters and zero literal <sup>/<sub> leaks;
     tag counts are v7 + 3 new <sup> (the three e^{-lambda} exponents).
  2. Old erroneous strings are absent and the new agreed strings are present in
     the main md / Cover Letter, with word counts Abstract 250, Importance 146
     (<= journal limits) and the Cover Letter quoting the same counts.
  3. Canonical tables: only S17 and the number map differ from v7; S16 equals v6
     byte-for-byte; every map row md5 matches the delivered canonical file and
     its source path exists; S17 carries C40 (v7) and C41 (v8).
  4. DOCX and line-numbered DOCX: native w:vertAlign runs match the source tag
     multisets (116 sup / 40 sub), no Unicode marks/tags, no revisions/comments,
     6 embedded figures identical to the figure folder.
  5. PDFs: main 37 pages, Cover 5, Supplement 124; no Unicode marks, literal
     tags, replacement glyphs; old strings absent, new strings present in the
     whitespace-normalised text; margin line numbers consecutive 1..1447.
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
V7 = os.path.join(M3, "docs", "revision_v7")
V8 = os.path.join(M3, "docs", "revision_v8")

MAIN = "M3A_manuscript_v8_mSystems_20261226.md"
COVER = "Cover_Letter_v8_mSystems_20261226.md"
NOTE = "Supplementary_Note_S1_v8.md"

SUP = "⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻⁼⁽⁾ⁿⁱ"
SUB = "₀₁₂₃₄₅₆₇₈₉₊₋₌₍₎ₐₑₒₓₔₕₖₗₘₙₚₛₜ"
ALL = SUP + SUB
NS = {"w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main"}


def md5(p):
    return hashlib.md5(open(p, "rb").read()).hexdigest()


def nonws(s):
    return re.sub(r"\s+", "", s)


def main():
    # ---------- 1. sources ----------
    m = open(os.path.join(V8, MAIN), encoding="utf-8").read()
    c = open(os.path.join(V8, COVER), encoding="utf-8").read()
    n = open(os.path.join(V8, NOTE), encoding="utf-8").read()
    s16src = open(os.path.join(V8, "tables", "Table_S15_minimum_reporting.tsv"), encoding="utf-8").read()
    for name, txt in (("main", m), ("cover", c), ("note", n), ("S16", s16src)):
        assert sum(ch in ALL for ch in txt) == 0, ("unicode mark in v8 source", name)
    assert n == open(os.path.join(V7, "Supplementary_Note_S1_v7.md"), encoding="utf-8").read(), "Note unchanged in v8"
    m7 = open(os.path.join(V7, "M3A_manuscript_v7_mSystems_20261226.md"), encoding="utf-8").read()
    assert m.count("<sup>") == m7.count("<sup>") + 3 == 116, (m.count("<sup>"), m7.count("<sup>"))
    assert m.count("<sub>") == m7.count("<sub>") == 40, (m.count("<sub>"),)
    assert c.count("<sup>") == 9 and c.count("<sub>") == 0
    assert n.count("<sup>") == 19 and n.count("<sub>") == 11
    assert s16src.count("<sup>") == 1 and s16src.count("<sub>") == 1
    for tag in ("sup", "sub"):
        for name, txt in (("main", m), ("cover", c), ("note", n), ("S16", s16src)):
            assert txt.count(f"<{tag}>") == txt.count(f"</{tag}>"), (name, tag)
    assert "e^{" not in m and "e^{" not in c and "e^{" not in n

    # ---------- 2. old strings gone, new ones present ----------
    absent_main = [
        "A detectability boundary for microbial strain variants",
        "the 80%-power boundary δ80 for a coherent, sign-consistent shift ranged",
        "meta-analysis 0.97, 95% CI 0.94–0.99",
        "may not permit reliable genotype calling",
        "and few species entered testing.",
        "At these depths (4.8–7.4 Gb), detectability limits strain-level inference.",
        "gives the depth for 80% callable samples.",
        "we analyze one primary run per subject",
        "one primary run per sample code",
        "run accession alone classifies outcome with AUC 0.953",
        "consistent with LD or small-sample structure",
        "Beyond these, no orthogonal variant caller was compared, the read-share proxy",
        "For each code we retained one run (a primary-run flag",
        "largest number of called sites",
        "uses the 308 of the 314 deposited runs that have genotype calls in the dosage matrix; six additional",
        "Three sensitivity analyses used the three largest blocks",
        "No data were generated, no analyses were performed",
        "language tool to improve the clarity and readability",
    ]
    for s in absent_main:
        assert s not in m, ("old string still in main", s)
    present_main = [
        "**A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes**",
        "(GT-Pro, 3× calls)",
        "95% confidence interval 0.94–0.99",
        "may not permit reliable calling",
        "and few species were testable.",
        "At 4.8–7.4 Gb, detectability limits strain-level inference.",
        "gives the depth for 80% callable samples under 3× GT-Pro calls.",
        "we analyze the primary-flagged run for each sample code",
        "the primary-flagged run per sample code",
        "with an area under the receiver operating characteristic curve (AUC) of 0.953",
        "consistent with linkage disequilibrium (LD) or small-sample structure (Table S32)",
        "so δ80 and D_eff are anchored to the 3× GT-Pro calling pipeline and would shift with another caller",
        "Of the 308 runs with genotype calls, 237 carried the primary flag in the deposited sample metadata, one per sample code",
        "(the 237 primary runs plus 71 non-primary replicate libraries)",
        "Three sensitivity analyses used the two largest blocks (102506, 102321) and the block with an excess of *P* < 0.05 sites (103681):",
        "1 − e<sup>−λ</sup>(1 + λ + λ<sup>2</sup>/2)",
        "1 − e<sup>−λ_is</sup>(1 + λ_is + λ_is<sup>2</sup>/2)",
        "**Use of artificial intelligence.** Artificial intelligence (AI)-based tools were used during this work to assist with drafting and debugging analysis code",
    ]
    for s in present_main:
        assert s in m, ("new string missing in main", s)
    assert m.count("1 − e<sup>−λ</sup>(1 + λ + λ<sup>2</sup>/2)") == 2
    assert m.count("1 − e<sup>−λ_is</sup>(1 + λ_is + λ_is<sup>2</sup>/2)") == 1

    absent_cover = [
        '"A detectability boundary for microbial strain variants in public liver disease metagenomes,"',
        "The revised Abstract is 249 words and the Importance is 142 words.",
        "and the same pattern without kinship or in a per-SNP complete-case Wald test (526, 1,332 and 733 sites at *P* < 0.05 in blocks 103681, 102506 and 102321, against 629, 1,288 and 799 at baseline).",
    ]
    for s in absent_cover:
        assert s not in c, ("old string still in cover", s)
    present_cover = [
        '"A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes,"',
        "a linear model without kinship left 633, 1,235 and 735 sites at *P* < 0.05",
        "a per-SNP complete-case Wald test deleting samples with a missing genotype left 526, 1,332 and 733 sites (baseline 629, 1,288 and 799).",
    ]
    for s in present_cover:
        assert s in c, ("new string missing in cover", s)

    # word counts: Abstract 250 (limit 250), Importance 146 (limit 150)
    a, b, k = m.find("## Abstract"), m.find("**Importance**"), m.find("**Keywords**")
    ab = re.sub(r"<[^>]+>|\*", "", m[a + len("## Abstract"):b]).strip()
    imp = re.sub(r"<[^>]+>|\*", "", m[b + len("**Importance**"):k]).strip()
    naw, niw = len(ab.split()), len(imp.split())
    assert (naw, niw) == (250, 146), (naw, niw)
    assert f"The revised Abstract is {naw} words and the Importance is {niw} words." in c
    print("[1-2] source text/word-count gates OK (Abstract", naw, "| Importance", niw, ")")

    # ---------- 3. canonical tables ----------
    for f in os.listdir(os.path.join(V8, "tables_canonical")):
        p8 = os.path.join(V8, "tables_canonical", f)
        p7 = os.path.join(V7, "tables_canonical", f)
        if f in ("Table_S17_reproducibility_manifest.tsv", "Table_number_map.tsv"):
            assert md5(p8) != md5(p7), f
        else:
            assert md5(p8) == md5(p7), ("unexpected canonical change", f)
    assert os.listdir(os.path.join(V8, "tables_canonical_archived")) == os.listdir(
        os.path.join(V7, "tables_canonical_archived"))
    assert md5(os.path.join(V8, "tables_canonical_archived",
                            "Table_S13_shrinkage_per_species_archived.tsv")) == md5(
        os.path.join(V7, "tables_canonical_archived", "Table_S13_shrinkage_per_species_archived.tsv"))
    s16 = open(os.path.join(V8, "tables_canonical", "Table_S16_minimum_reporting_items.tsv"), encoding="utf-8").read()
    assert "<sup>" not in s16 and "<sub>" not in s16 and "log₁₀" in s16 and "(c/δ*)²" in s16
    assert md5(os.path.join(V8, "tables_canonical", "Table_S16_minimum_reporting_items.tsv")) == md5(
        os.path.join(V6, "tables_canonical", "Table_S16_minimum_reporting_items.tsv"))
    s17 = open(os.path.join(V8, "tables_canonical", "Table_S17_reproducibility_manifest.tsv"), encoding="utf-8").read()
    lines17 = s17.rstrip("\n").split("\n")
    assert len(lines17) == 82, len(lines17)
    assert len(lines17[0].split("\t")) == 4
    assert "C40 v7 Unicode superscript/subscript to true typesetting markup" in lines17[-2]
    assert "C41 v8 text corrections" in lines17[-1]
    assert "<" not in lines17[-1] and ">" not in lines17[-1]
    assert md5(os.path.join(V8, "tables_canonical", "Table_S17_reproducibility_manifest.tsv")) == md5(
        os.path.join(V8, "tables", "Table_S17_reproducibility_v4.tsv"))
    # map: every row's md5 matches the canonical file; sources exist; v8 paths only
    mp = os.path.join(V8, "tables_canonical", "Table_number_map.tsv")
    rows = list(csv.DictReader(open(mp, encoding="utf-8"), delimiter="\t"))
    assert len(rows) == 36, len(rows)
    for r in rows:
        sub = "tables_canonical_archived" if r["location"] == "archived_tables" else "tables_canonical"
        fp = os.path.join(V8, sub, r["canonical_file"])
        assert md5(fp) == r["md5"], ("map md5 mismatch", r["supplement_table"], r["canonical_file"])
        assert os.path.exists(os.path.join(M3, r["source_file"])), ("missing source", r["source_file"])
        assert "revision_v7" not in r["source_file"], r["source_file"]
    assert any(r["supplement_table"] == "S17" and r["md5"] == md5(
        os.path.join(V8, "tables_canonical", "Table_S17_reproducibility_manifest.tsv")) for r in rows)
    print("[3] canonical tables/map gates OK (S17 rows", len(lines17) - 1, ")")

    # ---------- 4. DOCX ----------
    from lxml import etree
    exp_sup = collections.Counter(re.findall(r"<sup>(.*?)</sup>", m))
    exp_sub = collections.Counter(re.findall(r"<sub>(.*?)</sub>", m))
    fig_pngs = {md5(os.path.join(V8, "figures", f)) for f in os.listdir(os.path.join(V8, "figures"))
                if f.endswith(".png")}
    for fn in ("M3A_manuscript_v8_mSystems_20261226.docx",
               "M3A_manuscript_v8_mSystems_20261226_line_numbers.docx"):
        z = zipfile.ZipFile(os.path.join(V8, fn))
        assert z.testzip() is None, fn
        root = etree.fromstring(z.read("word/document.xml"))
        runs_sup = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="superscript"]]', namespaces=NS)
        runs_sub = root.xpath('//w:r[w:rPr/w:vertAlign[@w:val="subscript"]]', namespaces=NS)
        got_sup = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sup)
        got_sub = collections.Counter("".join(r.xpath(".//w:t/text()", namespaces=NS)) for r in runs_sub)
        assert got_sup == exp_sup, (fn, got_sup - exp_sup, exp_sup - got_sup)
        assert got_sub == exp_sub, (fn, got_sub - exp_sub, exp_sub - got_sub)
        assert len(runs_sup) == 116 and len(runs_sub) == 40, (fn, len(runs_sup), len(runs_sub))
        full = "".join(root.xpath("//w:t/text()", namespaces=NS))
        assert sum(ch in ALL for ch in full) == 0, fn
        assert "<sup>" not in full and "<sub>" not in full, fn
        x = z.read("word/document.xml").decode("utf-8")
        assert x.count("<w:ins ") == 0 and x.count("<w:del ") == 0, fn
        assert "commentReference" not in x, fn
        media = [n for n in z.namelist() if n.startswith("word/media/")]
        assert len(media) == 6, (fn, media)
        for nn in media:
            assert hashlib.md5(z.read(nn)).hexdigest() in fig_pngs, (fn, nn)
        print("[4]", fn, "sup", len(runs_sup), "sub", len(runs_sub), "media", len(media), "OK")

    # ---------- 5. PDFs ----------
    import pymupdf
    main_pdf = os.path.join(V8, "M3A_manuscript_v8_mSystems_20261226.pdf")
    spec = [
        (main_pdf, 37,
         ["A detectability boundary for 3×-called microbial strain variants in public liver disease metagenomes",
          "(GT-Pro, 3× calls)",
          "gives the depth for 80% callable samples under 3× GT-Pro calls.",
          "we analyze the primary-flagged run for each sample code",
          "the primary-flagged run per sample code",
          "area under the receiver operating characteristic curve (AUC) of 0.953",
          "consistent with linkage disequilibrium (LD) or small-sample structure",
          "so δ80 and D_eff are anchored to the 3× GT-Pro calling pipeline and would shift with another caller",
          "Of the 308 runs with genotype calls, 237 carried the primary flag in the deposited sample metadata, one per sample code",
          "the 237 primary runs plus 71 non-primary replicate libraries",
          "Three sensitivity analyses used the two largest blocks (102506, 102321) and the block with an excess of",
          "Use of artificial intelligence. Artificial intelligence (AI)-based tools were used during this work",
          "95% confidence interval 0.94–0.99",
          ],
         ["three largest blocks", "priority: the run with the largest", "e^{",
          "A detectability boundary for microbial strain variants",
          "No data were generated, no analyses were performed",
          "one primary run per sample code", "one primary run per subject"]),
        (os.path.join(V8, "pdf", "M3A_Cover_Letter_v8_mSystems_20261226.pdf"), 5,
         ["3×-called microbial strain variants",
          "a linear model without kinship left 633, 1,235 and 735 sites",
          "a per-SNP complete-case Wald test deleting samples with a missing genotype left 526, 1,332 and 733 sites",
          "The revised Abstract is 250 words and the Importance is 146 words."],
         ["The revised Abstract is 249 words", "without kinship or in a per-SNP"]),
        (os.path.join(V8, "pdf", "M3A_Supplementary_Materials_v8_20261226.pdf"), 124,
         ["C41 v8 text corrections", "C40 v7 Unicode superscript/subscript"],
         ["three largest blocks", "e^{"]),
    ]
    for rel_or_path, pages, needles, banned in spec:
        path = rel_or_path if os.path.isabs(rel_or_path) else os.path.join(V8, rel_or_path)
        d = pymupdf.open(path)
        assert d.page_count == pages, (path, d.page_count, pages)
        t = "".join(p.get_text() for p in d)
        tn = nonws(t)
        assert sum(ch in ALL for ch in t) == 0, path
        assert "\ufffd" not in t and "□" not in t, path
        if path.endswith(".pdf") and "Supplementary" not in path:
            # literal tags must not leak in the built PDFs (supp tables legitimately contain placeholders like <cohort>)
            assert "<sup>" not in tn and "</sup>" not in tn and "<sub>" not in tn and "</sub>" not in tn, path
        for nd in needles:
            assert nonws(nd) in tn, (os.path.basename(path), nd)
        for bd in banned:
            assert nonws(bd) not in tn, (os.path.basename(path), "old string present:", bd)
        print("[5]", os.path.basename(path), "pages", d.page_count, "OK")

    # margin line numbers in main PDF (line-numbered layout): 1..1447 consecutive
    d = pymupdf.open(main_pdf)
    nums = []
    for pg in d:
        for b in pg.get_text("dict")["blocks"]:
            for l in b.get("lines", []):
                for s in l["spans"]:
                    st = s["text"].strip()
                    if s["bbox"][0] < 62 and re.fullmatch(r"\d{1,4}", st):
                        nums.append(int(st))
    assert len(nums) == 1447 and nums[0] == 1 and nums[-1] == 1447, (len(nums), nums[:3], nums[-3:])
    assert all(y == x + 1 for x, y in zip(nums, nums[1:])), "line numbers not consecutive"
    assert d.page_count == 37
    print("[6] margin line numbers 1..1447 consecutive OK")
    print("V8 GATES PASSED")


if __name__ == "__main__":
    main()
