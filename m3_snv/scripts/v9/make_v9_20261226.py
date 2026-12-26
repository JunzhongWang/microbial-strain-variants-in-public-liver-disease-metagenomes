#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create docs/revision_v9 (v9) from docs/revision_v8.

2026-12-26 (v9): residual cleanup after the Claude reviewer-2 verification.
  * Supplementary Note S1: sync the 103990 sentence to the main text
    ("was null" -> "was not statistically significant") and the run-selection
    wording ("one primary run per sample code" -> "the primary-flagged run
    per sample code", matching v8 Methods).
  * S17 manifest: append C42 (v9 cleanup record).
  * The three PDF builders now carry the v8 3x-called title in their document
    metadata (and in the Supplementary Materials cover page), so the v9 PDFs
    are rebuilt with the current title.
No numbers, data, tables (except the S17 C42 row) or figures change.
"""
import hashlib
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V8 = os.path.join(ROOT, "docs", "revision_v8")
V9 = os.path.join(ROOT, "docs", "revision_v9")

MAIN8 = "M3A_manuscript_v8_mSystems_20261226.md"
MAIN9 = "M3A_manuscript_v9_mSystems_20261226.md"
COVER8 = "Cover_Letter_v8_mSystems_20261226.md"
COVER9 = "Cover_Letter_v9_mSystems_20261226.md"
NOTE8 = "Supplementary_Note_S1_v8.md"
NOTE9 = "Supplementary_Note_S1_v9.md"


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def rep(text, old, new, n, label):
    c = text.count(old)
    if c != n:
        sys.exit(f"REPLACE COUNT MISMATCH [{label}]: got {c}, expected {n}; old={old[:90]!r}")
    return text.replace(old, new)


def main():
    if os.path.exists(V9):
        sys.exit("docs/revision_v9 already exists; refusing to overwrite")
    os.makedirs(os.path.join(V9, "pdf"))
    for d in ("figures", "tables"):
        shutil.copytree(os.path.join(V8, d), os.path.join(V9, d))
    shutil.copytree(os.path.join(V8, "tables_canonical_archived"),
                    os.path.join(V9, "tables_canonical_archived"))

    # main md and cover md: text unchanged, v9 file names
    for src, dst in ((MAIN8, MAIN9), (COVER8, COVER9)):
        shutil.copyfile(os.path.join(V8, src), os.path.join(V9, dst))
        assert md5(os.path.join(V8, src)) == md5(os.path.join(V9, dst)), src

    # Supplementary Note S1: two evidence-based wording syncs
    note = open(os.path.join(V8, NOTE8), encoding="utf-8").read()
    note = rep(
        note,
        "and its linear-model estimate was null (OR 11.4, *P* = 0.70, q = 0.999).",
        "and its linear-model estimate was not statistically significant (OR 11.4, *P* = 0.70, q = 0.999).",
        1, "N1 note null wording",
    )
    note = rep(
        note,
        "(123 cases, 114 controls; one primary run per sample code)",
        "(123 cases, 114 controls; the primary-flagged run per sample code)",
        1, "N2 note primary-flagged",
    )
    assert "estimate was null" not in note
    assert note.count("<sup>") == 19 and note.count("<sub>") == 11
    open(os.path.join(V9, NOTE9), "w", encoding="utf-8", newline="").write(note)

    # S17: append C42
    s17p = os.path.join(V9, "tables", "Table_S17_reproducibility_v4.tsv")
    s = open(s17p, encoding="utf-8", newline="").read()
    assert s.endswith("\n")
    assert "C42 v9" not in s
    cols = [
        "Command manifest",
        "C42 v9 residual cleanup",
        "scripts/v9/make_v9_20261226.py ; scripts/v9/check_v9_text_gates.py",
        "Note S1 synced to main text; 3x-called title on supplement cover and PDF metadata. Text only.",
    ]
    assert all("\t" not in x and "\n" not in x for x in cols)
    assert all(("<" not in x and ">" not in x) for x in cols), "S17 cell must not contain angle brackets"
    s = s + "\t".join(cols) + "\n"
    open(s17p, "w", encoding="utf-8", newline="").write(s)

    print("v9 main md5:", md5(os.path.join(V9, MAIN9)), "(= v8:", md5(os.path.join(V8, MAIN8)) + ")")
    print("v9 cover md5:", md5(os.path.join(V9, COVER9)))
    print("v9 note md5:", md5(os.path.join(V9, NOTE9)))
    print("v9 S17 md5 :", md5(s17p))
    print("figures identical to v8:", all(
        md5(os.path.join(V9, "figures", f)) == md5(os.path.join(V8, "figures", f))
        for f in os.listdir(os.path.join(V9, "figures"))
    ))


if __name__ == "__main__":
    main()
