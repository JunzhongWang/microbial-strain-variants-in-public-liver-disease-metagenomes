#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Create docs/revision_v10 (v10) from docs/revision_v9.

2026-12-26 (v10): remove the internal draft change log (S17 rows C34-C42)
from the submission-facing reproducibility manifest.
  * S17 keeps the 33 analysis-command rows C01-C33 only.
  * The full pre-removal S17 (with C34-C42) is archived inside the project as
    docs/archive/Table_S17_reproducibility_with_changelog_20261226.tsv.
  * Text, figures, all other tables and canonical tables are unchanged.
"""
import hashlib
import os
import shutil
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
V9 = os.path.join(ROOT, "docs", "revision_v9")
V10 = os.path.join(ROOT, "docs", "revision_v10")
ARCH = os.path.join(ROOT, "docs", "archive")
ARCH_S17 = os.path.join(ARCH, "Table_S17_reproducibility_with_changelog_20261226.tsv")

MAIN9 = "M3A_manuscript_v9_mSystems_20261226.md"
MAIN10 = "M3A_manuscript_v10_mSystems_20261226.md"
COVER9 = "Cover_Letter_v9_mSystems_20261226.md"
COVER10 = "Cover_Letter_v10_mSystems_20261226.md"
NOTE9 = "Supplementary_Note_S1_v9.md"
NOTE10 = "Supplementary_Note_S1_v10.md"
S17 = os.path.join("tables", "Table_S17_reproducibility_v4.tsv")


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def cnum(line):
    if not line.startswith("Command manifest\tC"):
        return None
    tok = line.split("\t")[1].split()[0]
    try:
        return int(tok[1:])
    except ValueError:
        return None


def main():
    if os.path.exists(V10):
        sys.exit("docs/revision_v10 already exists; refusing to overwrite")
    if os.path.exists(ARCH_S17):
        sys.exit("archive S17 already exists; refusing to overwrite")

    os.makedirs(os.path.join(V10, "pdf"))
    for d in ("figures", "tables", "tables_canonical_archived"):
        shutil.copytree(os.path.join(V9, d), os.path.join(V10, d))
    for src, dst in ((MAIN9, MAIN10), (COVER9, COVER10), (NOTE9, NOTE10)):
        shutil.copyfile(os.path.join(V9, src), os.path.join(V10, dst))
        assert md5(os.path.join(V9, src)) == md5(os.path.join(V10, dst)), src

    # S17: archive the full v9 table (with the draft change log), then drop C34-C42
    s9 = open(os.path.join(V9, S17), encoding="utf-8", newline="").read()
    os.makedirs(ARCH, exist_ok=True)
    with open(ARCH_S17, "w", encoding="utf-8", newline="") as f:
        f.write(s9)
    assert md5(ARCH_S17) == md5(os.path.join(V9, S17))

    lines = s9.splitlines(keepends=True)
    keep, drop = [], []
    for ln in lines:
        n = cnum(ln)
        if n is not None and 34 <= n <= 42:
            drop.append(n)
        else:
            keep.append(ln)
    assert drop == list(range(34, 43)), drop
    s10 = "".join(keep)
    assert s10.endswith("\n")
    assert s10.count("\n") == len(lines) - len(drop)
    for tok in ("C34 v5", "C35 v5b", "C36 v5c", "C37 v6", "C38 v6b", "C39 v6c",
                "C40 v7", "C41 v8", "C42 v9"):
        assert tok not in s10, tok
    assert "scripts/v5" not in s10 and "scripts/v6" not in s10 and "scripts/v7" not in s10
    assert "scripts/v8" not in s10 and "scripts/v9" not in s10
    assert sum(1 for ln in keep if cnum(ln) is not None) == 33
    # column integrity; no rich-text markup tags in cells (placeholders such as
    # <cohort> are plain text for the S17 PDF builder and are kept as in v9)
    body = s10.rstrip("\n").split("\n")
    assert body[0].split("\t")[0] == "section"
    assert all(len(x.split("\t")) == 4 for x in body), "S17 column count"
    for tag in ("<sup>", "</sup>", "<sub>", "</sub>", "<b>", "</b>", "<i>", "</i>"):
        assert tag not in s10, tag
    open(os.path.join(V10, S17), "w", encoding="utf-8", newline="").write(s10)

    print("v10 main md5:", md5(os.path.join(V10, MAIN10)), "(= v9:", md5(os.path.join(V9, MAIN9)) + ")")
    print("v10 cover md5:", md5(os.path.join(V10, COVER10)))
    print("v10 note md5:", md5(os.path.join(V10, NOTE10)))
    print("archive S17 md5:", md5(ARCH_S17), "rows dropped:", len(drop))
    print("v10 S17 md5:", md5(os.path.join(V10, S17)), "rows:", len(body) - 1)
    print("figures identical to v9:", all(
        md5(os.path.join(V10, "figures", f)) == md5(os.path.join(V9, "figures", f))
        for f in os.listdir(os.path.join(V10, "figures"))
    ))


if __name__ == "__main__":
    main()
