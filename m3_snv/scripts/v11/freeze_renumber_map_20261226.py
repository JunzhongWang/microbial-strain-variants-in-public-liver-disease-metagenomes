#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v11 (2026-12-26): freeze the old->new supplementary numbering map.

Input : docs/revision_v10/M3A_manuscript_v10_mSystems_20261226.md (body only,
        i.e. before "## Supplementary figure and table legends")
Rule  : tables S1..S32 and figures S1..S7 are numbered by first citation in
        the main text (abstract/results/methods).  Panel letters are preserved
        (old S11A/B -> new S23A/B; old S3A/B/C -> new S11A/B/C).
Output: scripts/v11/renumber_map_20261226.tsv  (the single frozen source of
        truth; every later v11 script reads this file and never re-derives it)
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
V10_MD = os.path.join(ROOT, "docs", "revision_v10",
                      "M3A_manuscript_v10_mSystems_20261226.md")
OUT = os.path.join(HERE, "renumber_map_20261226.tsv")
CUT_MARK = "\n## Supplementary figure and table legends"

TABLE_BODY = r"S\d+[A-C]?(?:(?:\s*,\s*|\s+and\s+|\s*[–—-]\s*)(?:S\d+[A-C]?|[A-C](?![A-Za-z0-9])))*"
RE_TABLE = re.compile(r"\bTables?\s+(" + TABLE_BODY + r")")
RE_FIG = re.compile(r"\b(?:Figs?\.?|Figures?)\s+(" + TABLE_BODY + r")")


def expand_numbers(body):
    """Return the numbers (in order) covered by a reference body."""
    nums = []
    parts = re.split(r"(\s*,\s*|\s+and\s+|\s*[–—-]\s*)", body)
    toks = parts[0::2]
    seps = parts[1::2]
    prev = None
    for i, tok in enumerate(toks):
        tok = tok.strip()
        m = re.fullmatch(r"S(\d+)([A-C]?)", tok)
        if not m:
            # panel continuation such as the "B" in S4A–B: no new number
            continue
        n = int(m.group(1))
        if i > 0 and re.search(r"[–—-]", seps[i - 1]) and prev is not None:
            # a numeric range a–b: cover every number in between
            for k in range(prev[0], n + 1):
                if k not in [x for x, _ in nums]:
                    nums.append((k, ""))
        else:
            if (n, m.group(2)) not in nums:
                nums.append((n, m.group(2)))
        prev = (n, m.group(2))
    return [n for n, _ in nums]


def main():
    text = open(V10_MD, encoding="utf-8").read()
    assert CUT_MARK in text
    body = text[:text.index(CUT_MARK)]
    lines = body.split("\n")

    sec = ""
    sec_of = {}
    for i, line in enumerate(lines, 1):
        m = re.match(r"^#{2,3}\s+(.*)", line)
        if m:
            sec = m.group(1).strip()
        sec_of[i] = sec

    # tables ---------------------------------------------------------------
    order_t, first_t = [], {}
    for i, line in enumerate(lines, 1):
        for m in RE_TABLE.finditer(line):
            for n in expand_numbers(m.group(1)):
                if n not in first_t:
                    first_t[n] = (i, m.group(0), sec_of[i])
                    order_t.append(n)
    assert len(order_t) == 32 and sorted(order_t) == list(range(1, 33)), order_t

    # figures --------------------------------------------------------------
    order_f, first_f = [], {}
    for i, line in enumerate(lines, 1):
        for m in RE_FIG.finditer(line):
            if "S" not in m.group(1):
                continue                      # main-text figure (Fig. 2 etc.)
            for n in expand_numbers(m.group(1)):
                if n not in first_f:
                    first_f[n] = (i, m.group(0), sec_of[i])
                    order_f.append(n)
    assert len(order_f) == 7 and sorted(order_f) == list(range(1, 8)), order_f

    # freeze ----------------------------------------------------------------
    rows = ["kind\told_label\tnew_label\told_number\tnew_number\tfirst_line\tfirst_section\tfirst_evidence"]
    tmap = {old: new for new, old in enumerate(order_t, 1)}
    fmap = {old: new for new, old in enumerate(order_f, 1)}
    # expected mapping agreed with the user (guard against silent drift)
    exp_t = {28: 1, 19: 2, 30: 3, 31: 4, 1: 5, 25: 6, 22: 7, 23: 8, 24: 9, 2: 10,
             3: 11, 5: 12, 4: 13, 6: 14, 20: 15, 29: 16, 7: 17, 18: 18, 32: 19,
             10: 20, 26: 21, 27: 22, 11: 23, 12: 24, 13: 25, 14: 26, 15: 27,
             9: 28, 8: 29, 21: 30, 16: 31, 17: 32}
    exp_f = {1: 1, 7: 2, 2: 3, 3: 4, 4: 5, 5: 6, 6: 7}
    assert tmap == exp_t, tmap
    assert fmap == exp_f, fmap

    for n in order_t:
        ln, ev, sc = first_t[n]
        rows.append(f"table\tS{n}\tS{tmap[n]}\t{n}\t{tmap[n]}\t{ln}\t{sc}\t{ev}")
    for n in order_f:
        ln, ev, sc = first_f[n]
        rows.append(f"figure\tS{n}\tS{fmap[n]}\t{n}\t{fmap[n]}\t{ln}\t{sc}\t{ev}")
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")
    print("frozen map:", OUT)
    print("tables :", " ".join(f"S{old}->S{new}" for old, new in tmap.items()))
    print("figures:", " ".join(f"S{old}->S{new}" for old, new in fmap.items()))


if __name__ == "__main__":
    main()
