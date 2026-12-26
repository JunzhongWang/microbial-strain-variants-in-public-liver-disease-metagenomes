#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""v11 (2026-12-26): renumber supplementary tables/figures by first citation.

Reads docs/revision_v10 and the frozen map scripts/v11/renumber_map_20261226.tsv,
writes docs/revision_v11 (text renumbered, canonical/printed table sources
renumbered in place, supplementary figure files renamed, legend bullets sorted).
No analysis is re-run; no numerical value is changed.
"""
import hashlib
import os
import re
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
V10 = os.path.join(ROOT, "docs", "revision_v10")
V11 = os.path.join(ROOT, "docs", "revision_v11")
MAP = os.path.join(HERE, "renumber_map_20261226.tsv")

MAIN = ("M3A_manuscript_v10_mSystems_20261226.md", "M3A_manuscript_v11_mSystems_20261226.md")
COVER = ("Cover_Letter_v10_mSystems_20261226.md", "Cover_Letter_v11_mSystems_20261226.md")
NOTE = ("Supplementary_Note_S1_v10.md", "Supplementary_Note_S1_v11.md")
TSVS = [
    "Table_S1_site_level_summary_v4.tsv",
    "Table_S15_minimum_reporting.tsv",
    "Table_S17_reproducibility_v4.tsv",
]

BODY = (r"S\d+[A-C]?(?:(?:\s*,\s*|\s+and\s+|\s*[–—-]\s*)"
        r"(?:S\d+[A-C]?|[A-C](?![A-Za-z0-9])))*")
RE_REF = re.compile(r"(\bTables?|\bFigs?\.?|\bFigures?)(\s+)(" + BODY + r")")
RE_TOK = re.compile(r"S(\d+)([A-C]?)")

# Cover Letter: mixed main/supplementary figure list (does not start with S)
COVER_MIXED_OLD = "Figs. 1D, 3, 6, S3, S4, S5 and S6"
COVER_MIXED_NEW = "Figs. 1D, 3, 6, S4, S5, S6 and S7"


def md5(path):
    return hashlib.md5(open(path, "rb").read()).hexdigest()


def load_map():
    tmap, fmap = {}, {}
    lines = open(MAP, encoding="utf-8").read().rstrip("\n").split("\n")[1:]
    for ln in lines:
        kind, old, new, on, nn = ln.split("\t")[:5]
        (tmap if kind == "table" else fmap)[int(on)] = int(nn)
    assert sorted(tmap) == list(range(1, 33)) and sorted(tmap.values()) == list(range(1, 33))
    assert sorted(fmap) == list(range(1, 8)) and sorted(fmap.values()) == list(range(1, 8))
    return tmap, fmap


def map_body(body, mapping):
    """Map one reference body; returns (new_body, changed)."""
    parts = re.split(r"(\s*,\s*|\s+and\s+|\s*[–—-]\s*)", body)
    toks, seps = parts[0::2], parts[1::2]
    units = []
    i = 0
    while i < len(toks):
        t = toks[i].strip()
        m = RE_TOK.fullmatch(t)
        if not m:
            raise ValueError("unparsed token %r in %r" % (t, body))
        n, l = int(m.group(1)), m.group(2)
        if i < len(toks) - 1 and re.search(r"[–—-]", seps[i]):
            nxt = toks[i + 1].strip()
            mm = RE_TOK.fullmatch(nxt)
            if mm:
                units.append({"kind": "range", "a": n, "b": int(mm.group(1)),
                              "l": l or mm.group(2), "dash": seps[i]})
                i += 2
                continue
            if re.fullmatch(r"[A-C]", nxt):
                units.append({"kind": "panel", "n": n, "l1": l, "l2": nxt,
                              "dash": seps[i]})
                i += 2
                continue
        units.append({"kind": "single", "n": n, "l": l})
        i += 1

    items = []
    for u in units:
        if u["kind"] == "single":
            items.append((mapping[u["n"]], u["l"]))
        elif u["kind"] == "panel":
            k = mapping[u["n"]]
            for c in range(ord(u["l1"]), ord(u["l2"]) + 1):
                items.append((k, chr(c)))
        else:
            for k in range(u["a"], u["b"] + 1):
                items.append((mapping[k], u["l"]))

    # single contiguous range -> keep range notation if the image is still one
    if len(units) == 1 and units[0]["kind"] in ("range", "panel"):
        u = units[0]
        seq = items
        asc = [it for it in seq if it[0] == min(x[0] for x in seq)]
        nums = [x[0] for x in seq]
        if u["kind"] == "range":
            if nums == list(range(nums[0], nums[0] + len(nums))) and len(seq) > 1:
                return "S%d%s%sS%d%s" % (seq[0][0], seq[0][1], u["dash"], seq[-1][0], seq[-1][1])
        else:
            if len(seq) > 1 and len(set(nums)) == 1:
                return "S%d%s%s%s" % (seq[0][0], u["l1"], u["dash"], u["l2"])

    items_sorted = sorted(items, key=lambda x: (x[0], x[1]))
    rendered = ["S%d%s" % (n, l) for n, l in items_sorted]
    if len(rendered) == 1:
        return rendered[0]
    if len(rendered) == 2:
        return "%s and %s" % (rendered[0], rendered[1])
    return ", ".join(rendered[:-1]) + " and " + rendered[-1]


def renumber_text(text, kind, mapping, log):
    """Renumber every Table/Fig reference; kind 'table' or 'figure' selects map."""
    def repl(m):
        prefix, space, body = m.group(1), m.group(2), m.group(3)
        is_fig = prefix.startswith("Fig")
        if is_fig != (kind == "figure"):
            return m.group(0)
        new = map_body(body, mapping)
        if new != body:
            log.append((m.group(0), prefix + space + new))
        return prefix + space + new
    return RE_REF.sub(repl, text)


def main():
    if os.path.exists(V11):
        sys.exit("docs/revision_v11 already exists; refusing to overwrite")
    tmap, fmap = load_map()
    os.makedirs(V11)
    os.makedirs(os.path.join(V11, "pdf"))

    log = []

    # ---- markdown: main (tables + figures), cover, note -------------------
    for (src, dst), kinds in ((MAIN, ("table", "figure")), (COVER, ("table", "figure")),
                              (NOTE, ("table", "figure"))):
        t = open(os.path.join(V10, src), encoding="utf-8").read()
        if src.startswith("Cover"):
            assert t.count(COVER_MIXED_OLD) == 1, "cover mixed figure list"
            t = t.replace(COVER_MIXED_OLD, COVER_MIXED_NEW)
            log.append((COVER_MIXED_OLD, COVER_MIXED_NEW))
        for kind in kinds:
            t = renumber_text(t, kind, tmap if kind == "table" else fmap, log)
        open(os.path.join(V11, dst), "w", encoding="utf-8", newline="").write(t)

    # ---- main legends: sort bullets ascending by (new) label --------------
    p = os.path.join(V11, MAIN[1])
    lines = open(p, encoding="utf-8").read().split("\n")
    h = next(i for i, l in enumerate(lines) if l.startswith("## Supplementary figure and table legends"))
    e = next(i for i in range(h + 1, len(lines)) if lines[i].startswith("## "))
    figs, tabs, notes = [], [], []
    re_fig = re.compile(r"^- \*\*Figure S(\d+)\.\*\*")
    re_tab = re.compile(r"^- \*\*Table S(\d+)\.\*\*")
    re_note = re.compile(r"^- \*\*Supplementary Note ")
    for l in lines[h + 1:e]:
        if not l.strip():
            continue
        m = re_fig.match(l)
        if m:
            figs.append((int(m.group(1)), l))
            continue
        m = re_tab.match(l)
        if m:
            tabs.append((int(m.group(1)), l))
            continue
        if re_note.match(l):
            notes.append(l)
            continue
        raise SystemExit("unexpected legend line: " + l[:90])
    assert sorted(n for n, _ in figs) == list(range(1, 8)), [n for n, _ in figs]
    assert sorted(n for n, _ in tabs) == list(range(1, 33)), [n for n, _ in tabs]
    assert len(notes) == 1, notes
    figs.sort(key=lambda x: x[0])
    tabs.sort(key=lambda x: x[0])
    new_block = ([""] + [x[1] for x in figs] + [""] + [x[1] for x in tabs]
                 + [""] + notes + [""])
    lines[h + 1:e] = new_block
    open(p, "w", encoding="utf-8", newline="").write("\n".join(lines))

    # ---- table sources that carry cross references ------------------------
    shutil.copytree(os.path.join(V10, "tables"), os.path.join(V11, "tables"))
    for fn in TSVS:
        q = os.path.join(V11, "tables", fn)
        t = open(q, encoding="utf-8", newline="").read()
        t = renumber_text(t, "table", tmap, log)
        t = renumber_text(t, "figure", fmap, log)
        open(q, "w", encoding="utf-8", newline="").write(t)

    # ---- figures: copy + rename supplementary figures ---------------------
    os.makedirs(os.path.join(V11, "figures"))
    re_figfile = re.compile(r"^figS(\d+)_(.+)\.(pdf|png)$")
    for fn in sorted(os.listdir(os.path.join(V10, "figures"))):
        src = os.path.join(V10, "figures", fn)
        m = re_figfile.match(fn)
        if m:
            new = "figS%d_%s.%s" % (fmap[int(m.group(1))], m.group(2), m.group(3))
        else:
            new = fn
        dst = os.path.join(V11, "figures", new)
        assert not os.path.exists(dst), dst
        shutil.copyfile(src, dst)
        assert md5(src) == md5(dst)

    # ---- report -----------------------------------------------------------
    pairs = [(a, b) for a, b in log]
    seen = {}
    for a, b in pairs:
        seen[(a, b)] = seen.get((a, b), 0) + 1
    print("text replacement events:", len(pairs), "distinct:", len(seen))
    for (a, b), c in sorted(seen.items(), key=lambda kv: (-kv[1], kv[0][0]))[:80]:
        print("  %3d  %s  ->  %s" % (c, a, b))
    for f in [MAIN[1], COVER[1], NOTE[1]]:
        print("%-52s %s" % (f, md5(os.path.join(V11, f))))
    print("figures:", len(os.listdir(os.path.join(V11, "figures"))))
    for fn in TSVS:
        print("table source %-40s %s" % (fn, md5(os.path.join(V11, "tables", fn))))


if __name__ == "__main__":
    main()
