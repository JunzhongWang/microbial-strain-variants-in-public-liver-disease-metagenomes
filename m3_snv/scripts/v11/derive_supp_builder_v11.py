#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Derive scripts/v11/build_supplementary_pdf_v11.py from the v4 builder.

Rewrites the three hard-coded lists using the frozen v11 map:
  1. TOC entries (cover)             - relabel + sort (figures, note, tables)
  2. supplementary figure loop list  - relabel + rename files + sort
  3. 32 table blocks                 - reorder by new label, relabel tab_head
Plus the cover sentence "(Table S17 lists ...)" -> "(Table S32 lists ...)".
All per-table formatting code is moved verbatim with its block.
"""
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
SRC = os.path.join(ROOT, "scripts", "v4", "build_supplementary_pdf_v4.py")
DST = os.path.join(HERE, "build_supplementary_pdf_v11.py")
MAP = os.path.join(HERE, "renumber_map_20261226.tsv")


def main():
    tmap, fmap = {}, {}
    for ln in open(MAP, encoding="utf-8").read().rstrip("\n").split("\n")[1:]:
        k, _, _, on, nn = ln.split("\t")[:5]
        (tmap if k == "table" else fmap)[int(on)] = int(nn)
    s = open(SRC, encoding="utf-8").read()

    # ---- 0. optional explicit column widths for make_grid (v11.3) --------
    sig_old = ("def make_grid(headers, rows, total_w, para=False, font_size=6.4, "
               "col_scale=None, header_bg=None, col_min=None):")
    sig_new = ("def make_grid(headers, rows, total_w, para=False, font_size=6.4, "
               "col_scale=None, header_bg=None, col_min=None, col_widths=None):")
    assert sig_old in s
    s = s.replace(sig_old, sig_new, 1)
    grid_anchor = ("    else:\n        widths = [m + extra * w / sum(wants) for m, w in zip(minw, wants)]\n"
                   "    data = []\n")
    assert grid_anchor in s
    s = s.replace(grid_anchor,
                  "    else:\n        widths = [m + extra * w / sum(wants) for m, w in zip(minw, wants)]\n"
                  "    if col_widths is not None:\n"
                  "        assert len(col_widths) == ncol\n"
                  "        widths = [w * total_w / sum(col_widths) for w in col_widths]\n"
                  "    data = []\n", 1)

    # ---- 1. TOC ----------------------------------------------------------
    a = s.index("    toc = [")
    b = s.index("    ]\n    for x in toc:", a)
    block = s[a:b].split("\n")
    head, entries = block[0], block[1:]
    figs, tabs, notes = [], [], []
    for line in entries:
        if not line.strip():
            continue
        m = re.match(r'\s*"(.*?)",?\s*$', line)
        assert m, line
        txt = m.group(1)
        mf = re.match(r"^Figure S(\d+)\.", txt)
        mt = re.match(r"^Table S(\d+)\.", txt)
        if mf:
            n = int(mf.group(1))
            figs.append((fmap[n], re.sub(r"^Figure S\d+", "Figure S%d" % fmap[n], txt)))
        elif mt:
            n = int(mt.group(1))
            tabs.append((tmap[n], re.sub(r"^Table S\d+", "Table S%d" % tmap[n], txt)))
        else:
            notes.append(txt)
    assert sorted(n for n, _ in figs) == list(range(1, 8)), figs
    assert sorted(n for n, _ in tabs) == list(range(1, 33)), tabs
    assert len(notes) == 1, notes
    figs.sort()
    tabs.sort()
    new_entries = ['        "%s",' % t for _, t in figs]
    new_entries += ['        "%s",' % notes[0]]
    new_entries += ['        "%s",' % t for _, t in tabs]
    # v11.3 (2026-12-26): unnumbered number-map page appended after Table S32
    new_entries += ['        "Supplementary table number map (Table_number_map.tsv)",']
    new_toc = head + "\n" + "\n".join(new_entries) + "\n"
    s = s[:a] + new_toc + s[b:]

    # ---- 2. figure loop list --------------------------------------------
    a = s.index("    for fn, lab, mh in [")
    b = s.index("    ]:", a)
    block = s[a:b].split("\n")
    head, rows = block[0], block[1:]
    new_rows = []
    for line in rows:
        if not line.strip():
            continue
        m = re.match(r'^(\s*)\("([^"]+)",\s*"(Figure S(\d+))",\s*(\d+)\),(.*)$', line)
        assert m, line
        fn, _lab, old, mh, tail = m.group(2), m.group(3), int(m.group(4)), m.group(5), m.group(6)
        new = fmap[old]
        nfn = re.sub(r"^figS\d+", "figS%d" % new, fn)
        new_rows.append((new, '        ("%s", "Figure S%d", %s),%s' % (nfn, new, mh, tail)))
    assert sorted(n for n, _ in new_rows) == list(range(1, 8))
    new_rows.sort()
    new_list = head + "\n" + "\n".join(t for _, t in new_rows) + "\n"
    s = s[:a] + new_list + s[b:]

    # ---- 3. table blocks ------------------------------------------------
    a = s.index("    # ---- tables ordered by first citation")
    b = s.index("    # ---------------- doc with two page templates")
    span = s[a:b]
    lines = span.rstrip("\n").split("\n")
    starts = [i for i, l in enumerate(lines) if l.startswith("    # ")]
    groups = [[starts[0]]]
    for i in starts[1:]:
        if i == groups[-1][-1] + 1:
            groups[-1].append(i)
        else:
            groups.append([i])
    assert len(groups) == 32, len(groups)
    blocks = {}
    for gi, g in enumerate(groups):
        e = groups[gi + 1][0] if gi + 1 < len(groups) else len(lines)
        chunk = lines[g[0]:e]
        # drop trailing blank lines
        while chunk and not chunk[-1].strip():
            chunk.pop()
        code = [l for l in chunk if not l.startswith("    # ")]
        text = "\n".join(code)
        hits = re.findall(r'tab_head\("S(\d+)"', text)
        assert len(hits) == 1, (hits, chunk[:2])
        old = int(hits[0])
        assert tmap[old] not in blocks, old
        text = re.sub(r'tab_head\("S%d"' % old, 'tab_head("S%d"' % tmap[old], text)
        text = text.replace(", first=True", "")
        title = re.search(r'tab_head\("S%d",\s*"(.*?)"(?:,|\))' % tmap[old], text)
        assert title, text[:200]
        blocks[tmap[old]] = (title.group(1), text)
    assert sorted(blocks) == list(range(1, 33)), sorted(blocks)

    # new S1 must carry first=True; add it to the first tab_head call of that block
    t1, c1 = blocks[1]
    c1 = c1.replace('"%s")' % t1, '"%s", first=True)' % t1, 1)
    assert ', first=True' in c1
    blocks[1] = (t1, c1)

    out = ["    # ---- tables ordered by first citation in the main text "
           "(v11, 2026-12-26: S1-S32 ascending)"]
    for n in range(1, 33):
        title, code = blocks[n]
        short = title if len(title) <= 96 else title[:93] + "..."
        out.append("    # Table S%d: %s" % (n, short))
        out.append(code)
        out.append("")
    # v11.3 (2026-12-26): append the unnumbered supplementary table number map
    # (Table_number_map.tsv) after Table S32 so the printed PDF is self-contained.
    # Printed crosswalk columns: printed number, canonical file, location, source
    # file, sheet, data rows, status (type and MD5 stay in the distributed TSV).
    out += [
        "    # Supplementary table number map (Table_number_map.tsv), unnumbered (v11.3, 2026-12-26)",
        "    story.append(PageBreak())",
        "    story.append(RLParagraph(\"Supplementary table number map (Table_number_map.tsv)\", ST[\"h3\"]))",
        "    story.append(RLParagraph(",
        "        \"Printed table numbers follow first citation in the main text. Each row gives the printed \"",
        "        \"supplementary table number, canonical file, location, source file, sheet (where archived), \"",
        "        \"number of data rows and status; where recorded, status also gives the first-submission \"",
        "        \"number. The machine-readable Table_number_map.tsv, distributed with the supplementary \"",
        "        \"tables, additionally lists each file's type and MD5.\", ST[\"cap\"]))",
        "    hmap, rowsmap = tsv(os.path.join(ROOT, \"docs\", REV, \"tables_canonical\", \"Table_number_map.tsv\"))",
        "    map_keep = [\"supplement_table\", \"canonical_file\", \"location\", \"source_file\", \"source_sheet\", \"data_rows\", \"status\"]",
        "    map_idx = [hmap.index(c) for c in map_keep]",
        "    hmap = [\"printed no.\", \"canonical file\", \"location\", \"source file\", \"sheet\", \"rows\", \"status\"]",
        "    rowsmap = [[r[i] for i in map_idx] for r in rowsmap]",
        "    story.append(make_grid(hmap, rowsmap, LW, para=True, font_size=5.5, col_widths=[44, 144, 52, 208, 88, 24, 160]))",
    ]
    new_span = "\n".join(out).rstrip("\n") + "\n\n"
    s = s[:a] + new_span + s[b:]

    # ---- 3b. v11.0.1 (2026-12-26): revert the manuscript title to the pre-v8 wording
    # (drop the "3×-called" qualifier from the printed/meta title only; the abstract,
    #  Importance and limitation sentences keep their 3× GT-Pro qualifiers).
    assert s.count("for 3×-called microbial strain variants") == 2, s.count("for 3×-called microbial strain variants")
    s = s.replace("for 3×-called microbial strain variants", "for microbial strain variants")

    # ---- 4. cover sentence reference -----------------------------------
    assert "Table S17 lists" in s
    s = s.replace("Table S17 lists", "Table S32 lists")

    # ---- header note ----------------------------------------------------
    marker = 'from reportlab.platypus.paragraph import Paragraph as RLParagraph\n'
    assert marker in s
    s = s.replace(
        marker,
        marker + "\n# 2026-12-26 (v11): derived by scripts/v11/derive_supp_builder_v11.py\n"
        "# TOC, figure loop list and 32 table blocks reordered/relabelled per\n"
        "# scripts/v11/renumber_map_20261226.tsv (frozen old->new map).\n",
        1)
    open(DST, "w", encoding="utf-8").write(s)
    print("written", DST)
    print("toc figures:", [t[:30] for _, t in figs])
    print("toc tables first/last:", tabs[0][1][:50], "|", tabs[-1][1][:50])
    print("table block order (new label: title):")
    for n in range(1, 33):
        print("  S%-2d %s" % (n, blocks[n][0][:70]))


if __name__ == "__main__":
    main()
