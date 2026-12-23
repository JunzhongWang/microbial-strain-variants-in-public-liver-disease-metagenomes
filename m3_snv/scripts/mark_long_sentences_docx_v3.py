#!/usr/bin/env python3
"""mark_long_sentences_docx_v3.py — Word review copy of the v3.0 manuscript with
every sentence longer than 40 words shaded grey (#D9D9D9), same criterion as
mark_long_sentences_v3.py (the PDF review copy).

Process:
  1. build the plain manuscript docx with the unchanged build_manuscript_docx.py
  2. walk every paragraph, split sentences on its visible text, and shade the
     runs/pieces belonging to flagged (>40 words) sentences (splitting runs when
     a sentence boundary falls inside a run; run formatting is preserved).

Usage: mark_long_sentences_docx_v3.py SRC.md OUT.docx [--threshold=40]
"""
import copy
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from docx import Document
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
import build_manuscript_docx as M
from mark_long_sentences_v3 import split_sentences

GREY = "D9D9D9"
THRESHOLD = 40


def shade_rpr(rpr, fill=GREY):
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    rpr.append(shd)


def process_paragraph(p):
    runs = list(p.runs)
    if not runs:
        return 0
    texts = [r.text for r in runs]
    plain = "".join(texts)
    if not plain.strip():
        return 0
    flagged = [(a, b) for (a, b) in split_sentences(plain)
               if len(plain[a:b].split()) > THRESHOLD]
    if not flagged:
        return 0
    # snapshot formatting
    info = []
    pos = 0
    for r, t in zip(runs, texts):
        rpr = r._r.rPr
        info.append((pos, pos + len(t), copy.deepcopy(rpr) if rpr is not None else None))
        pos += len(t)
    # remove old runs
    for r in runs:
        r._r.getparent().remove(r._r)
    n_shaded = 0
    for (s, e, rpr0) in info:
        text = plain[s:e]
        cuts = {0, len(text)}
        for (a, b) in flagged:
            if a < e and b > s:
                cuts.add(max(0, a - s))
                cuts.add(min(len(text), b - s))
        cuts = sorted(cuts)
        for k in range(len(cuts) - 1):
            lo, hi = cuts[k], cuts[k + 1]
            if hi <= lo:
                continue
            piece = text[lo:hi]
            shaded = any(a <= s + lo and s + hi <= b for (a, b) in flagged) or \
                any(a < s + hi and b > s + lo and a <= s + lo < b for (a, b) in flagged)
            # exact test: any flagged range covers this whole piece
            covered = any(a <= s + lo and b >= s + hi for (a, b) in flagged)
            new_r = p.add_run(piece)
            if rpr0 is not None:
                new_r._r.remove(new_r._r.rPr) if new_r._r.rPr is not None else None
                rp = copy.deepcopy(rpr0)
                if covered:
                    shade_rpr(rp)
                    n_shaded += 1
                new_r._r.insert(0, rp)
            elif covered:
                rp = OxmlElement("w:rPr")
                shade_rpr(rp)
                new_r._r.insert(0, rp)
                n_shaded += 1
    return n_shaded


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    for f in sys.argv[1:]:
        if f.startswith("--threshold="):
            global THRESHOLD
            THRESHOLD = int(f.split("=", 1)[1])
    src, dst = args
    tmp = dst + ".base.docx"
    sys.argv = ["build_manuscript_docx.py", src, tmp]
    M.main()
    doc = Document(tmp)
    n_shaded = 0
    n_par = 0
    in_refs = False
    for p in doc.paragraphs:
        if p.style is not None and p.style.name.startswith("Heading") and p.text.strip().lower() == "references":
            in_refs = True
            continue
        if in_refs:
            continue  # reference-list entries (excluded from the long-sentence audit)
        k = process_paragraph(p)
        if k:
            n_par += 1
            n_shaded += k
    doc.save(dst)
    os.remove(tmp)
    print("written", dst)
    print(f"paragraphs with shading: {n_par}; shaded run pieces: {n_shaded}")


if __name__ == "__main__":
    main()
